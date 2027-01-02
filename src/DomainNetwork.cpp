// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#include "DomainNetwork.hpp"

#include "Constants.hpp"
#include "Noise.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <deque>
#include <map>
#include <numeric>
#include <string>
#include <unordered_map>
#include <unordered_set>

namespace josaic::engine::domains {

using std::fabs; // for every kind of `real`

// Gauss-Jordan elimination that always takes the largest remaining diagonal entry.
bool invert(int n, std::vector<real>& a) {
    std::vector<char> used(n, 0);
    for (int k = 0; k < n; ++k) {
        int p = -1;
        real best = 0, widest = 0;
        for (int i = 0; i < n; ++i) { if (!used[i] && fabs(a[i * n + i]) > best) { best = fabs(a[i * n + i]); p = i; } }
        if (p < 0) { return false; }
        for (int i = 0; i < n; ++i) { if (!used[i]) { widest = std::max(widest, fabs(a[p * n + i])); } }
        if (!(best >= real(1e-13L) * widest)) { return false; }
        used[p] = 1;
        const real d = 1 / a[p * n + p];
        a[p * n + p] = 1;
        for (int c = 0; c < n; ++c) { a[p * n + c] *= d; }
        for (int r = 0; r < n; ++r) {
            const real f = a[r * n + p];
            if (r == p || f == 0) { continue; }
            a[r * n + p] = 0;
            for (int c = 0; c < n; ++c) { a[r * n + c] -= f * a[p * n + c]; }
        }
    }
    return true;
}

void NoiseLines::add(const WhiteNoise& source) {
    const auto& stages = source.stages;
    from.push_back(source.line.from);
    to.push_back(source.line.to);
    const auto alike = [](const NoiseStage& a, const NoiseStage& b) { return a.alike(b); };
    const auto plain = static_cast<size_t>(std::find_if(stages.begin(), stages.end(), [](const NoiseStage& s) { return s.second_order(); }) - stages.begin());
    if (runs.empty() || !std::equal(stages.begin(), stages.end(), runs.back().stages.begin(), runs.back().stages.end(), alike)) {
        runs.push_back({0, stages, std::vector<std::vector<double>>(stages.size()), plain, {}});
    }
    auto& run = runs.back();
    const size_t lane = run.count++ % shapedAtOnce, block = 2 * shapedAtOnce * (stages.size() - plain);
    if (lane == 0) { run.shaped.resize(run.shaped.size() + block); }
    for (size_t k = 0; k < plain; ++k) { run.state[k].push_back(stages[k].state); }
    for (size_t k = plain; k < stages.size(); ++k) {
        double* at = run.shaped.data() + run.shaped.size() - block + 2 * shapedAtOnce * (k - plain) + lane;
        at[0] = stages[k].state;
        at[shapedAtOnce] = stages[k].state2;
    }
}

namespace {

void add(Terms& to, int signal, real factor) {
    for (auto& t : to) { if (t.signal == signal) { t.factor += factor; return; } }
    to.push_back({signal, factor});
}
void add(Terms& to, const Terms& from, real factor) { for (const auto& t : from) { add(to, t.signal, t.factor * factor); } }
void add(Observation& to, int vertex, real factor) { if (vertex >= 0) { to.vertices[vertex] += factor; } }
void clean(Terms& t) { t.erase(std::remove_if(t.begin(), t.end(), [](const Term& x) { return x.factor == 0; }), t.end()); }

// Values by a pair of nodes. Much faster than the hash tables of the standard library, which reserve memory for every entry.
template <class T> class ByPair {
    struct Slot { uint64_t key = 0; T value{}; }; // key 0: empty
    std::vector<Slot> slots;
    size_t used = 0;
    size_t place_of(uint64_t key) const {
        const size_t mask = slots.size() - 1;
        size_t k = (key * 0x9E3779B97F4A7C15ull >> 32) & mask;
        while (slots[k].key != 0 && slots[k].key != key) { k = (k + 1) & mask; }
        return k;
    }

  public:
    static uint64_t key_of(int a, int b) { return ((static_cast<uint64_t>(static_cast<uint32_t>(std::min(a, b))) << 32) | static_cast<uint32_t>(std::max(a, b))) + 1; }
    T* find(uint64_t key) {
        if (!used) { return nullptr; }
        auto& slot = slots[place_of(key)];
        return slot.key ? &slot.value : nullptr;
    }
    // The value that is there already, or else this one.
    T& add(uint64_t key, const T& value) {
        if (slots.size() < 2 * (used + 1)) {
            const auto old = std::exchange(slots, std::vector<Slot>(std::max<size_t>(64, 4 * slots.size())));
            for (const auto& s : old) { if (s.key) { slots[place_of(s.key)] = s; } }
        }
        auto& slot = slots[place_of(key)];
        if (!slot.key) { slot = {key, value}; ++used; }
        return slot.value;
    }
};

class Reduction {
    const Matrix& matrix;
    const Components& c;
    const double h;
    const bool fromRest;
    const std::vector<int64_t>& columns;
    const int nodes, ground;
    const real sigma = Constants::SIGMA, phasePerVolt; // phasePerVolt: what a volt adds to a phase in one BDF2 step
    Network net;

    // ---- nodes tied together: phase(node) = phase(root) + offset, with the offset in terms of sources
    struct Tie { int other, source, sign; size_t device; }; // source -1: no difference at all
    std::vector<std::vector<Tie>> ties;
    std::vector<int> root, above, behind;                   // above: next node towards the root; behind: per device, the node it leads to
    std::vector<Terms> offset;
    std::vector<char> tied;                                 // devices without an impedance

    // ---- devices with a memory or a nonlinearity
    struct Place { int branch = -1, sign = 1; real g = 0, Y = 0, c1 = 0, c2 = 0; Terms sources; }; // which branch a device became part of, and its share
    struct Merged { real resistor = 0, capacitor = 0, c1 = 0, c2 = 0; };                           // shunts inside a junction branch
    std::vector<Place> places;                              // the first one: not part of any branch
    std::vector<int> placeAt, farPlaceAt, noiseOf;          // per device; farPlaceAt: second ports of lines
    // ---- lines shorter than a step
    struct Memory { real Y = 0, k[3] = {0, 0, 0}; };        // of a branch: current = Y * phase - J, see Branch::memory
    struct Section { int branch = -1, sign = 1; Memory own; };
    std::unordered_map<size_t, std::array<std::vector<Section>, 2>> sectionsOf; // per device and port: what adds up to its current
    std::map<size_t, int> lineOf;                                               // per device: its entry in Network::lineDelay
    std::map<std::pair<uint64_t, double>, int> sectionAt;
    std::vector<Merged> merged;
    std::vector<Terms> branchNoise;                         // per branch: the noise added to its J
    ByPair<int> junctionAt, capacitorAt, resistorAt, portAt;
    std::vector<int> attached;                              // number of branch ends per node
    std::vector<Terms> injected;

    // ---- inductors, after merging series chains
    struct Coil { int p, n; bool known = false, folded = false; Terms current{}, flux{}; real L = 0; int branch = -1, sign = 1; };
    std::vector<Coil> coils;
    std::vector<int> coilOf, coilSign;
    std::vector<std::vector<std::pair<int, real>>> coupled;
    struct Group { std::vector<int> coils, hubs; std::vector<real> gamma, toHub; }; // gamma: inverse inductance; hubs: coils whose current is an unknown
    std::vector<Group> groups;
    std::vector<int> groupOf, hubVertex, vertexOf;
    std::vector<char> isHub;
    struct Way { size_t device; int to, sign; };
    std::vector<std::vector<Way>> ways;                     // per node, the inductors that lead to others; collected when first needed

    std::vector<std::array<int, 3>> signalIndex;            // per source and kind, or -1
    std::vector<int> alike;                                 // per source: the first one with the same waveform; often a cell has its own copy of every supply

    int node(int_o index) const { return index ? static_cast<int>(*index) : ground; }
    static uint64_t between(int a, int b) { return ByPair<int>::key_of(a, b); }
    int signal(int source, SignalKind kind) {
        int& index = signalIndex[source][static_cast<size_t>(kind)];
        if (index < 0) { index = static_cast<int>(net.signals.size()); net.signals.push_back({source, kind}); }
        return index;
    }
    Place& make_place(int& at) { at = static_cast<int>(places.size()); return places.emplace_back(); }
    Terms difference(int p, int n) const { Terms t = offset[p]; add(t, offset[n], -1); clean(t); return t; }
    Terms asSignals(const Terms& t, SignalKind kind, real factor) { Terms r; for (const auto& x : t) { add(r, signal(x.signal, kind), x.factor * factor); } return r; }
    void inject(int p, int n, const Terms& t, real factor) {
        if (p != ground) { add(injected[p], t, factor); }
        if (n != ground) { add(injected[n], t, -factor); }
    }

    void find_like_sources() {
        const size_t count = matrix.sourcegen.size();
        net.sourceType.assign(count, SourceType::Unused);
        signalIndex.assign(count, {-1, -1, -1});
        for (const auto& s : c.currentsources) { net.sourceType[s.source] = SourceType::Current; }
        for (const auto k : c.of<VoltageSource>()) { net.sourceType[c.get<VoltageSource>(k).source] = SourceType::Voltage; }
        for (const auto k : c.of<PhaseSource>()) { net.sourceType[c.get<PhaseSource>(k).source] = SourceType::Phase; }
        std::unordered_map<std::string, int> first;
        for (size_t k = 0; k < count; ++k) {
            auto name = matrix.sourcegen[k].identity();
            alike.push_back(static_cast<int>(k));
            if (!name.empty()) { alike.back() = first.try_emplace(std::move(name) + static_cast<char>(net.sourceType[k]), static_cast<int>(k)).first->second; }
        }
    }
    void join_nodes() {
        ties.resize(nodes + 1);
        size_t sources = 0;
        const auto source = [&](const Port& i, int64_t number, size_t device) {
            const int p = node(i.positive), n = node(i.negative), index = alike[static_cast<size_t>(number)];
            if (p == n) { throw NotCovered{"shorted source"}; }
            ties[p].push_back({n, index, 1, device});
            ties[n].push_back({p, index, -1, device});
            ++sources;
        };
        for (const auto k : c.of<VoltageSource>()) { const auto& d = c.get<VoltageSource>(k); source(d.port, d.source, k); }
        for (const auto k : c.of<PhaseSource>()) { const auto& d = c.get<PhaseSource>(k); source(d.port, d.source, k); }
        const auto tie = [&](const Port& i, size_t device) {
            const int p = node(i.positive), n = node(i.negative);
            if (p == n) { return; }
            tied[device] = 1;
            ties[p].push_back({n, -1, 1, device});
            ties[n].push_back({p, -1, -1, device});
        };
        for (const auto k : c.of<Resistor>()) { const auto& d = c.get<Resistor>(k); if (d.value == 0) { tie(d.port, k); } }
        for (const auto k : c.of<Inductor>()) { const auto& d = c.get<Inductor>(k); if (d.value == 0 && d.mutual.empty()) { tie(d.port, k); } }

        root.resize(nodes + 1);
        std::iota(root.begin(), root.end(), 0);
        offset.resize(nodes + 1);
        above.assign(nodes + 1, -1);
        std::vector<char> seen(nodes + 1, 0);
        size_t used = 0;
        const auto spread = [&](int from) {
            std::vector<int> queue{from};
            seen[from] = 1;
            for (size_t k = 0; k < queue.size(); ++k) {
                const int a = queue[k];
                for (const auto& t : ties[a]) {
                    if (seen[t.other]) { continue; }
                    seen[t.other] = 1;
                    root[t.other] = from;
                    offset[t.other] = offset[a];
                    if (t.source >= 0) { add(offset[t.other], t.source, -t.sign); ++used; }
                    behind[t.device] = t.other;
                    above[t.other] = a;
                    queue.push_back(t.other);
                }
            }
        };
        spread(ground);
        for (int k = 0; k < nodes; ++k) { if (!seen[k] && !ties[k].empty()) { spread(k); } }
        if (used != sources) { throw NotCovered{"loop of voltage sources"}; }
    }

    int add_branch(Branch b) {
        ++attached[b.positive];
        ++attached[b.negative];
        net.branches.push_back(std::move(b));
        return static_cast<int>(net.branches.size()) - 1;
    }
    Merged& shunts(int branch) { if (merged.size() <= static_cast<size_t>(branch)) { merged.resize(branch + 1); } return merged[branch]; }
    int orientation(int branch, int p) const { return net.branches[branch].positive == p ? 1 : -1; }

    // A device draws its numbers even if they have no effect, because all devices share one sequence.
    void add_numbers(NoiseLines& lines, const WhiteNoise& f) {
        const NoiseClock clock{f.line.delay, f.line.begin, f.line.end, f.line.interval, f.scale};
        if (net.first.from.empty()) { net.clock = clock; }
        else if (!(clock == net.clock)) { throw NotCovered{"noise sources with different clocks"}; }
        lines.add(f);
    }
    void add_noise(size_t device, const WhiteNoise& f, double amplitude, int branch, double sign) {
        add_numbers(net.first, f);
        noiseOf[device] = static_cast<int>(net.noise.size());
        net.noise.push_back({amplitude, amplitude != 0 ? branch : -1, -sign});
        if (branch < 0 || amplitude == 0) { return; }
        net.branches[branch].noisy = true;
        if (branchNoise.size() <= static_cast<size_t>(branch)) { branchNoise.resize(branch + 1); }
        branchNoise[branch].push_back({noiseOf[device], -sign});
    }

    // What a junction with a gap does beyond it.
    void add_gap(Branch& b, const JJ& d) {
        const auto& model = d.model;
        if (!(d.lower > 0)) { throw NotCovered{"junction without a subgap region"}; }
        b.subgap = static_cast<double>(d.lower * phasePerVolt);
        b.normal = static_cast<double>(d.upper * phasePerVolt);
        b.beyond[0] = {static_cast<double>((d.gLarge - 1 / model.r0) / phasePerVolt), d.lower * (1 / model.r0 - d.gLarge), 0};
        b.beyond[1] = {static_cast<double>((1 / model.rn - 1 / model.r0) / phasePerVolt), 0, 0};
        if (!d.noise) { return; }
        b.beyond[0].amplitude = Noise::determine_spectral_amplitude(d.gLarge == 0 ? std::numeric_limits<double>::infinity() : 1.0 / d.gLarge, *d.temperature);
        b.beyond[1].amplitude = Noise::determine_spectral_amplitude(model.rn, *d.temperature);
    }
    Branch junction_branch(const JJ& d) {
        const auto& model = d.model;
        Branch b;
        b.kind = BranchKind::Junction;
        const double C = model.c;
        b.Y = static_cast<real>((1 / model.r0) + ((3.0 * C) / (2.0 * h))) / phasePerVolt;
        b.c1 = (real(2) * C / h) / phasePerVolt;
        b.c2 = (real(C) / (real(2) * h)) / phasePerVolt;
        b.critical = model.ic * model.cpr.front();
        b.offset = model.phiOff;
        if (d.tunnel) {
            auto& known = net.tunnels;
            b.tunnel = static_cast<int>(std::find(known.begin(), known.end(), d.tunnel) - known.begin());
            if (b.tunnel == static_cast<int>(known.size())) { known.push_back(d.tunnel); }
        }
        if (model.conduction == Conduction::Stepped) { add_gap(b, d); }
        if (model.conduction == Conduction::Smooth) {
            b.smooth = d.smooth;
            b.subgap = static_cast<double>(d.lower * phasePerVolt);
        }
        return b;
    }
    // Noise that depends on the voltage, or slow changes of the critical current.
    void add_unsteady(size_t k, const JJ& d, const ColoredNoise* drift) {
        Unsteady u;
        u.branch = places[placeAt[k]].branch;
        if (d.shot) {
            u.source = noiseOf[k];
            u.leak = 1 / d.model.r0;
            if (d.shotNoise) { u.second = static_cast<int>(net.second.from.size()); add_numbers(net.second, *d.shotNoise); }
            else {
                u.heat = Constants::EV / (2 * Constants::BOLTZMANN * *d.temperature) / static_cast<double>(phasePerVolt);
                u.curve = d.noiseCurve;
                if (u.curve) { u.perPhase = static_cast<double>(1 / (phasePerVolt * d.model.vg)); }
            }
        }
        if (drift) { u.drift = *drift; }
        net.unsteady.push_back(std::move(u));
    }
    void add_junctions() {
        for (const auto k : c.of<JJ>()) {
            const auto& d = c.get<JJ>(k);
            const auto* drift = d.icNoise ? std::get_if<ColoredNoise>(&d.icNoise->waveform) : nullptr;
            if (drift && drift->stream != NoiseStream::Flicker) { drift = nullptr; }
            if ((d.icNoise && !drift) || d.gate || d.model.tDep || d.model.cpr.size() != 1) { throw NotCovered{"general junction model"}; }
            const int op = node(d.port.positive), on = node(d.port.negative);
            const bool fixed = root[op] == root[on]; // sources alone set its voltage; it still has a past
            Branch b = junction_branch(d);
            b.positive = fixed ? ground : root[op];
            b.negative = fixed ? ground : root[on];
            const Terms t = difference(op, on);
            if (!t.empty()) { b.phaseOffset = asSignals(t, SignalKind::Phase, 1); inject(b.positive, b.negative, b.phaseOffset, -b.Y); }
            const int p = b.positive, n = b.negative, id = add_branch(std::move(b));
            make_place(placeAt[k]).branch = id;
            if (t.empty() && !fixed) { junctionAt.add(between(p, n), id); }
            if (!d.noise) { continue; }
            const bool unsteady = d.shot || drift;
            add_noise(k, *d.noise, Noise::determine_spectral_amplitude(d.leak_resistance(), *d.temperature), fixed && !unsteady ? -1 : id, 1);
            net.branches[id].noise = noiseOf[k];
            if (unsteady) { add_unsteady(k, d, drift); }
        }
    }

    // A line shorter than a step. Its waves arrive within the step, so what arrives is interpolated between the wave that
    // left in the last step and the one that leaves now, and that depends on what arrives at the other end. The sum and
    // the difference of the voltages at both ends know nothing of each other, though, and each has a wave that only
    // meets itself. With d the delay in steps, D the step of the BDF2 formula and S that wave, the currents are
    //     sum:         Y r (D - S before),  S = 2 D / (2 - d) - r (S before),  r = d / (2 - d)
    //     difference:  Y ((2 - d) D / d + (S before)),  S = 2 D / d + (S before).
    // The first is the capacitance of the line. The second is its inductance; its S adds up D, which is known without
    // a sum: 2 / d * (P0 - P1 / 3). Branches between the terminals can carry both, and none of them has to wait for another.
    Section section(int op, int on, const Memory& m, double gain, double decay) {
        if (op == on) { return {}; }
        const bool fixed = root[op] == root[on];
        const int p = fixed ? ground : root[op], n = fixed ? ground : root[on];
        const Terms t = difference(op, on);
        const auto add_to = [&](Branch& b) { b.Y += m.Y; for (int j = 0; j < 3; ++j) { b.memory[j] += m.k[j]; } };
        const bool joins = t.empty() && !fixed;
        if (!t.empty()) { inject(p, n, asSignals(t, SignalKind::Phase, 1), -m.Y); }
        if (joins) { if (const auto it = sectionAt.find({between(p, n), decay}); it != sectionAt.end()) { add_to(net.branches[it->second]); return {it->second, orientation(it->second, p), m}; } }
        Branch b;
        b.kind = BranchKind::Section;
        b.positive = p; b.negative = n;
        b.gain = gain; b.decay = decay;
        if (!t.empty()) { b.phaseOffset = asSignals(t, SignalKind::Phase, 1); }
        add_to(b);
        const int id = add_branch(std::move(b));
        if (joins) { sectionAt.emplace(std::pair(between(p, n), decay), id); }
        return {id, 1, m};
    }
    void add_sections(size_t k, const TransmissionLine& d, real Y) {
        if (!(d.value * d.delay >= 1e-3 * Constants::SIGMA)) { throw NotCovered{"line too short"}; } // as for an inductance
        const real steps = d.exactSteps, r = steps / (2 - steps);
        const double gain = static_cast<double>(2 / (2 - steps)), decay = static_cast<double>(r);
        const Memory sum{Y * r, {4 * Y * r / 3, -Y * r / 3, Y * r}}, difference{Y * (2 - steps) / steps, {Y * (2 - 4 * steps) / (3 * steps), Y / 3, 0}};
        const auto half = [](const Memory& a, const Memory& b, int sign) { // of a + b or a - b
            Memory m{(a.Y + sign * b.Y) / 2, {}};
            for (int j = 0; j < 3; ++j) { m.k[j] = (a.k[j] + sign * b.k[j]) / 2; }
            return m;
        };
        const Memory self = half(difference, sum, 1), across = half(difference, sum, -1), back = half(sum, difference, -1); // back: -across
        const int op[] = {node(d.port.positive), node(d.port2.positive)}, on[] = {node(d.port.negative), node(d.port2.negative)};
        auto& of = sectionsOf[k];
        const auto part = [&](int side, Section s, int sign) { if (s.branch >= 0) { s.sign *= sign; of[side].push_back(s); } };
        if (root[on[0]] == root[on[1]] && this->difference(on[0], on[1]).empty()) { // one conductor over a common ground
            for (const int side : {0, 1}) { part(side, section(op[side], on[side], sum, gain, decay), 1); }
            const Section s = section(op[0], op[1], across, gain, decay);
            part(0, s, 1);
            part(1, s, -1);
            return;
        }
        // The current at one end is self * (voltage there) - across * (voltage at the other end). A product of two voltages is
        // the same as four branches between their terminals.
        for (const int side : {0, 1}) {
            Section s = section(op[side], on[side], self, gain, decay);
            part(side, s, 1);
            s.own = across;
            part(1 - side, s, -1);
        }
        if (op[0] == on[0] || op[1] == on[1]) { return; }
        section(op[0], op[1], across, gain, decay);
        section(on[0], on[1], across, gain, decay);
        section(op[0], on[1], back, gain, decay);
        section(on[0], op[1], back, gain, decay);
    }

    // The noise that a lossy line adds to what arrives, as a wave: the current of Z0 at that temperature, before its filter.
    void add_line_noise() {
        for (const auto& [k, line] : lineOf) {
            const auto& d = c.get<TransmissionLine>(k);
            for (const int side : {0, 1}) {
                const auto& f = d.noise[side];
                if (!f) { continue; }
                add_numbers(net.first, *f);
                auto& loss = net.lineLoss[line];
                loss.noise[1 - side] = static_cast<int>(net.noise.size());
                loss.loud[1 - side] = f->amplitude * static_cast<double>((real(2) * h / 3) * (d.value / sigma));
                net.noise.push_back({f->amplitude, -1, 0});
            }
        }
    }

    void add_lines() {
        for (const auto k : c.of<TransmissionLine>()) {
            const auto& d = c.get<TransmissionLine>(k);
            const real Y = 1 / ((real(2) * h / 3) * (d.value / sigma));
            if (d.within_step()) { add_sections(k, d, Y); continue; }
            if (!d.fractional && d.steps < 1) { throw NotCovered{"line without a delay"}; }
            const int line = static_cast<int>(net.lineDelay.size());
            const double whole = std::floor(d.exactSteps);
            net.lineDelay.push_back(d.fractional ? static_cast<int64_t>(whole) + 1 : d.steps);
            net.lineShare.push_back(d.fractional ? d.exactSteps - whole : 0);
            net.lineLoss.push_back({d.loss});
            lineOf[k] = line;
            for (const int side : {0, 1}) {
                const int op = node(side ? d.port2.positive : d.port.positive), on = node(side ? d.port2.negative : d.port.negative);
                const bool fixed = root[op] == root[on];
                Branch b;
                b.kind = BranchKind::Line;
                b.positive = fixed ? ground : root[op];
                b.negative = fixed ? ground : root[on];
                b.Y = b.lineY = Y;
                b.port = 2 * line + side;
                const Terms t = difference(op, on);
                if (!t.empty()) { b.phaseOffset = asSignals(t, SignalKind::Phase, 1); inject(b.positive, b.negative, b.phaseOffset, -Y); }
                const int p = b.positive, n = b.negative, id = add_branch(std::move(b));
                make_place((side ? farPlaceAt : placeAt)[k]).branch = id;
                if (t.empty() && !fixed) { portAt.add(between(p, n), id); }
            }
        }
    }

    void add_capacitors() {
        // The front end joins parallel capacitors unless one of them is recorded. Add up the ones it left alone in just the
        // same way, or else recording one would change the last digit of everything.
        struct Joined { size_t first = 0; double sum = 0; };
        ByPair<Joined> joined;
        const auto alike = [&](const Capacitor& d) { return between(node(d.port.positive), node(d.port.negative)); };
        const auto usual = [](const Capacitor& d) { return d.value > 0 && std::isfinite(d.value); };
        for (const auto k : c.of<Capacitor>()) { if (const auto& d = c.get<Capacitor>(k); usual(d)) { joined.add(alike(d), Joined{static_cast<size_t>(k), 0.0}).sum += d.value; } }
        for (const auto k : c.of<Capacitor>()) {
            const auto& d = c.get<Capacitor>(k);
            if (d.initialVoltage) { throw NotCovered{"initial voltage of a capacitor"}; }
            const int op = node(d.port.positive), on = node(d.port.negative), p = root[op], n = root[on];
            const Joined all = usual(d) ? *joined.find(alike(d)) : Joined{static_cast<size_t>(k), d.value};
            const auto share = [&](real C) { return Merged{0, (3 * C / (real(2) * h)) / phasePerVolt, (2 * C / h) / phasePerVolt, (C / (real(2) * h)) / phasePerVolt}; };
            const Merged own = share(d.value), sum = all.first == static_cast<size_t>(k) ? share(all.sum) : Merged{};
            Place& w = make_place(placeAt[k]);
            w.Y = own.capacitor; w.c1 = own.c1; w.c2 = own.c2;
            const Terms t = difference(op, on);
            if (!t.empty()) { w.sources = asSignals(t, SignalKind::Rate, d.value); }
            if (p == n) { continue; }
            if (!t.empty() && sum.capacitor != 0) { inject(p, n, asSignals(t, SignalKind::Rate, all.sum), -1); }
            if (const auto* it = junctionAt.find(between(p, n))) {
                w.branch = *it;
                auto& s = shunts(w.branch);
                s.capacitor += sum.capacitor; s.c1 += sum.c1; s.c2 += sum.c2;
            } else if (const auto* at = capacitorAt.find(between(p, n))) { w.branch = *at; }
            else {
                Branch b;
                b.kind = BranchKind::Capacitor; b.positive = p; b.negative = n;
                w.branch = add_branch(std::move(b));
                capacitorAt.add(between(p, n), w.branch);
            }
            auto& b = net.branches[w.branch];
            b.Y += sum.capacitor; b.c1 += sum.c1; b.c2 += sum.c2;
            w.sign = orientation(w.branch, p);
        }
    }

    void add_resistors() {
        for (const auto k : c.of<Resistor>()) {
            const auto& d = c.get<Resistor>(k);
            const double loud = d.noise ? d.noise->amplitude : 0;
            if (tied[k]) { if (d.noise) { add_noise(k, *d.noise, loud, -1, 1); } continue; }
            const int op = node(d.port.positive), on = node(d.port.negative), p = root[op], n = root[on];
            Place& w = make_place(placeAt[k]);
            w.g = real(1) / d.value;
            const Terms t = difference(op, on);
            if (!t.empty()) { w.sources = asSignals(t, SignalKind::Value, w.g); }
            if (p != n) {
                bool own = false; // in a branch of its own the source current can be part of the branch
                const auto key = between(p, n);
                if (const auto* j = junctionAt.find(key)) { w.branch = *j; shunts(w.branch).resistor += w.g / phasePerVolt; }
                else if (const auto* q = capacitorAt.find(key); loud == 0 && q) { w.branch = *q; } // capacitor branches have no room for noise
                else if (const auto* l = portAt.find(key); fromRest && l) { w.branch = *l; }              // while settling, lines rest and resistors do not
                else {
                    own = true;
                    if (const auto* r = resistorAt.find(key)) { w.branch = *r; }
                    else {
                        Branch b;
                        b.positive = p; b.negative = n;
                        w.branch = add_branch(std::move(b));
                        resistorAt.add(key, w.branch);
                    }
                }
                net.branches[w.branch].Y += w.g / phasePerVolt;
                w.sign = orientation(w.branch, p);
                if (!t.empty()) { if (own) { add(net.branches[w.branch].current, w.sources, -w.sign); } else { inject(p, n, w.sources, -1); } }
            }
            if (d.noise) { add_noise(k, *d.noise, loud, w.branch, w.sign); }
        }
    }

    void add_sources() {
        for (const auto& s : c.currentsources) {
            const int p = root[node(s.port.positive)], n = root[node(s.port.negative)], value = signal(alike[s.source], SignalKind::Value);
            if (p != n) { inject(p, n, Terms{{value, 1}}, -1); }
        }
    }

    // ---- inductors
    void collect_coils() {
        coils.reserve(c.of<Inductor>().size());
        for (const auto k : c.of<Inductor>()) {
            const auto& d = c.get<Inductor>(k);
            if (d.alpha != 0) { throw NotCovered{"nonlinear inductor"}; }
            if (tied[k]) { continue; }
            const int op = node(d.port.positive), on = node(d.port.negative);
            Coil b{root[op], root[on]};
            const Terms t = difference(op, on);
            if (!t.empty()) { b.flux = asSignals(t, SignalKind::Phase, 1); }
            b.L = static_cast<real>(d.value) / sigma;
            coilOf[k] = static_cast<int>(coils.size());
            coils.push_back(std::move(b));
        }
    }

    // The inductors at every node that carry an unknown current, one node after the other.
    struct OpenCoils {
        std::vector<int> from, coils;
        struct Span { const int *first, *last; const int* begin() const { return first; } const int* end() const { return last; } size_t size() const { return last - first; } int operator[](size_t k) const { return first[k]; } };
        Span operator[](int k) const { return {coils.data() + from[k], coils.data() + from[k + 1]}; }
        std::vector<int> count() const {
            std::vector<int> n(from.size() - 1);
            for (size_t k = 0; k < n.size(); ++k) { n[k] = from[k + 1] - from[k]; }
            return n;
        }
    };
    OpenCoils open_coils() const {
        OpenCoils at;
        at.from.assign(nodes + 3, 0); // at first two places on, so that they are right once every inductor has moved them by one
        const auto each = [&](auto use) { for (size_t b = 0; b < coils.size(); ++b) { if (!coils[b].known && coils[b].p != coils[b].n) { use(coils[b].p, static_cast<int>(b)); use(coils[b].n, static_cast<int>(b)); } } };
        each([&](int k, int) { ++at.from[k + 2]; });
        std::partial_sum(at.from.begin(), at.from.end(), at.from.begin());
        at.coils.resize(at.from.back());
        each([&](int k, int b) { at.coils[at.from[k + 1]++] = b; });
        at.from.pop_back();
        return at;
    }

    // A node whose only unknown current is that of one inductor determines it.
    void find_known_coils() {
        const auto at = open_coils();
        auto open = at.count();
        std::deque<int> queue;
        for (int k = 0; k < nodes; ++k) { if (attached[k] == 0 && open[k] == 1) { queue.push_back(k); } }
        while (!queue.empty()) {
            const int k = queue.front();
            queue.pop_front();
            if (open[k] != 1) { continue; }
            auto& b = coils[*std::find_if(at[k].begin(), at[k].end(), [&](int x) { return !coils[x].known; })];
            b.known = true;
            add(b.current, injected[k], b.p == k ? 1 : -1);
            open[k] = 0;
            const int other = b.p == k ? b.n : b.p;
            --open[other];
            if (other != ground) {
                add(injected[other], b.current, other == b.n ? 1 : -1);
                if (attached[other] == 0 && open[other] == 1) { queue.push_back(other); }
            }
            injected[k].clear();
        }
    }

    // Joins inductors in series.
    void join_coils() {
        const auto at = open_coils();
        const auto passes = [&](int k) { return k != ground && attached[k] == 0 && at[k].size() == 2 && injected[k].empty(); };
        std::vector<char> used(coils.size(), 0);
        std::vector<int> index(coils.size(), -1), sign(coils.size(), 1);
        std::vector<Coil> joined;
        joined.reserve(coils.size());
        using Link = std::pair<int, int>; // an inductor, and whether it points along the chain
        // Follows the chain from an end while nothing else is there. False if it is a loop.
        const auto follow = [&](int& end, const Link& last, int along, auto append) {
            for (int from = last.first; passes(end);) {
                const int x = at[end][0] != from ? at[end][0] : at[end][1];
                if (x == from) { break; }
                if (used[x]) { return false; }
                used[x] = 1;
                const int s = (along > 0 ? coils[x].p : coils[x].n) == end ? 1 : -1;
                append(Link{x, s});
                end = s * along > 0 ? coils[x].n : coils[x].p;
                from = x;
            }
            return true;
        };
        for (size_t b = 0; b < coils.size(); ++b) {
            if (used[b]) { continue; }
            used[b] = 1;
            if (coils[b].known || coils[b].p == coils[b].n) { index[b] = static_cast<int>(joined.size()); joined.push_back(coils[b]); continue; }
            std::deque<Link> chain{{static_cast<int>(b), 1}};
            int first = coils[b].p, last = coils[b].n;
            const bool line = follow(first, chain.front(), -1, [&](const Link& x) { chain.push_front(x); })
                && follow(last, chain.back(), 1, [&](const Link& x) { chain.push_back(x); });
            Coil sum{first, last};
            if (!line || first == last) { sum.p = sum.n = ground; }
            for (const auto& [x, s] : chain) { sum.L += coils[x].L; add(sum.flux, coils[x].flux, s); index[x] = static_cast<int>(joined.size()); sign[x] = s; }
            joined.push_back(std::move(sum));
        }
        for (const auto k : c.of<Inductor>()) { if (!tied[k]) { const int old = coilOf[k]; coilOf[k] = index[old]; coilSign[k] = sign[old]; } }
        coils.swap(joined);
    }

    void couple_coils() {
        struct Entry { int a, b; real L; };
        std::vector<Entry> entries;
        for (const auto k : c.of<Inductor>()) {
            if (tied[k]) { continue; }
            for (const auto& mutual : c.get<Inductor>(k).mutual) {
                const int a = coilOf[k], b = coilOf[mutual.first];
                const real L = static_cast<real>(mutual.second) / sigma * coilSign[k] * coilSign[mutual.first];
                if (a == b) { coils[a].L += L; } else { entries.push_back({a, b, L}); }
            }
        }
        std::sort(entries.begin(), entries.end(), [](const Entry& x, const Entry& y) { return std::pair(x.a, x.b) < std::pair(y.a, y.b); });
        coupled.resize(coils.size());
        for (const auto& e : entries) { auto& v = coupled[e.a]; if (!v.empty() && v.back().first == e.b) { v.back().second += e.L; } else { v.push_back({e.b, e.L}); } }
        for (size_t b = 0; b < coils.size(); ++b) {
            if (coils[b].known) { continue; }
            for (const auto& [other, L] : coupled[b]) { if (coils[other].known) { add(coils[b].flux, coils[other].current, -L); } }
        }
    }

    // An inductor between a branch and the rest of the circuit, with nothing else on the node in between,
    // belongs to the branch: current = Y * phase - J and phase + L * current = outer phase.
    void fold_coils() {
        const auto at = open_coils();
        auto count = at.count();
        // The inductor that can fold into branch e at one of its ends, or -1.
        const auto foldable = [&](int t, int other) {
            if (t == ground || attached[t] != 1 || count[t] != 1 || !injected[t].empty()) { return -1; }
            const int b = *std::find_if(at[t].begin(), at[t].end(), [&](int q) { return !coils[q].folded; });
            const int far = coils[b].p == t ? coils[b].n : coils[b].p;
            return !coupled[b].empty() || !coils[b].flux.empty() || far == other || far == t ? -1 : b;
        };
        for (size_t e = 0; e < net.branches.size(); ++e) {
            auto& x = net.branches[e];
            if (!x.phaseOffset.empty() || (x.positive == ground && x.negative == ground)) { continue; }
            real L = 0;
            for (const bool side : {false, true}) {
                int& end = side ? x.negative : x.positive;
                for (int b; (b = foldable(end, side ? x.positive : x.negative)) >= 0;) {
                    auto& coil = coils[b];
                    const int far = coil.p == end ? coil.n : coil.p;
                    coil.folded = true;
                    coil.branch = static_cast<int>(e);
                    coil.sign = (side ? coil.p : coil.n) == end ? 1 : -1;
                    --count[end]; --count[far];
                    attached[end] = 0; ++attached[far];
                    L += coil.L;
                    end = far;
                }
            }
            if (L != 0) { x.a = 1 / (1 + L * x.Y); x.b = L * x.a; }
        }
        // What is left has 1 / L in the matrix, which would drown everything else.
        for (const auto& b : coils) { if (!b.known && !b.folded && b.p != b.n && fabs(b.L) < real(1e-3L)) { throw NotCovered{"inductance too small"}; } }
    }

    // Coupled inductors are inverted together. An inductor coupled to very many others would make that group
    // large, so its current stays an unknown ("hub").
    void group_coils() {
        const auto gone = [&](int b) { return coils[b].known || coils[b].folded; };
        const auto degree = [&](int b) { return std::count_if(coupled[b].begin(), coupled[b].end(), [&](const auto& x) { return !coils[x.first].known; }); };
        isHub.assign(coils.size(), 0);
        for (size_t b = 0; b < coils.size(); ++b) { if (!gone(b) && degree(b) > 10) { isHub[b] = 1; } }
        std::vector<int> todo;
        for (size_t b = 0; b < coils.size(); ++b) { if (!gone(b) && !isHub[b]) { todo.push_back(b); } }
        groupOf.assign(coils.size(), -1);
        std::vector<char> seen(coils.size(), 0);
        for (size_t t = 0; t < todo.size(); ++t) {
            if (seen[todo[t]] || isHub[todo[t]]) { continue; }
            std::vector<int> g{todo[t]};
            seen[todo[t]] = 1;
            for (size_t k = 0; k < g.size(); ++k) { for (const auto& [other, L] : coupled[g[k]]) { if (!coils[other].known && !isHub[other] && !seen[other]) { seen[other] = 1; g.push_back(other); } } }
            if (g.size() > 40) {
                const int widest = *std::max_element(g.begin(), g.end(), [&](int a, int b) { return degree(a) < degree(b); });
                isHub[widest] = 1;
                for (const int b : g) { seen[b] = 0; if (b != widest) { todo.push_back(b); } }
                continue;
            }
            std::sort(g.begin(), g.end());
            for (const int b : g) { groupOf[b] = static_cast<int>(groups.size()); }
            groups.push_back({std::move(g), {}, {}, {}});
        }
    }

    // ---- unknowns and matrix
    int vertex(int k) {
        if (k == ground) { return -1; }
        if (vertexOf[k] < 0) { vertexOf[k] = net.vertices++; net.isCurrent.push_back(0); }
        return vertexOf[k];
    }

    // Branches between the same vertices share a pair, which has room for two plain junctions, two tunnel junctions and one
    // with a phase offset.
    bool fits(const Pair& pair, const Branch& b) const {
        if (b.kind != BranchKind::Junction) { return true; }
        const bool shifted = b.offset != 0;
        const auto same = std::count_if(pair.branches.begin(), pair.branches.end(), [&](int q) {
            const auto& other = net.branches[q];
            return other.kind == BranchKind::Junction && (other.offset != 0) == shifted && (other.tunnel >= 0) == (b.tunnel >= 0); });
        return same < (shifted ? 1 : 2);
    }
    void pair_branches() {
        ByPair<int> shared;
        net.pairs.reserve(net.branches.size());
        for (size_t k = 0; k < net.branches.size(); ++k) {
            auto& b = net.branches[k];
            const bool alone = !b.phaseOffset.empty() || (b.positive < 0 && b.negative < 0);
            int* const known = alone ? nullptr : shared.find(between(b.positive + 1, b.negative + 1));
            if (known && fits(net.pairs[*known], b)) { b.pair = *known; }
            else {
                b.pair = static_cast<int>(net.pairs.size());
                net.pairs.push_back({b.positive, b.negative, {}});
                if (known) { *known = b.pair; } else if (!alone) { shared.add(between(b.positive + 1, b.negative + 1), b.pair); }
            }
            net.pairs[b.pair].branches.push_back(static_cast<int>(k));
            if (net.pairs[b.pair].positive != b.positive) { b.a = -b.a; }
        }
    }
    void number_vertices() {
        vertexOf.assign(nodes + 1, -1);
        for (auto& b : net.branches) { b.positive = vertex(b.positive); b.negative = vertex(b.negative); }
        pair_branches();
        for (const auto& b : coils) { if (!b.known && !b.folded && b.p != b.n) { vertex(b.p); vertex(b.n); } }
        hubVertex.assign(coils.size(), -1);
        for (size_t b = 0; b < coils.size(); ++b) { if (isHub[b]) { hubVertex[b] = net.vertices++; net.isCurrent.push_back(1); } }
        net.injected.resize(net.vertices);
        for (int k = 0; k < nodes; ++k) {
            clean(injected[k]);
            if (injected[k].empty()) { continue; }
            if (vertexOf[k] < 0) { throw NotCovered{"source into a floating node"}; }
            add(net.injected[vertexOf[k]], injected[k], 1);
        }
    }

    void stamp_pairs() {
        net.stamps.reserve(net.pairs.size() + groups.size());
        for (size_t k = 0; k < net.pairs.size(); ++k) {
            const auto& pair = net.pairs[k];
            Stamp s;
            s.pair = static_cast<int>(k);
            real Y = 0;
            for (const int q : pair.branches) { Y += fabs(net.branches[q].a) * net.branches[q].Y; }
            for (const int v : {pair.positive, pair.negative}) { if (v >= 0) { s.vertices.push_back(v); } }
            const size_t n = s.vertices.size();
            s.matrix.assign(n * n, -Y);
            for (size_t i = 0; i < n; ++i) { s.matrix[i * n + i] = Y; }
            net.stamps.push_back(std::move(s));
        }
    }

    // gamma: the inverse of the inductances within a group; toHub: those to the hubs.
    void invert_group(Group& group) {
        const int n = static_cast<int>(group.coils.size());
        std::map<int, int> hubAt;
        struct ToHub { int coil, hub; real L; };
        std::vector<ToHub> toHub;
        group.gamma.assign(n * n, 0);
        for (int i = 0; i < n; ++i) {
            const int b = group.coils[i];
            group.gamma[i * n + i] = coils[b].L;
            for (const auto& [other, L] : coupled[b]) {
                if (coils[other].known) { continue; }
                if (isHub[other]) {
                    const auto [it, fresh] = hubAt.try_emplace(other, static_cast<int>(group.hubs.size()));
                    if (fresh) { group.hubs.push_back(other); }
                    toHub.push_back({i, it->second, L});
                } else { group.gamma[i * n + (std::lower_bound(group.coils.begin(), group.coils.end(), other) - group.coils.begin())] += L; }
            }
        }
        if (!invert(n, group.gamma)) { throw NotCovered{"singular group of inductors"}; }
        // For a pair this product is 1 / (1 - k^2). Perfect coupling would make it infinite, but rounding leaves some
        // large number, and then the inverse has few correct digits or none.
        for (int i = 0; i < n; ++i) {
            if (!(fabs(group.gamma[i * n + i] * coils[group.coils[i]].L) < real(1e9L))) { throw NotCovered{"perfectly coupled inductors"}; }
        }
        const int hubs = static_cast<int>(group.hubs.size());
        group.toHub.assign(n * hubs, 0);
        for (const auto& x : toHub) { group.toHub[x.coil * hubs + x.hub] += x.L; }
    }
    // C = [A; -toHub'], where A says which potentials an inductor is between. Lists the vertices in the stamp.
    std::vector<real> incidence(const Group& group, Stamp& s) const {
        const int n = static_cast<int>(group.coils.size()), hubs = static_cast<int>(group.hubs.size());
        std::map<int, int> local;
        const auto row = [&](int k) {
            if (k == ground) { return -1; }
            const auto [it, fresh] = local.try_emplace(vertexOf[k], static_cast<int>(s.vertices.size()));
            if (fresh) { s.vertices.push_back(vertexOf[k]); }
            return it->second;
        };
        std::vector<std::pair<int, int>> ends(n, {-1, -1});
        for (int i = 0; i < n; ++i) { const auto& b = coils[group.coils[i]]; if (b.p != b.n) { const int p = row(b.p); ends[i] = {p, row(b.n)}; } }
        const int potentials = static_cast<int>(s.vertices.size());
        for (const int b : group.hubs) { s.vertices.push_back(hubVertex[b]); }
        std::vector<real> C(s.vertices.size() * n, 0);
        for (int i = 0; i < n; ++i) {
            if (ends[i].first >= 0) { C[ends[i].first * n + i] += 1; }
            if (ends[i].second >= 0) { C[ends[i].second * n + i] -= 1; }
            for (int j = 0; j < hubs; ++j) { C[(potentials + j) * n + i] -= group.toHub[i * hubs + j]; }
        }
        return C;
    }
    // The currents are gamma * (A' phase - toHub * hub current - flux); the matrix is C gamma C'.
    void stamp_group(const Group& group) {
        Stamp s;
        const auto C = incidence(group, s);
        const int n = static_cast<int>(group.coils.size()), m = static_cast<int>(s.vertices.size());
        std::vector<real> CG(m * n, 0);
        for (int r = 0; r < m; ++r) { for (int i = 0; i < n; ++i) { if (C[r * n + i] != 0) { for (int j = 0; j < n; ++j) { CG[r * n + j] += C[r * n + i] * group.gamma[i * n + j]; } } } }
        s.matrix.assign(m * m, 0);
        for (int r = 0; r < m; ++r) { for (int q = 0; q < m; ++q) { for (int j = 0; j < n; ++j) { s.matrix[r * m + q] += CG[r * n + j] * C[q * n + j]; } } }
        for (int r = 0; r < m; ++r) { for (int j = 0; j < n; ++j) { if (CG[r * n + j] != 0) { add(net.injected[s.vertices[r]], coils[group.coils[j]].flux, -CG[r * n + j]); } } }
        if (m) { net.stamps.push_back(std::move(s)); }
    }
    void stamp_hub(int b) {
        Stamp s;
        const bool open = coils[b].p != coils[b].n;
        std::vector<real> sign;
        if (open && coils[b].p != ground) { s.vertices.push_back(vertexOf[coils[b].p]); sign.push_back(1); }
        if (open && coils[b].n != ground) { s.vertices.push_back(vertexOf[coils[b].n]); sign.push_back(-1); }
        s.vertices.push_back(hubVertex[b]);
        const size_t m = s.vertices.size();
        s.matrix.assign(m * m, 0);
        for (size_t k = 0; k + 1 < m; ++k) { s.matrix[k * m + m - 1] = s.matrix[(m - 1) * m + k] = sign[k]; }
        s.matrix[m * m - 1] = -coils[b].L;
        add(net.injected[hubVertex[b]], coils[b].flux, -1);
        net.stamps.push_back(std::move(s));
        for (const auto& [other, L] : coupled[b]) { if (isHub[other] && other > b) { net.stamps.push_back({{hubVertex[b], hubVertex[other]}, {real(0), -L, -L, real(0)}, -1}); } }
    }
    // The usual group is a single inductor between two nodes. Gives what the functions above do.
    void stamp_alone(Group& group) {
        const Coil& coil = coils[group.coils[0]];
        if (!(fabs(coil.L) >= real(1e-13L) * fabs(coil.L)) || coil.L == 0) { throw NotCovered{"singular group of inductors"}; }
        const real gamma = 1 / coil.L;
        group.gamma.assign(1, gamma);
        Stamp s;
        for (const int k : {coil.p, coil.n}) { if (k != ground) { s.vertices.push_back(vertexOf[k]); } }
        const size_t m = s.vertices.size();
        s.matrix.assign(m * m, gamma);
        if (m == 2) { s.matrix[1] = s.matrix[2] = -gamma; }
        if (!coil.flux.empty()) { for (const int k : {coil.p, coil.n}) { if (k != ground) { add(net.injected[vertexOf[k]], coil.flux, k == coil.p ? -gamma : gamma); } } }
        net.stamps.push_back(std::move(s));
    }
    bool alone(const Group& group) const {
        const int b = group.coils[0];
        return group.coils.size() == 1 && coils[b].p != coils[b].n && coupled[b].empty();
    }
    void stamp_coils() {
        for (auto& group : groups) { if (alone(group)) { stamp_alone(group); } else { invert_group(group); stamp_group(group); } }
        for (size_t b = 0; b < coils.size(); ++b) { if (isHub[b]) { stamp_hub(static_cast<int>(b)); } }
    }

    // ---- recorded values
    void coil_current(Observation& o, int b, real factor) {
        const auto& coil = coils[b];
        if (coil.known) { add(o.sources, coil.current, factor); }
        else if (coil.folded) {
            BranchWeights w;
            w.J = -static_cast<double>(factor * coil.sign);
            w.phase = -w.J * static_cast<double>(net.branches[coil.branch].Y);
            o.inside.push_back({coil.branch, w});
        } else if (isHub[b]) { add(o, hubVertex[b], factor); }
        else {
            const auto& group = groups[groupOf[b]];
            const size_t n = group.coils.size(), hubs = group.hubs.size(), r = std::lower_bound(group.coils.begin(), group.coils.end(), b) - group.coils.begin();
            for (size_t j = 0; j < n; ++j) {
                const real g = group.gamma[r * n + j] * factor;
                const auto& other = coils[group.coils[j]];
                if (other.p != other.n) { add(o, vertexOf[other.p], g); add(o, vertexOf[other.n], -g); }
                add(o.sources, other.flux, g);
                for (size_t t = 0; t < hubs; ++t) { if (group.toHub[j * hubs + t] != 0) { add(o, hubVertex[group.hubs[t]], -g * group.toHub[j * hubs + t]); } }
            }
        }
    }
    // What the phase loses from the positive to the negative end of an inductor.
    void phase_drop(Observation& o, size_t k, real factor) {
        const auto& d = c.get<Inductor>(k);
        real L = static_cast<real>(d.value) / sigma;
        const auto& coil = coils[coilOf[k]];
        if (coil.folded) { // its share of the difference between the outer phase and that of the branch, which loses fewer digits than L * current
            for (const auto& [other, M] : d.mutual) { L += static_cast<real>(M) / sigma * coilSign[k] * coilSign[other]; } // can only be in the same chain
            const auto& b = net.branches[coil.branch];
            const real share = factor * coilSign[k] * coil.sign * L * fabs(b.a) / b.b;
            add(o, b.positive, share);
            add(o, b.negative, -share);
            BranchWeights w;
            w.phase = -static_cast<double>(share);
            o.inside.push_back({coil.branch, w});
        } else {
            coil_current(o, coilOf[k], factor * coilSign[k] * L);
            for (const auto& [other, M] : d.mutual) { coil_current(o, coilOf[other], factor * coilSign[other] * (static_cast<real>(M) / sigma)); }
        }
        add(o.sources, asSignals(difference(node(d.port.positive), node(d.port.negative)), SignalKind::Phase, 1), -factor);
    }
    // Phase of a node that others may be tied to. If the reduction has removed it, there are only inductors between it
    // and a node that is still there.
    void node_phase(Observation& o, int from) {
        struct Step { int node; size_t before; const Way* way; };
        std::vector<Step> reached{{from, 0, nullptr}};
        std::unordered_set<int> seen{from};
        size_t at = 0;
        while (reached[at].node != ground && vertexOf[reached[at].node] < 0) {
            if (ways.empty()) {
                ways.resize(nodes + 1);
                for (const auto k : c.of<Inductor>()) {
                    const auto& i = c.get<Inductor>(k).port;
                    const int p = root[node(i.positive)], n = root[node(i.negative)];
                    if (p != n) { ways[p].push_back({static_cast<size_t>(k), n, 1}); ways[n].push_back({static_cast<size_t>(k), p, -1}); }
                }
            }
            for (const auto& w : ways[reached[at].node]) { if (seen.insert(w.to).second) { reached.push_back({w.to, at, &w}); } }
            if (++at == reached.size()) { throw NotCovered{"recorded node floats"}; }
        }
        add(o, vertexOf[reached[at].node], 1);
        for (; at; at = reached[at].before) { phase_drop(o, reached[at].way->device, reached[at].way->sign); }
    }
    // Current of a device. withNoise: including its own thermal noise, which the recorded current of a device leaves out.
    void device_current(Observation& o, size_t k, bool farSide, real factor, bool withNoise) {
        if (c.is<Inductor>(k)) { coil_current(o, coilOf[k], factor * coilSign[k]); return; }
        if (withNoise && !farSide && noiseOf[k] >= 0) { add(o.noise, noiseOf[k], factor); }
        if (const auto parts = sectionsOf.find(k); parts != sectionsOf.end()) { // a line shorter than a step
            for (const auto& s : parts->second[farSide]) { // P1 is 4 P0 - 3 H, with H the history of the step
                const real t = factor * s.sign;
                BranchWeights u;
                u.phase = static_cast<double>(t * s.own.Y);
                u.past = static_cast<double>(3 * t * s.own.k[1]);
                u.rate1 = -static_cast<double>(t * (s.own.k[0] + 4 * s.own.k[1]));
                u.wave = -static_cast<double>(t * s.own.k[2]);
                o.inside.push_back({s.branch, u});
            }
            return;
        }
        const Place& w = places[(farSide ? farPlaceAt : placeAt)[k]];
        add(o.sources, w.sources, factor);
        if (w.branch < 0) { return; }
        const auto& b = net.branches[w.branch];
        BranchWeights u;
        const double t = static_cast<double>(factor * w.sign);
        if (c.is<Resistor>(k)) {
            u.phase = t * static_cast<double>(w.g / phasePerVolt);
            if (b.kind == BranchKind::Resistor) { // its share of the branch
                const real share = factor * w.sign * (w.g / phasePerVolt) / b.Y;
                u.J = -static_cast<double>(share);
                add(o.sources, b.current, share);
            } else { u.past = -u.phase; }
        } else if (c.is<Capacitor>(k)) {
            u.phase = t * static_cast<double>(w.Y);
            u.past = -u.phase;
            u.rate1 = -t * static_cast<double>(w.c1);
            u.rate2 = t * static_cast<double>(w.c2);
        } else if (c.is<JJ>(k)) { // the branch without its shunts
            const Merged s = static_cast<size_t>(w.branch) < merged.size() ? merged[w.branch] : Merged{};
            u.phase = t * static_cast<double>(b.Y - s.resistor - s.capacitor);
            u.past = t * static_cast<double>(s.resistor + s.capacitor);
            u.J = -t;
            u.rate1 = t * static_cast<double>(s.c1);
            u.rate2 = -t * static_cast<double>(s.c2);
        } else if (c.is<TransmissionLine>(k)) {
            u.phase = t * static_cast<double>(b.lineY);
            u.past = u.wave = -u.phase;
        } else { throw NotCovered{"current of this device"}; }
        if (u.J != 0 && static_cast<size_t>(w.branch) < branchNoise.size()) { for (const auto& x : branchNoise[w.branch]) { add(o.noise, x.signal, -u.J * x.factor); } }
        o.inside.push_back({w.branch, u});
    }

    bool ideal(size_t k) const { return c.is<VoltageSource>(k) || c.is<PhaseSource>(k); }

    struct End { int64_t device; bool far, negative; }; // device -1 - k: current source k
    // Everything attached to a node.
    std::vector<std::vector<End>> collect_ends() {
        std::vector<std::vector<End>> ends(nodes + 1);
        const auto attach = [&](const Port& port, int64_t device, bool far) {
            const int p = node(port.positive), n = node(port.negative);
            if (p != n) { ends[p].push_back({device, far, false}); ends[n].push_back({device, far, true}); }
        };
        for (size_t k = 0; k < c.size(); ++k) {
            if (tied[k] || ideal(k)) { continue; }
            c.visit(k, [&](const auto& d) { attach(d.port, static_cast<int64_t>(k), false); });
            if (c.is<TransmissionLine>(k)) { attach(c.get<TransmissionLine>(k).port2, k, true); }
        }
        for (size_t k = 0; k < c.currentsources.size(); ++k) { attach(c.currentsources[k].port, -1 - static_cast<int64_t>(k), false); }
        return ends;
    }
    // The current through a source or a short is what everything behind it draws.
    void current_behind(Observation& o, int64_t k, const std::vector<std::vector<End>>& ends) {
        if (behind[k] < 0) { throw NotCovered{"current around a loop of shorts"}; }
        std::vector<int> inside{behind[k]};
        for (size_t i = 0; i < inside.size(); ++i) { for (const auto& t : ties[inside[i]]) { if (above[t.other] == inside[i]) { inside.push_back(t.other); } } }
        const int positive = c.visit(k, [&](const auto& d) { return node(d.port.positive); });
        const real sign = std::find(inside.begin(), inside.end(), positive) != inside.end() ? -1 : 1;
        for (const int i : inside) {
            for (const auto& e : ends[i]) {
                const real s = e.negative ? -sign : sign;
                if (e.device >= 0) { device_current(o, e.device, e.far, s, true); }
                else { add(o.sources, signal(alike[c.currentsources[-1 - e.device].source], SignalKind::Value), s); }
            }
        }
    }
    enum class What { Current, FarCurrent, Voltage };
    std::vector<std::pair<int64_t, What>> device_columns() const {
        std::vector<std::pair<int64_t, What>> column(matrix.branchIndex, {-1, What::Current});
        for (size_t k = 0; k < c.size(); ++k) {
            c.visit(k, [&](const auto& d) { column[d.current] = {k, What::Current}; });
            if (c.is<TransmissionLine>(k)) { column[c.get<TransmissionLine>(k).current2] = {k, What::FarCurrent}; }
            if (c.is<JJ>(k)) { column[c.get<JJ>(k).variable] = {k, What::Voltage}; }
        }
        return column;
    }
    std::vector<Observation> observe() {
        std::vector<Observation> observed;
        const auto column = device_columns();
        std::vector<std::vector<End>> ends; // collected when first needed
        for (const auto request : columns) {
            Observation o;
            if (request < nodes) {
                node_phase(o, root[request]);
                add(o.sources, asSignals(offset[request], SignalKind::Phase, 1), 1);
            } else {
                const auto [k, what] = column[request];
                if (k < 0) { throw NotCovered{"unknown column"}; }
                if (what == What::Voltage) {
                    BranchWeights w;
                    w.phase = 1 / static_cast<double>(phasePerVolt);
                    w.past = -w.phase;
                    o.inside.push_back({places[placeAt[k]].branch, w});
                } else if (tied[k] || ideal(k)) {
                    if (ends.empty()) { ends = collect_ends(); }
                    current_behind(o, k, ends);
                } else { device_current(o, k, what == What::FarCurrent, 1, false); }
            }
            clean(o.sources);
            clean(o.noise);
            observed.push_back(std::move(o));
        }
        return observed;
    }

  public:
    Reduction(const Matrix& m, double step, bool rest, const std::vector<int64_t>& wanted)
        : matrix(m), c(m.components), h(step), fromRest(rest), columns(wanted), nodes(static_cast<int>(m.nm.size())), ground(nodes),
          phasePerVolt((1 / sigma) * (real(2) * step / 3)) {}

    Reduced run() {
        const size_t n = c.size();
        find_like_sources();
        tied.assign(n, 0);
        behind.assign(n, -1);
        const size_t lines = c.of<TransmissionLine>().size(), others = c.of<JJ>().size() + c.of<Capacitor>().size() + c.of<Resistor>().size();
        places.reserve(1 + others + 2 * lines);
        places.emplace_back();
        net.branches.reserve(others + 2 * lines);
        merged.reserve(c.of<JJ>().size());
        placeAt.assign(n, 0);
        farPlaceAt.assign(n, 0);
        noiseOf.assign(n, -1);
        coilOf.assign(n, -1);
        coilSign.assign(n, 1);
        attached.assign(nodes + 1, 0);
        injected.resize(nodes + 1);
        join_nodes();
        add_sources();
        add_junctions();
        add_lines();
        add_capacitors();
        add_resistors();
        add_line_noise();
        collect_coils();
        find_known_coils();
        join_coils();
        couple_coils();
        fold_coils();
        group_coils();
        number_vertices();
        stamp_pairs();
        stamp_coils();
        auto observed = observe(); // comes last, so that it cannot have an influence
        return {std::move(net), std::move(observed)};
    }
};

} // namespace

Reduced reduce(const Matrix& matrix, double h, bool fromRest, const std::vector<int64_t>& columns) { return Reduction(matrix, h, fromRest, columns).run(); }

} // namespace josaic::engine::domains
