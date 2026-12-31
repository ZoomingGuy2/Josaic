// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

// Time loop of the domain engine. It integrates the same equations as the other solvers (BDF2, with the sine of each
// junction taken at a predicted phase), so a step is linear and its matrix never changes. That matrix is not
// factored as a whole: DomainPlan.cpp cuts the circuit into small domains whose equations are solved in advance.
// One step is then
//   1. for each group of domains: complete the phases of the last step, evaluate the branches, and multiply with the
//      operators of the domain (this is nearly all of the work, and all of it runs in packets of four);
//   2. solve the equations between the domains, a small tree of dense blocks.
// A group that has come to rest is skipped until something reaches it. A junction beyond its gap voltage has another
// conductance; the few that are there in a step are dealt with afterwards, see cross_gaps().

#include "DomainKernels.hpp"
#include "DomainLosses.hpp"
#include "DomainNoise.hpp"
#include "DomainPlan.hpp"
#include "DomainTeam.hpp"
#include "Constants.hpp"
#include "ProgressBar.hpp"
#include "Rng.hpp"
#include "Simulation.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <tuple>

using namespace josaic::engine;

#ifdef JOSAIC_DOMAIN_ENGINE
namespace josaic::engine::domains {

// Keep the allocations, never their state. The operator stream is overwritten
// in full. The integrator and solution start at zero on every run and retry.
struct Buffers {
    Buffer operators, arena, X;
    size_t operatorSize = 0, arenaSize = 0, solutionSize = 0;

    static void prepare(Buffer& data, size_t& capacity, size_t count, bool zero = true) {
        if (!data || count > capacity) {
            data = make_buffer(count);
            capacity = count;
        } else if (zero) {
            std::fill_n(data.get(), count, 0.0);
        }
    }
};

namespace {

constexpr size_t padded(size_t count) { return (count + 7) & ~size_t(7); }

enum class Ending { Complete, StepTooLarge, LeftSubgap, NotFinite };

struct Request {
    size_t steps = 0, startup = 0;
    double h = 0, restTolerance = 0;
    int threads = 1;
    bool threadsVary = false;                                    // for tests
    std::vector<std::vector<double>*> histories;                 // one per column
    std::vector<std::array<double, 2>> before;                   // their values one and two steps before the start
    std::vector<std::pair<size_t, std::vector<double>*>> sources; // values of sources to record
    const std::vector<int64_t>* stored = nullptr;                // steps to record; none: all of them
    ProgressBar* bar = nullptr;
};

class Engine {
    Network net;
    Plan& plan;
    Buffers& buffers;
    Buffer &arena, &X;
    Request& request;
    // What is at rest stands still because the history of its capacitors and resistors does. That holds it in place, the
    // firmer the shorter the step, so a push that would in time move it by `tolerance` moves its boundary by far less.
    const double h, tolerance, stirring, phasePerVolt = (1.0 / Constants::SIGMA) * (2.0 * h / 3.0);
    const int64_t steps;

    // ---- memory: operators, then what changes in every step, in the order of use
    std::vector<Group> groups;
    std::vector<Upper> uppers;
    std::vector<Run> runs;
    std::vector<Check> checks;
    std::vector<int> boundaryAt, slotAt, slotFirst, unknownAt;    // unknownAt: per vertex, its place in X
    std::vector<Port> ports;
    Buffer zeros, scratch, heldWaves, sourceVectors, sourceWeights, restPhases;
    std::vector<size_t> heldAt, restAt;
    int unknowns = 0;
    std::vector<int> groupOf, laneOf;                             // per leaf
    std::vector<Wave> waves;
    std::vector<Buffer> rings;
    std::vector<int64_t> ringAt;
    LossyLines losses;                                            // these share a wave of their own
    size_t lossyWave = std::numeric_limits<size_t>::max();
    std::vector<LossyWave> lossyPorts;                            // by the column from which they are sent
    std::unique_ptr<Context> context = std::make_unique<Context>();

    std::vector<TunnelRow> tunnelRows;                            // per entry of Plan::tunnelSets
    Buffer tunnelTables;

    // ---- sources
    struct Source { Function f; std::array<int, 3> signal{-1, -1, -1}; SourceType type = SourceType::Unused; double phase1 = 0, phase2 = 0, volt1 = 0, volt2 = 0, value = 0, wake = 0; int same = 0; };
    std::vector<Source> sources;
    std::vector<int> live, constant;                              // constant: up to `wake`
    double nextWake = std::numeric_limits<double>::infinity();
    std::vector<double> signals;
    std::vector<std::vector<int>> groupsWith, uppersWith;         // per signal
    struct Mix { std::vector<int> signal; std::vector<double> weight; int rows = 0; const double* packed = nullptr; }; // source vector of a group = weight * signals
    std::vector<Mix> mixes;
    std::vector<int> mixOf;
    struct UpperSource { int upper, row, signal; double weight; };
    std::vector<UpperSource> upperSources;
    std::vector<int> upperSourceFirst;
    struct Feed { int drive, signal; double weight; };            // source current inside a branch
    std::vector<std::vector<Feed>> feeds;
    std::vector<double*> drives;                                  // value at [0], slope at [4]
    std::vector<int> driveOf;                                     // per branch
    std::vector<int> driveFirst;                                  // per group: the first of its drives
    std::vector<double> fed, scratchSignals;
    std::vector<char> stale;
    std::vector<int> staleGroups;

    // ---- noise: per device the last two numbers, per driven branch their sum
    bool noisy = false, noiseBegun = false;
    double ramp = 0;
    std::vector<double> gain, drawn, level, goal;
    std::vector<int> into, loud;
    // Junctions whose noise depends on their phase
    std::vector<UnsteadyRow> unsteadyRows;                        // for each group that has any, ended by an empty one
    Buffer unsteadyData;
    std::vector<std::shared_ptr<const NoiseCurve>> curves;        // keeps alive what the rows point to
    struct Shot { double* data; int source, second; double leak; int group; };
    std::vector<Shot> shots;
    std::vector<int> shotOf;                                      // per noise source, or -1
    struct Drift { double* data; ColoredNoise noise; };
    std::vector<Drift> drifts;                                    // of critical currents
    double driftBegin = 0, driftEnd = 0;

    // ---- rest: groups that have settled are left out until something reaches them. They and the separator blocks
    // look out for that themselves, so that the ones at work need not care.
    int asleep = 0;
    int64_t visits = 0;
    std::vector<char> awake, restless, tilted;                    // per group; restless: has noise and never settles; tilted: has a junction with PHI
    std::vector<uint8_t> watched;                                 // how much is known about the motion of a group: nothing, a snapshot, a change
    std::vector<double> lastChange, cost;                         // cost: rough cycles per step
    std::vector<double> limit;                                    // per group, then per separator block: motion of its boundary from which it takes part again
    double totalCost = 0, restingCost = 0;
    std::vector<int64_t> fedAt;                                   // the last step in which a source of the group moved
    std::vector<int> resting, settled;                            // groups at rest; groups about to go to rest
    Buffer stateBefore;
    size_t widestPast = 0;
    std::vector<double> heldBoundary;                             // like boundaryAt: the values seen last
    std::vector<int> busyBelow;                                   // per separator block: groups and blocks below it that are at work
    std::vector<char> upperChanged, solved;                       // per separator block: solve it in this step even if nothing below it is at work; done so
    std::vector<int> parentFirst{0}, parent;                      // per group, then per separator block: the blocks that use its result

    // ---- junctions beyond their subgap region
    struct Gap {                                                  // a junction that has one
        int group, lane, row, column, state;                      // row: of its phase in F and N; column: of F; state: where it keeps J, or -1
        double a, b;                                              // phase = a * pair phase + b * J
        double normal;                                            // voltage (times a BDF2 step) from which it is in the normal state
        Branch::Region region[2];                                 // in the gap transition, in the normal state
        SmoothGap smooth;                                         // or a smooth curve
        int noise;                                                // its thermal noise, or -1
        double share;                                             // how that enters J
    };
    std::vector<Gap> gaps;
    std::vector<size_t> gapsOf;                                   // per group
    std::vector<int> gapAt;                                       // from there, per check and lane: in `gaps`
    std::vector<Crossing> crossings;                              // in the step at hand
    std::map<int, std::vector<double>> answers;                   // per entry of `gaps`: change of the separator values per unit of J
    size_t answered = 0;                                          // memory these take
    std::vector<int> active, activeBefore;                        // entries of `gaps`, times two, plus one in the normal state
    std::vector<double> steeper;                                  // their conductances beyond that of the subgap region
    std::vector<double> feedback, extra;                          // equations between the active ones, factored; their currents
    std::vector<int> pivots;
    std::vector<double> loudness;                                 // per noise source: amplitude in the last step
    std::vector<int> changedLoudness;                             // not the usual one below the gap
    int64_t gapSteps = 0;
    size_t arenaSize = 0;
    struct FreePlain { void operator()(double* p) const { std::free(p); } };
    std::unique_ptr<double[], FreePlain> quietArena;              // like `arena`, but all zero between uses
    std::unique_ptr<Context> other;
    std::vector<char> reached;

    // ---- recording. All of it happens on the side: whatever is recorded, the rest calculates exactly the same.
    struct LeafTap { int lane, n, s; std::vector<int> slots; Buffer matrix, x; }; // sums of inner vertices of a leaf = matrix * x; x: J of its pairs, then its boundary values
    struct BranchTap { int slot, kind, row, lane, state; double a, b; BranchWeights w; };
    struct Watch { std::vector<LeafTap> leaves; std::vector<BranchTap> branches; };
    std::vector<Watch> watches;
    struct SharedTap { int slot; std::vector<std::pair<int, double>> x; }; // from separator values
    std::vector<SharedTap> shared;
    struct Output { int first, last; std::vector<std::pair<int, double>> sources, noise; }; // the sum of its slots, of sources, and of noise
    std::vector<Output> outputs;
    std::vector<double> slotValue, sourceValue, tape;
    static constexpr int tapeRows = 64;
    int taped = 0;
    bool overflow = false;                                        // a recorded value is not finite

    struct Segment { int first, last; bool near, watched; };     // consecutive groups at work
    std::vector<Segment> segments;
    bool segmentsStale = true;

    // ------------------------------------------------------------------------------------------------ set-up
    // Where things are in the arena, among the operators and in the lists, until their addresses are known.
    struct SharedPlace { size_t F, N, coef, limits, run, check; };
    struct GroupPlace { SharedPlace shared; size_t phase, state, slot, boundary; };
    struct UpperPlace { size_t result, F, N, slots, boundary; };
    struct Places {
        std::vector<double>     operators;
        std::vector<GroupPlace> groups;
        std::vector<UpperPlace> uppers;
        size_t                  hot = 0; // of the arena
        size_t room(size_t n) { const size_t at = operators.size(); operators.resize(at + padded(n), 0.0); return at; }
        size_t keep(const std::vector<double>& v) { const size_t at = room(v.size()); std::copy(v.begin(), v.end(), operators.begin() + at); return at; }
    };
    static size_t result_size(const UpperBlock& u) { return 4 * static_cast<size_t>(packets(static_cast<int>(u.unknowns.size())) + packets(static_cast<int>(u.boundary.size()))); }

    // Groups of the same domain and layout share these.
    SharedPlace place_shared(Places& places, const GroupPlan& p) {
        const Domain& d = *plan.domains[p.domain];
        const Layout& l = *p.layout;
        const size_t stride = 4 * static_cast<size_t>(l.R);
        SharedPlace o{};
        o.F = places.room(stride * d.n); o.N = places.room(stride * d.s); o.coef = places.keep(l.coef); o.limits = places.keep(l.limits);
        o.run = runs.size(); runs.insert(runs.end(), l.runs.begin(), l.runs.end());
        o.check = checks.size(); checks.insert(checks.end(), l.checks.begin(), l.checks.end());
        const auto put = [&](size_t at, const std::vector<double>& from, int columns) {
            for (int j = 0; j < columns; ++j) {
                for (int r = 0; r < d.n; ++r) {
                    const double x = from[j * d.n + r];
                    if (p.stack) { std::fill_n(places.operators.begin() + at + stride * j + 4 * r, 4, x); } else { places.operators[at + stride * j + r] = x; }
                }
            }
        };
        put(o.F, d.F, d.n);
        put(o.N, d.N, d.s);
        return o;
    }
    void place_groups(Places& places) {
        std::map<std::array<int, 3>, SharedPlace> known;
        size_t held = 0, rest = 0;
        for (size_t k = 0; k < plan.groups.size(); ++k) {
            const GroupPlan& p = plan.groups[k];
            const Domain& d = *plan.domains[p.domain];
            const Layout& l = *p.layout;
            Group& g = groups[k];
            g.stack = p.stack; g.n = static_cast<uint16_t>(d.n); g.R = static_cast<uint8_t>(l.R); g.s = static_cast<uint8_t>(d.s); g.S = static_cast<uint8_t>(p.stack ? d.s : packets(d.s));
            g.checks = static_cast<uint16_t>(l.checks.size()); g.alarm = l.alarm;
            g.solve = solve_function(l.R, p.stack); g.finish = finish_function(d.s, p.stack);
            const auto [it, fresh] = known.try_emplace(p.key());
            if (fresh) { it->second = place_shared(places, p); }
            GroupPlace at{it->second, places.hot, places.hot + 4 * l.R, 0, 0};
            at.slot = at.state + 4 * static_cast<size_t>(l.state);
            places.hot = padded(at.slot + 4 * g.S);
            places.groups.push_back(at);
            restAt.push_back(rest); rest += 4 * l.R;
            if (static_cast<int>(k) < plan.withLines) { heldAt.push_back(held); held += 8 * static_cast<size_t>(l.ports); }
        }
        heldWaves = make_buffer(held);
        restPhases = make_buffer(tolerance > 0 ? rest : 0);
    }
    void place_uppers(Places& places) {
        unknownAt.assign(net.vertices, -1);
        for (const auto& u : plan.uppers) {
            const size_t F = places.keep(u.F), N = places.keep(u.N);
            places.uppers.push_back({places.hot, F, N, 0, 0});
            places.hot = padded(places.hot + result_size(u));
            for (size_t j = 0; j < u.unknowns.size(); ++j) { unknownAt[u.unknowns[j]] = unknowns + static_cast<int>(j); }
            unknowns += 4 * packets(static_cast<int>(u.unknowns.size()));
        }
    }
    // Who contributes to which unknown, and who needs it.
    void connect(Places& places) {
        std::vector<std::vector<int>> slotsInto(net.vertices);
        for (size_t k = 0; k < groups.size(); ++k) {
            places.groups[k].boundary = boundaryAt.size();
            const auto& leaves = plan.groups[k].leaves;
            for (int b = 0; b < groups[k].s; ++b) {
                for (size_t q = 0; q < leaves.size(); ++q) {
                    const int v = plan.leaves[leaves[q]].boundary[b];
                    boundaryAt.push_back(unknownAt[v]);
                    slotsInto[v].push_back(static_cast<int>(places.groups[k].slot + (groups[k].stack ? 4 * b + q : b)));
                }
            }
        }
        for (size_t k = 0; k < plan.uppers.size(); ++k) {
            const auto& u = plan.uppers[k];
            places.uppers[k].boundary = boundaryAt.size();
            const size_t slot = places.uppers[k].result + 4 * packets(static_cast<int>(u.unknowns.size()));
            for (size_t j = 0; j < u.boundary.size(); ++j) { boundaryAt.push_back(unknownAt[u.boundary[j]]); slotsInto[u.boundary[j]].push_back(static_cast<int>(slot + j)); }
        }
        slotFirst = {0};
        for (size_t k = 0; k < plan.uppers.size(); ++k) {
            places.uppers[k].slots = slotFirst.size() - 1;
            for (const int v : plan.uppers[k].unknowns) { slotAt.insert(slotAt.end(), slotsInto[v].begin(), slotsInto[v].end()); slotFirst.push_back(static_cast<int>(slotAt.size())); }
        }
    }
    void build_memory() {
        groups.resize(plan.groups.size());
        Places places;
        place_groups(places);
        place_uppers(places);
        auto& operators = buffers.operators;
        Buffers::prepare(operators, buffers.operatorSize, places.operators.size(), false);
        std::copy(places.operators.begin(), places.operators.end(), operators.get());
        std::vector<double>().swap(places.operators);
        Buffers::prepare(arena, buffers.arenaSize, places.hot);
        arenaSize = places.hot;
        Buffers::prepare(X, buffers.solutionSize, unknowns + 4);
        connect(places);
        const std::vector<size_t> portsOf = build_lines();
        size_t widest = 4096;
        for (const auto& g : groups) { widest = std::max<size_t>(widest, 4 * (g.R + g.S) + 8); }
        for (const auto& u : plan.uppers) { widest = std::max(widest, result_size(u)); }
        zeros = make_buffer(std::max(widest, 2 * net.lineDelay.size() + 8));
        for (size_t k = 0; k < waves.size(); ++k) { waves[k].in = waves[k].newer = k == lossyWave ? losses.heard.get() : zeros.get(); }
        for (size_t k = 0; k < groups.size(); ++k) {
            Group& g = groups[k];
            const GroupPlace& at = places.groups[k];
            const double* q = operators.get();
            g.F = q + at.shared.F; g.N = q + at.shared.N; g.coef = q + at.shared.coef; g.limits = q + at.shared.limits;
            g.run = runs.data() + at.shared.run; g.check = checks.data() + at.shared.check;
            g.phase = arena.get() + at.phase; g.state = arena.get() + at.state; g.slot = arena.get() + at.slot;
            g.boundary = boundaryAt.data() + at.boundary; g.port = ports.data() + portsOf[k]; g.source = zeros.get();
        }
        for (size_t k = 0; k < plan.uppers.size(); ++k) {
            const UpperPlace& at = places.uppers[k];
            const int n = static_cast<int>(plan.uppers[k].unknowns.size()), s = static_cast<int>(plan.uppers[k].boundary.size());
            uppers.push_back({operators.get() + at.F, operators.get() + at.N, arena.get() + at.result, boundaryAt.data() + at.boundary, slotFirst.data() + at.slots, slotAt.data(), n, packets(n), packets(s), s, unknownAt[plan.uppers[k].unknowns[0]]});
        }
        build_tunnels();
        context->X = X.get();
        context->arena = arena.get();
        context->waves = waves.data();
    }

    void build_tunnels() {
        size_t room = 0;
        for (const auto& set : plan.tunnelSets) { tunnelRows.push_back({nullptr, plan.size_of(set)}); room += 4 * static_cast<size_t>(tunnelRows.back().size.table()); }
        tunnelTables = make_buffer(room);
        double* at = tunnelTables.get();
        for (size_t k = 0; k < tunnelRows.size(); ++k) {
            const TunnelSize size = tunnelRows[k].size;
            tunnelRows[k].table = at;
            for (int lane = 0; lane < 4; ++lane) { // a lane with fewer exponentials than another has zeros in place of the rest
                const TunnelTable& t = *plan.tunnels[plan.tunnelSets[k][lane]];
                double* to = at + lane;
                for (const double x : {t.steady, t.cosine1, t.sine1, t.cosine0, t.sine0}) { *to = x; to += 4; }
                for (size_t q = 0; q < t.complex.size(); ++q) {
                    const auto& e = t.complex[q];
                    double* p = to + 24 * q;
                    p[0] = 2 * e.decay.real(); p[4] = -std::norm(e.decay);
                    p[8] = e.cosine.real(); p[12] = -(e.cosine * std::conj(e.decay)).real();
                    p[16] = e.sine.real(); p[20] = -(e.sine * std::conj(e.decay)).real();
                }
                to += 24 * size.complex;
                for (size_t q = 0; q < t.real.size(); ++q) { const auto& e = t.real[q]; to[12 * q] = e.decay.real(); to[12 * q + 4] = e.cosine.real(); to[12 * q + 8] = e.sine.real(); }
            }
            at += 4 * size.table();
        }
        context->tunnel = tunnelRows.data();
    }

    // vertex -> index within a leaf, while the object lives
    class LocalIndex {
        std::vector<int>& index;
        const Leaf& leaf;
      public:
        LocalIndex(Engine& e, const Leaf& l) : index(e.localScratch), leaf(l) {
            index.resize(e.net.vertices, -1);
            for (size_t k = 0; k < leaf.inner.size(); ++k) { index[leaf.inner[k]] = static_cast<int>(k); }
            for (size_t k = 0; k < leaf.boundary.size(); ++k) { index[leaf.boundary[k]] = static_cast<int>(leaf.inner.size() + k); }
        }
        ~LocalIndex() { for (const int v : leaf.inner) { index[v] = -1; } for (const int v : leaf.boundary) { index[v] = -1; } }
        LocalIndex(const LocalIndex&) = delete;
        LocalIndex& operator=(const LocalIndex&) = delete;
        int operator[](int v) const { return v < 0 ? -1 : index[v]; }
    };
    std::vector<int> localScratch;

    // How a line is sent on: lossy lines first in one ring, then by delay.
    bool same_ring(int a, int b) const {
        const bool lossy = net.lineLoss[a].filter != nullptr;
        return lossy == (net.lineLoss[b].filter != nullptr) && (lossy || (net.lineDelay[a] == net.lineDelay[b] && (net.lineShare[a] != 0) == (net.lineShare[b] != 0)));
    }
    // The lines in the order of their rings, and within a ring in the order in which their first port sends.
    std::vector<int> ring_order() const {
        const size_t lines = net.lineDelay.size();
        std::vector<int> order(lines), first(lines, std::numeric_limits<int>::max());
        std::iota(order.begin(), order.end(), 0);
        int seen = 0;
        const auto note = [&](int port) { if (port >= 0) { int& f = first[port / 2]; f = std::min(f, seen++); } };
        for (int k = 0; k < plan.withLines; ++k) { for (const int i : plan.groups[k].leaves) { for (const int b : plan.leaves[i].branches) { note(net.branches[b].port); } } }
        const auto rank = [&](int k) { return net.lineLoss[k].filter ? std::tuple(true, int64_t(0), false, first[k]) : std::tuple(false, net.lineDelay[k], net.lineShare[k] != 0, first[k]); };
        std::sort(order.begin(), order.end(), [&](int a, int b) { return rank(a) < rank(b); });
        return order;
    }
    // Lines with the same delay share a ring, those with a delay between two steps one of their own. Returns the place of every port.
    std::vector<Port> build_waves() {
        const auto order = ring_order();
        std::vector<Port> place(2 * order.size());
        scratch = make_buffer(2 * order.size() + 8);
        for (size_t b = 0, e = 0; b < order.size(); b = e) {
            while (e < order.size() && same_ring(order[b], order[e])) { ++e; }
            const int64_t delay = net.lineDelay[order[b]];
            const bool between = net.lineShare[order[b]] != 0;
            Wave w{nullptr, static_cast<int>(2 * (e - b)), delay, between, scratch.get(), nullptr, nullptr};
            if (net.lineLoss[order[b]].filter) {
                losses.sent = make_buffer(w.ports + 4);
                losses.heard = make_buffer(w.ports + 4);
                w.out = losses.sent.get();
                lossyWave = waves.size();
                for (size_t k = b; k < e; ++k) { const auto& l = net.lineLoss[order[k]]; for (const int side : {0, 1}) { lossyPorts.push_back({l.filter, l.noise[side], l.loud[side]}); } }
            } else if (delay < steps + between) { rings.push_back(make_buffer(static_cast<size_t>(delay) * w.ports)); w.ring = rings.back().get(); }
            for (size_t k = b; k < e; ++k) { for (const int side : {0, 1}) { place[2 * order[k] + side] = {static_cast<int>(waves.size()), static_cast<int>(2 * (k - b)) + side, static_cast<int>(2 * (k - b)) + 1 - side}; } }
            waves.push_back(w);
            ringAt.push_back(0);
        }
        waves.push_back({nullptr, 2, 0, false, scratch.get(), nullptr, nullptr}); // for lanes without a port
        return place;
    }
    // Where the ports of each group start.
    std::vector<size_t> build_lines() {
        const auto place = build_waves();
        std::vector<size_t> portsOf;
        for (const auto& p : plan.groups) {
            const size_t at = ports.size();
            portsOf.push_back(at);
            ports.resize(at + 4 * p.layout->ports, Port{static_cast<int>(waves.size()) - 1, 0, 1});
            for (size_t q = 0; q < p.leaves.size(); ++q) {
                const auto& branches = plan.leaves[p.leaves[q]].branches;
                for (size_t j = 0; j < branches.size(); ++j) {
                    if (const int port = net.branches[branches[j]].port; port >= 0) { const Place& x = p.layout->place[j]; ports[at + 4 * x.port + (p.stack ? static_cast<int>(q) : x.lane)] = place[port]; }
                }
            }
        }
        return portsOf;
    }

    struct Whereabouts { int group; Place place; const Member& member; };
    Whereabouts place_of(int branch) const {
        const int leaf = plan.leafOfPair[net.branches[branch].pair], k = groupOf[leaf];
        const auto& branches = plan.leaves[leaf].branches;
        const size_t j = std::find(branches.begin(), branches.end(), branch) - branches.begin();
        Place x = plan.groups[k].layout->place[j];
        if (x.lane < 0) { x.lane = laneOf[leaf]; }
        return {k, x, plan.domains[plan.leaves[leaf].domain]->members[j]};
    }
    Watch& watch(int k) {
        if (groups[k].watch < 0) { groups[k].watch = static_cast<int>(watches.size()); watches.emplace_back(); }
        return watches[groups[k].watch];
    }
    struct Row { int slot; const Observation* value; };
    using RowsOf = std::map<int, std::vector<Row>>; // per leaf

    // The phases that a value contains. Those within a leaf also depend directly on the sources there.
    void observe_vertices(const Observation& value, int first, int& slots, Terms& sources, RowsOf& rowsOf) {
        for (const auto& [v, c] : value.vertices) {
            const int i = plan.innerOf[v];
            if (i < 0) {
                if (shared.empty() || shared.back().slot < first) { shared.push_back({slots++, {}}); }
                shared.back().x.push_back({unknownAt[v], static_cast<double>(c)});
                continue;
            }
            auto& rows = rowsOf[i];
            if (rows.empty() || rows.back().value != &value) { rows.push_back({slots++, &value}); }
            const Leaf& leaf = plan.leaves[i];
            const Domain& d = *plan.domains[leaf.domain];
            const LocalIndex local(*this, leaf);
            for (int q = 0; q < d.inner; ++q) { for (const auto& t : net.injected[leaf.inner[q]]) { sources.push_back({t.signal, c * d.response(local[v], q, -1) * t.factor}); } }
        }
    }
    void tap_leaf(int i, const std::vector<Row>& rows) {
        const Leaf& leaf = plan.leaves[i];
        const Domain& d = *plan.domains[leaf.domain];
        const LocalIndex local(*this, leaf);
        const int columns = d.n + d.s, count = static_cast<int>(rows.size());
        LeafTap tap{laneOf[i], d.n, d.s, {}, make_buffer(4 * static_cast<size_t>(packets(count)) * columns), make_buffer(columns)};
        for (int r = 0; r < count; ++r) { // four at a time have a matrix of their own, so that no value depends on how many others there are
            double* to = tap.matrix.get() + 4 * columns * static_cast<size_t>(r / 4) + r % 4;
            const auto sum = [&](auto part) { real x = 0; for (const auto& [v, c] : rows[r].value->vertices) { if (plan.innerOf[v] == i) { x += c * part(local[v]); } } return static_cast<double>(x); };
            for (int j = 0; j < d.n; ++j) { to[4 * j] = sum([&](int v) { return d.response(v, local[net.pairs[leaf.pairs[j]].positive], local[net.pairs[leaf.pairs[j]].negative]); }); }
            for (int b = 0; b < d.s; ++b) { to[4 * (d.n + b)] = sum([&](int v) { return d.follows(v, b); }); }
            tap.slots.push_back(rows[r].slot);
        }
        watch(groupOf[i]).leaves.push_back(std::move(tap));
    }
    void build_outputs(const std::vector<Observation>& observed) {
        RowsOf rowsOf;
        int slots = 0;
        for (const auto& value : observed) {
            Output out{slots, slots, {}, {}};
            Terms sources = value.sources;
            observe_vertices(value, out.first, slots, sources, rowsOf);
            for (const auto& [branch, weights] : value.inside) {
                const auto [k, x, m] = place_of(branch);
                watch(k).branches.push_back({slots++, m.kind, x.row, x.lane, x.state, m.a, m.b, weights});
                watch(k).branches.back().w.J /= m.a; // the state holds a * J
            }
            out.last = slots;
            std::map<int, real> weight;
            for (const auto& t : sources) { weight[t.signal] += t.factor; }
            for (const auto& [k, c] : weight) { if (c != 0) { out.sources.push_back({k, static_cast<double>(c)}); } }
            for (const auto& t : value.noise) { if (net.noise[t.signal].amplitude != 0) { out.noise.push_back({t.signal, static_cast<double>(t.factor)}); } }
            outputs.push_back(std::move(out));
        }
        for (const auto& [leaf, rows] : rowsOf) { tap_leaf(leaf, rows); }
        slotValue.assign(slots, 0.0);
        sourceValue.assign(outputs.size(), 0.0);
        tape.resize(tapeRows * std::max<size_t>(outputs.size(), 1));
    }

    // How the sources enter the right-hand sides of a group: one column of weights per signal.
    struct MixBuilder {
        Mix& mix;
        std::map<int, size_t> column;
        double* weights(int signal) {
            const size_t stride = 4 * static_cast<size_t>(mix.rows);
            const auto [it, fresh] = column.try_emplace(signal, mix.signal.size());
            if (fresh) { mix.signal.push_back(signal); mix.weight.resize(mix.weight.size() + stride, 0.0); }
            return mix.weight.data() + it->second * stride;
        }
    };
    struct Seat { size_t group, lane; }; // of a leaf
    double& cell(double* w, int r, const Seat& at) const { return plan.groups[at.group].stack ? w[4 * r + at.lane] : w[r]; }

    // Currents into the vertices of a leaf.
    void mix_injections(MixBuilder& mix, const Seat& at) {
        const Group& g = groups[at.group];
        const Domain& d = *plan.domains[plan.groups[at.group].domain];
        const int i = plan.groups[at.group].leaves[at.lane];
        const Leaf& leaf = plan.leaves[i];
        const LocalIndex local(*this, leaf);
        const auto inject = [&](int v, int q) { // into vertex v, which has index q
            for (const auto& t : net.injected[v]) {
                double* w = mix.weights(t.signal);
                if (q >= d.inner) { cell(w + 4 * g.R, q - d.inner, at) += static_cast<double>(t.factor); continue; }
                for (int r = 0; r < d.n; ++r) {
                    const auto& pair = net.pairs[leaf.pairs[r]];
                    cell(w, r, at) += static_cast<double>((d.response(local[pair.positive], q, -1) - d.response(local[pair.negative], q, -1)) * t.factor);
                }
                for (int b = 0; b < d.s; ++b) { cell(w + 4 * g.R, b, at) += static_cast<double>(d.share[q * d.s + b] * t.factor); }
            }
        };
        for (int q = 0; q < d.inner; ++q) { inject(leaf.inner[q], q); }
        for (int q = 0; q < d.s; ++q) { if (plan.seenBy[leaf.boundary[q]] == i) { inject(leaf.boundary[q], d.inner + q); } }
    }
    // Sources within the branches of a leaf.
    void mix_branches(MixBuilder& mix, const Seat& at) {
        const size_t k = at.group;
        const GroupPlan& p = plan.groups[k];
        const Leaf& leaf = plan.leaves[p.leaves[at.lane]];
        for (size_t j = 0; j < leaf.branches.size(); ++j) {
            const auto& b = net.branches[leaf.branches[j]];
            const Place& x = p.layout->place[j];
            for (const auto& t : b.phaseOffset) { cell(mix.weights(t.signal), plan.domains[p.domain]->members[j].pair, at) += static_cast<double>(t.factor); }
            tilted[k] |= b.offset != 0;
            if (!b.noisy && b.current.empty()) { continue; }
            if (x.drive < 0) { throw NotCovered{"driven capacitor"}; }
            driveOf[leaf.branches[j]] = static_cast<int>(drives.size());
            for (const auto& t : b.current) { feeds[k].push_back({static_cast<int>(drives.size()), t.signal, static_cast<double>(b.a * t.factor)}); }
            drives.push_back(groups[k].state + 4 * x.drive + (x.lane < 0 ? static_cast<int>(at.lane) : x.lane));
            restless[k] |= b.noisy;
        }
    }
    void build_mixes() {
        const size_t count = groups.size();
        mixOf.assign(count, -1);
        std::vector<size_t> at(count, 0);
        size_t room = 0, weights = 0;
        for (size_t k = 0; k < count; ++k) {
            driveFirst.push_back(static_cast<int>(drives.size()));
            Mix mix;
            mix.rows = groups[k].R + groups[k].S;
            MixBuilder builder{mix, {}};
            for (size_t lane = 0; lane < plan.groups[k].leaves.size(); ++lane) { mix_injections(builder, {k, lane}); mix_branches(builder, {k, lane}); }
            if (mix.signal.empty()) { continue; }
            mixOf[k] = static_cast<int>(mixes.size());
            at[k] = room;
            room += padded(4 * static_cast<size_t>(mix.rows));
            weights += padded(mix.weight.size());
            mixes.push_back(std::move(mix));
        }
        driveFirst.push_back(static_cast<int>(drives.size()));
        sourceVectors = make_buffer(room);
        for (size_t k = 0; k < count; ++k) { if (mixOf[k] >= 0) { groups[k].source = sourceVectors.get() + at[k]; } }
        sourceWeights = make_buffer(weights);
        weights = 0;
        for (auto& m : mixes) {
            m.packed = std::copy(m.weight.begin(), m.weight.end(), sourceWeights.get() + weights) - m.weight.size();
            weights += padded(m.weight.size());
            std::vector<double>().swap(m.weight);
        }
    }
    // Currents into separators that no leaf touches.
    void build_upper_sources() {
        for (int v = 0; v < net.vertices; ++v) {
            if (plan.seenBy[v] >= 0) { continue; }
            for (const auto& t : net.injected[v]) {
                if (plan.upperOf[v] < 0) { throw NotCovered{"source without a circuit"}; }
                upperSources.push_back({plan.upperOf[v], unknownAt[v] - uppers[plan.upperOf[v]].at, t.signal, static_cast<double>(t.factor)});
            }
        }
        std::stable_sort(upperSources.begin(), upperSources.end(), [](const UpperSource& a, const UpperSource& b) { return a.upper < b.upper; });
        for (size_t k = 0, q = 0; k <= uppers.size(); ++k) { while (q < upperSources.size() && upperSources[q].upper < static_cast<int>(k)) { ++q; } upperSourceFirst.push_back(static_cast<int>(q)); }
    }
    // Which groups and upper blocks a signal reaches.
    void index_signals() {
        signals.assign(net.signals.size(), 0.0);
        groupsWith.resize(signals.size());
        uppersWith.resize(signals.size());
        const auto note = [](std::vector<int>& v, int k) { if (v.empty() || v.back() != k) { v.push_back(k); } };
        for (int k = 0; k < static_cast<int>(groups.size()); ++k) {
            if (mixOf[k] >= 0) { for (const int s : mixes[mixOf[k]].signal) { note(groupsWith[s], k); } }
            for (const auto& f : feeds[k]) { note(groupsWith[f.signal], k); }
        }
        for (const auto& s : upperSources) { note(uppersWith[s.signal], s.upper); }
    }
    void build_sources(const std::vector<Function>& functions) {
        feeds.resize(groups.size());
        restless.assign(groups.size(), 0);
        tilted.assign(groups.size(), 0);
        driveOf.assign(net.branches.size(), -1);
        build_mixes();
        fed.assign(drives.size(), 0.0);
        build_upper_sources();
        index_signals();
        stale.assign(groups.size(), 0);
        for (size_t k = 0; k < functions.size(); ++k) { sources.push_back({functions[k]}); sources.back().type = net.sourceType[k]; }
        for (size_t s = 0; s < net.signals.size(); ++s) { sources[net.signals[s].source].signal[static_cast<int>(net.signals[s].kind)] = static_cast<int>(s); }
        for (size_t k = 0; k < sources.size(); ++k) {
            const auto& s = sources[k];
            const bool recorded = std::any_of(request.sources.begin(), request.sources.end(), [&](const auto& r) { return r.first == k; });
            if (recorded || s.signal[0] >= 0 || s.signal[1] >= 0 || s.signal[2] >= 0) { live.push_back(static_cast<int>(k)); }
        }
    }

    // Whatever drives a packet with such a junction goes through unsteady_noise(), so it is written to the data of that.
    void build_unsteady() {
        shotOf.assign(net.noise.size(), -1);
        if (net.unsteady.empty()) { return; }
        std::map<std::pair<int, int>, UnsteadyRow> rows; // by group and place of the drive
        for (const auto& u : net.unsteady) { const auto at = place_of(u.branch); rows[{at.group, at.place.drive}]; }
        unsteadyData = make_buffer(4 * unsteadyPackets * rows.size());
        double* data = unsteadyData.get();
        for (auto& entry : rows) { entry.second.data = data; data += 4 * unsteadyPackets; }
        for (auto& u : net.unsteady) {
            const auto [k, x, m] = place_of(u.branch);
            UnsteadyRow& r = rows[{k, x.drive}];
            r.row = static_cast<uint16_t>(x.row); r.state = static_cast<uint16_t>(x.state); r.drive = static_cast<uint16_t>(x.drive); r.folded = x.folded;
            double* const d = r.data + x.lane;
            d[4 * FoldA] = m.a; d[4 * FoldB] = m.b; d[4 * PhaseOffset] = m.offset; d[4 * MinusCritical] = -m.critical; d[4 * Heat] = u.heat;
            if (u.source >= 0) {
                r.shot = true;
                r.quantum = u.second >= 0;
                if (u.curve) { r.curved = true; r.curve[x.lane] = u.curve.get(); r.perPhase[x.lane] = u.perPhase; curves.push_back(u.curve); }
                d[4 * NoiseGain] = static_cast<double>(net.branches[u.branch].a * net.noise[u.source].gain);
                shotOf[u.source] = static_cast<int>(shots.size());
                shots.push_back({d, u.source, u.second, u.leak, k});
            }
            if (u.drift) { r.drifts = true; drifts.push_back({d, std::move(*u.drift)}); }
        }
        std::map<const double*, double*> moved;
        for (const auto& [at, r] : rows) { moved[groups[at.first].state + 4 * r.drive] = r.data; }
        for (auto& d : drives) { const auto lane = (d - arena.get()) & 3; if (const auto it = moved.find(d - lane); it != moved.end()) { d = it->second + lane; } }
        std::vector<std::pair<int, size_t>> first;
        for (const auto& [at, r] : rows) {
            if (first.empty() || first.back().first != at.first) { if (!first.empty()) { unsteadyRows.push_back({}); } first.push_back({at.first, unsteadyRows.size()}); }
            unsteadyRows.push_back(r);
        }
        unsteadyRows.push_back({});
        for (const auto& [k, at] : first) { groups[k].unsteady = unsteadyRows.data() + at; }
    }

    void build_noise() {
        const size_t count = net.noise.size();
        gain.resize(count);
        into.assign(count, -1);
        level.assign(drives.size(), 0.0);
        goal = level;
        for (size_t k = 0; k < count; ++k) {
            const auto& s = net.noise[k];
            loudness.push_back(s.amplitude);
            noisy = noisy || s.amplitude != 0;
            if (s.branch < 0 || shotOf[k] >= 0) { continue; }
            into[k] = driveOf[s.branch];
            gain[k] = static_cast<double>(net.branches[s.branch].a * s.gain * s.amplitude);
            loud.push_back(into[k]);
        }
        std::sort(loud.begin(), loud.end());
        loud.erase(std::unique(loud.begin(), loud.end()), loud.end());
    }

    void build_rest() {
        const int count = static_cast<int>(groups.size()), blocks = static_cast<int>(uppers.size());
        awake.assign(count, 1);
        watched.assign(count, 0);
        lastChange.assign(count, 0.0);
        limit.assign(count + blocks, stirring);
        fedAt.assign(count, std::numeric_limits<int64_t>::min());
        size_t widest = 0;
        for (const auto& p : plan.groups) { cost.push_back(p.cost); totalCost += cost.back(); widest = std::max(widest, p.layout->past.size()); }
        stateBefore = make_buffer(4 * widest);
        widestPast = widest;
        heldBoundary.assign(boundaryAt.size(), 0.0);
        busyBelow.assign(blocks, 0);
        upperChanged.assign(blocks, 0);
        solved.assign(blocks, 1);
        std::vector<int> blockOf(unknowns, -1);
        for (int k = 0; k < blocks; ++k) { std::fill_n(blockOf.begin() + uppers[k].at, uppers[k].n, k); }
        for (int k = 0; k < count + blocks; ++k) {
            const int* b = k < count ? groups[k].boundary : uppers[k - count].boundary;
            std::vector<int> above;
            for (int j = 0; j < (k < count ? width(k) : uppers[k - count].s); ++j) { above.push_back(blockOf[b[j]]); }
            std::sort(above.begin(), above.end());
            above.erase(std::unique(above.begin(), above.end()), above.end());
            if (k < count || busyBelow[k - count]) { for (const int p : above) { ++busyBelow[p]; } }
            parent.insert(parent.end(), above.begin(), above.end());
            parentFirst.push_back(static_cast<int>(parent.size()));
        }
    }
    int width(int k) const { return groups[k].s * (groups[k].stack ? 4 : 1); }

    void build_gaps() {
        for (size_t k = 0; k < groups.size(); ++k) {
            const auto& p = plan.groups[k];
            const auto& members = plan.domains[p.domain]->members;
            gapsOf.push_back(gapAt.size());
            if (std::none_of(members.begin(), members.end(), [](const Member& m) { return std::isfinite(m.subgap); })) { continue; }
            gapAt.resize(gapAt.size() + 4 * p.layout->checks.size(), -1);
            for (size_t j = 0; j < members.size(); ++j) {
                const Member& m = members[j];
                if (!std::isfinite(m.subgap)) { continue; }
                const Place& x = p.layout->place[j];
                size_t check = 0;
                while (p.layout->checks[check].state != x.state) { ++check; }
                for (size_t q = 0; q < p.leaves.size(); ++q) {
                    const Branch& b = net.branches[plan.leaves[p.leaves[q]].branches[j]];
                    const int lane = x.lane < 0 ? static_cast<int>(q) : x.lane, noise = b.noise >= 0 && net.noise[b.noise].amplitude != 0 ? b.noise : -1;
                    gapAt[gapsOf.back() + 4 * check + lane] = static_cast<int>(gaps.size());
                    gaps.push_back({static_cast<int>(k), lane, 4 * x.row + lane, m.pair, x.folded ? 4 * (x.state + 4) + lane : -1, m.a, m.b, b.normal, {b.beyond[0], b.beyond[1]}, b.smooth, noise, noise >= 0 && net.noise[noise].branch >= 0 ? -net.noise[noise].gain : 0});
                }
            }
        }
        context->crossings = &crossings;
        reached.assign(uppers.size(), 0);
    }

    // ------------------------------------------------------------------------------------------------ recording
    // Right after a group has taken a step: what its inner vertices will follow from once the boundary values are known.
    void note_currents(const Group& g, const Context& c) {
        const double* J = c.current;
        for (auto& t : watches[g.watch].leaves) { for (int j = 0; j < t.n; ++j) { t.x[j] = g.stack ? J[4 * j + t.lane] : J[j]; } }
    }
    // turn: of the last step the group took
    void observe(const Group& g, int turn) {
        Watch& w = watches[g.watch];
        for (auto& t : w.leaves) {
            for (int b = 0; b < t.s; ++b) { t.x[t.n + b] = X[g.boundary[g.stack ? 4 * b + t.lane : b]]; }
            for (size_t r = 0; r < t.slots.size(); r += 4) {
                alignas(32) double y[4];
                combine(t.matrix.get() + r * (t.n + t.s), 1, t.x.get(), t.n + t.s, zeros.get(), y);
                for (size_t k = r; k < std::min(r + 4, t.slots.size()); ++k) { slotValue[t.slots[k]] = y[k - r]; }
            }
        }
        for (const auto& t : w.branches) {
            const double* z = g.state + 4 * t.state + t.lane;
            const bool ring = is_junction(t.kind) || t.kind == PlainCapacitor;
            const double J = ring ? z[16] : is_line(t.kind) ? z[8] : t.kind == LineSection ? z[12] : z[4], phase = t.a * g.phase[4 * t.row + t.lane] + t.b * J;
            double value = t.w.phase * phase + t.w.J * J;
            if (ring) {
                const double a = z[4 * (turn & 3)], b = z[4 * ((turn - 1) & 3)], c = z[4 * ((turn - 2) & 3)], d = z[4 * ((turn - 3) & 3)];
                value += t.w.past * ((4 * a - b) / 3) + t.w.rate1 * (a - (4 * b - c) / 3) + t.w.rate2 * (b - (4 * c - d) / 3);
            } else if (is_line(t.kind)) { value += t.w.past * z[12] + t.w.wave * z[16]; }
            else if (t.kind == LineSection) { value += t.w.rate1 * z[0] + t.w.past * z[4] + t.w.wave * z[8]; }
            slotValue[t.slot] = value;
        }
    }
    // What a recorded value takes from the separators, sources and noise of the last step, before these move on.
    void observe_shared() {
        for (const auto& t : shared) { double v = 0; for (const auto& [k, c] : t.x) { v += c * X[k]; } slotValue[t.slot] = v; }
        for (size_t o = 0; o < outputs.size(); ++o) {
            const auto& out = outputs[o];
            if (out.sources.empty() && out.noise.empty()) { continue; }
            double v = 0;
            for (const auto& [k, c] : out.sources) { v += c * signals[k]; }
            for (const auto& [k, c] : out.noise) { v += c * (shotOf[k] >= 0 ? shots[shotOf[k]].data[4 * NoiseNow] : loudness[k] * noise_now(k)); }
            sourceValue[o] = v;
        }
    }
    void record(int64_t step) {
        double* row = tape.data() + static_cast<size_t>(taped) * outputs.size();
        for (size_t o = 0; o < outputs.size(); ++o) { double v = sourceValue[o]; for (int k = outputs[o].first; k < outputs[o].last; ++k) { v += slotValue[k]; } row[o] = v; }
        if (step < 0) { for (size_t o = 0; o < outputs.size(); ++o) { request.before[o][static_cast<size_t>(-step - 1)] = row[o]; } }
        else if (++taped == tapeRows) { write_tape(); }
    }
    void write_tape() { // turned from steps to histories, a block at a time
        double sum = 0; // zero unless something is not a finite number
        for (size_t o = 0; o < outputs.size(); ++o) { auto& v = *request.histories[o]; const size_t n = v.size(); v.resize(n + taped); for (int t = 0; t < taped; ++t) { v[n + t] = tape[t * outputs.size() + o]; sum += v[n + t] * 0.0; } }
        overflow = overflow || sum != 0;
        taped = 0;
    }

    // ------------------------------------------------------------------------------------------------ one step
    double* held(const int* boundary) { return heldBoundary.data() + (boundary - boundaryAt.data()); }
    // Rounding keeps large phases in motion, so no limit is smaller than that.
    static double at_least_rounding(double x, double size) { return std::max(x, 32 * std::numeric_limits<double>::epsilon() * size); }
    void hold_block(int q) { limit[groups.size() + q] = at_least_rounding(stirring, hold_boundary(X.get(), uppers[q].boundary, uppers[q].s, held(uppers[q].boundary))); }
    // The block that uses the result of a group or block (numbered after the groups) has one more or less to wait for.
    void count_busy(int k, int by) {
        for (int q = parentFirst[k]; q < parentFirst[k + 1]; ++q) {
            int& busy = busyBelow[parent[q]];
            const bool before = busy > 0;
            busy += by;
            if (before == (busy > 0)) { continue; }
            if (before) { hold_block(parent[q]); }
            count_busy(static_cast<int>(groups.size()) + parent[q], by);
        }
    }
    void wake(int k) { // its past phases need no care: they were all the same when it went to rest
        if (awake[k]) { return; }
        awake[k] = 1;
        --asleep;
        restingCost -= cost[k];
        resting.erase(std::find(resting.begin(), resting.end(), k));
        segmentsStale = true;
        watched[k] = 0;
        count_busy(k, 1);
    }
    bool hears_new_waves(const Context& c, int k) const {
        const Layout& l = *plan.groups[k].layout;
        return (l.between ? repeat_waves<true> : repeat_waves<false>)(c, groups[k].port, l.ports, heldWaves.get() + heldAt[k], limit[k]);
    }
    void put_to_rest() { // once the step is complete
        // The state has settled with the separator values of the last step. If they move just now, so will the state.
        settled.erase(std::remove_if(settled.begin(), settled.end(), [&](int k) { return boundary_stirs(X.get(), groups[k].boundary, width(k), held(groups[k].boundary), limit[k]); }), settled.end());
        double saved = restingCost;
        for (const int k : settled) { saved += cost[k]; }
        if (saved >= 0.05 * totalCost) { // otherwise not worth the trouble
            if (!asleep) { for (int q = 0; q < static_cast<int>(uppers.size()); ++q) { hold_block(q); } }
            for (const int k : settled) {
                awake[k] = 0;
                ++asleep;
                resting.push_back(k);
                count_busy(k, -1);
                if (k < plan.withLines) { note_waves(*context, groups[k].port, plan.groups[k].layout->ports, heldWaves.get() + heldAt[k]); }
            }
            restingCost = saved;
            segmentsStale = true;
        }
        settled.clear();
    }
    void find_segments() {
        segments.clear();
        segmentsStale = false;
        for (int k = 0; k < static_cast<int>(groups.size()); ++k) {
            if (!awake[k]) { continue; }
            const bool near = k < plan.near, seen = groups[k].watch >= 0;
            if (!segments.empty() && segments.back().last == k && segments.back().near == near && segments.back().watched == seen) { ++segments.back().last; }
            else { segments.push_back({k, k + 1, near, seen}); }
        }
    }
    // Called every `checkEvery` steps with the largest change since the last call. When only the slowest motion of a
    // group is left, its changes shrink by a constant factor, so what is still to come is change^2 / (before - change).
    bool has_settled(int k, double change, double still) {
        const double before = std::exchange(lastChange[k], change);
        if (watched[k] < 2) { ++watched[k]; return false; }
        if (tilted[k] && change > before) { return false; } // a junction that begins to fall from the top of its potential moves very slowly at first
        return change <= still && (change <= 0.01 * still || change * change <= still * (before - change));
    }

    void update_sources(double time, int64_t step) {
        if (time >= nextWake) {
            nextWake = std::numeric_limits<double>::infinity();
            for (size_t z = 0; z < constant.size();) {
                const int k = constant[z];
                if (time >= sources[k].wake) { live.push_back(k); sources[k].same = 0; constant[z] = constant.back(); constant.pop_back(); }
                else { nextWake = std::min(nextWake, sources[k].wake); ++z; }
            }
        }
        for (size_t z = 0; z < live.size();) {
            const int k = live[z];
            Source& s = sources[k];
            // 4/3 of the last value minus 1/3 of the one before, in a form that stays put when both are equal.
            const auto history = [](double last, double older) { return last + (last - older) / 3.0; };
            const double before = s.value, past = history(s.phase1, s.phase2);
            s.value = s.f.value(time);
            double now[3];
            if (s.type == SourceType::Phase) { now[1] = s.value; now[0] = (now[1] - past) / phasePerVolt; } else { now[0] = s.value; now[1] = phasePerVolt * now[0] + past; }
            now[2] = (3.0 / (2.0 * h)) * (now[0] - history(s.volt1, s.volt2));
            s.phase2 = s.phase1; s.phase1 = now[1];
            s.volt2 = s.volt1; s.volt1 = now[0];
            bool changed = s.value != before;
            for (int q = 0; q < 3; ++q) {
                const int signal = s.signal[q];
                if (signal < 0 || signals[signal] == now[q]) { continue; }
                signals[signal] = now[q];
                changed = true;
                for (const int g : groupsWith[signal]) { if (!stale[g]) { stale[g] = 1; staleGroups.push_back(g); } }
                for (const int u : uppersWith[signal]) { upperChanged[u] = 1; }
            }
            s.same = changed ? 0 : s.same + 1;
            // Once everything derived from it repeats, a source need not be looked at while it is constant.
            if (s.same >= 4 && (s.wake = s.f.held_until(time)) > time) {
                if (std::isfinite(s.wake)) { constant.push_back(k); nextWake = std::min(nextWake, s.wake); }
                live[z] = live.back();
                live.pop_back();
            } else { ++z; }
        }
        now.stale = !staleGroups.empty();
        for (const int k : staleGroups) {
            fedAt[k] = step;
            wake(k);
            if (!team) { feed_group(k, scratchSignals); }
        }
        staleGroups.clear();
    }
    // What the sources contribute to a group, after one of them has changed.
    void feed_group(int k, std::vector<double>& values) {
        stale[k] = 0;
        if (mixOf[k] >= 0) {
            const Mix& m = mixes[mixOf[k]];
            double* const destination = sourceVectors.get() + (groups[k].source - sourceVectors.get());
            const int n = static_cast<int>(m.signal.size());
            if (n <= 3 && m.rows <= 12) {
                mix_few(m.packed, m.rows, signals.data(), m.signal.data(), n, destination);
            } else {
                values.resize(std::max(values.size(), m.signal.size()));
                for (size_t j = 0; j < m.signal.size(); ++j) { values[j] = signals[m.signal[j]]; }
                combine(m.packed, m.rows, values.data(), n, zeros.get(), destination);
            }
        }
        for (const auto& f : feeds[k]) { fed[f.drive] = 0; }
        for (const auto& f : feeds[k]) { fed[f.drive] += f.weight * signals[f.signal]; }
        for (const auto& f : feeds[k]) { drives[f.drive][0] = fed[f.drive] + level[f.drive]; }
    }

    void update_noise(double time) {
        auto& clock = net.clock;
        if (!noisy || time < clock.delay) { return; }
        size_t ticks = 0;
        if (clock.end <= clock.begin) { clock.end = clock.begin + clock.interval; }
        while (time >= clock.end) { clock.begin = clock.end; clock.end = clock.begin + clock.interval; ++ticks; }
        if (ticks || !noiseBegun) {
            if (ticks) { draw_lines(net.first, NoiseStream::Thermal, ticks); draw_lines(net.second, NoiseStream::Shot, ticks); }
            const auto &from = net.first.from, &to = net.first.to;
            const size_t count = from.size();
            for (const int d : loud) { level[d] = goal[d]; goal[d] = 0; }
            if (ticks != 1 || !noiseBegun) { for (const int d : loud) { level[d] = 0; } for (size_t k = 0; k < count; ++k) { if (into[k] >= 0) { level[into[k]] += gain[k] * from[k]; } } }
            for (size_t k = 0; k < count; ++k) { if (into[k] >= 0) { goal[into[k]] += gain[k] * to[k]; } }
            for (const int d : loud) { drives[d][0] = fed[d] + level[d]; drives[d][4] = goal[d] - level[d]; }
            for (const auto& s : shots) {
                const double amplitude = net.noise[s.source].amplitude;
                const auto put = [&](const NoiseLines& l, int k, int at, int rise) { s.data[4 * at] = amplitude * l.from[k]; s.data[4 * rise] = amplitude * (l.to[k] - l.from[k]); };
                put(net.first, s.source, FirstLine, FirstRise);
                if (s.second >= 0) { put(net.second, s.second, SecondLine, SecondRise); }
            }
            noiseBegun = true;
        }
        ramp = (time - clock.begin) / (clock.end - clock.begin);
        std::fill_n(context->ramp, 4, ramp);
    }
    // The next numbers of all sources of a sequence. Each source draws all of its numbers before the next one does.
    void draw_lines(NoiseLines& lines, NoiseStream stream, size_t ticks) {
        const size_t count = lines.from.size();
        drawn.resize(std::max(drawn.size(), count * ticks));
        Rng::normals_noise(drawn.data(), count * ticks, stream);
        for (size_t t = 0; t < ticks; ++t) {
            lines.from.swap(lines.to);
            for (size_t k = 0; k < count; ++k) { lines.to[k] = drawn[k * ticks + t] / net.clock.scale; }
            double* x = lines.to.data();
            for (auto& run : lines.runs) {
                for (size_t s = 0; s < run.plain; ++s) { filter(run.stages[s], x, run.state[s].data(), run.count); }
                if (run.plain < run.stages.size()) { shape(run.stages.data() + run.plain, run.stages.size() - run.plain, x, run.shaped.data(), 0, run.count); }
                x += run.count;
            }
        }
    }
    void update_drifts(double time) {
        if (drifts.empty() || time < 0) { return; }
        if (time >= driftEnd) {
            for (auto& d : drifts) {
                d.noise.value(time);
                const auto& line = d.noise.line; // all of them have the same clock
                d.data[4 * DriftLine] = line.from;
                d.data[4 * DriftRise] = line.to - line.from;
                driftBegin = line.begin;
                driftEnd = line.end;
            }
        }
        std::fill_n(context->drift, 4, (time - driftBegin) / (driftEnd - driftBegin));
    }

    double noise_now(int k) const { return noiseBegun ? net.first.from[k] + (net.first.to[k] - net.first.from[k]) * ramp : 0; }

    void turn_rings(int64_t step) {
        if (step <= 0) { return; }
        std::memset(context->begun, 255, sizeof context->begun);
        for (size_t k = 0; k < ringAt.size(); ++k) { if (waves[k].ring) { waves[k].turn(ringAt[k]); } }
        if (!losses.count()) { return; }
        const auto noise = [this](int k) { return noise_now(k); };
        const int rows = losses.packets(), many = team ? team->at_work() : 1;
        if (many < 2 || (losses.cost < 3000 && !request.threadsVary)) { losses.turn(0, rows, noise); return; } // a meeting of the threads would cost more
        team->together([&](int lane) { losses.turn(rows * lane / many, rows * (lane + 1) / many, noise); });
    }

    void solve_separators() {
        Context& c = *context;
        const int blocks = static_cast<int>(uppers.size()), count = static_cast<int>(groups.size());
        for (int k = 0; k < blocks; ++k) {
            if (asleep) {
                if (upperChanged[k]) { for (int q = parentFirst[count + k]; q < parentFirst[count + k + 1]; ++q) { upperChanged[parent[q]] = 1; } }
                else if (!busyBelow[k]) { continue; }
            }
            const Upper& u = uppers[k];
            gather_slots(c.arena, u, c.z);
            for (int q = upperSourceFirst[k]; q < upperSourceFirst[k + 1]; ++q) { c.z[upperSources[q].row] += upperSources[q].weight * signals[upperSources[q].signal]; }
            combine(u.F, u.R + u.S, c.z, u.n, zeros.get(), u.result);
        }
        for (int k = blocks; k-- > 0;) {
            const Upper& u = uppers[k];
            if (asleep && !busyBelow[k]) {
                solved[k] = upperChanged[k] || stirs(count + k, u.boundary, u.s);
                if (!solved[k]) { continue; }
                hold_block(k);
            }
            solved[k] = 1;
            upperChanged[k] = 0;
            solve_upper(c, u);
        }
    }
    void stir_groups() {
        for (size_t z = 0; z < resting.size();) {
            const int k = resting[z];
            if (stirs(k, groups[k].boundary, width(k))) { wake(k); } else { ++z; }
        }
    }

    // How the separator values change per unit of J of a junction.
    const std::vector<double>& answer(int id) {
        const auto [it, fresh] = answers.try_emplace(id);
        if (!fresh) { return it->second; }
        const Gap& q = gaps[id];
        const Group& g = groups[q.group];
        const int count = static_cast<int>(groups.size()), blocks = static_cast<int>(uppers.size());
        std::vector<double> x(unknowns + 8, 0.0);
        if (!quietArena) { // calloc: only the parts in use take memory
            quietArena.reset(static_cast<double*>(std::calloc(arenaSize + 8, sizeof(double))));
            if (!quietArena) { throw std::bad_alloc(); }
            other = std::make_unique<Context>();
        }
        void* start = quietArena.get();
        size_t room = (arenaSize + 8) * sizeof(double);
        double* quiet = static_cast<double*>(std::align(64, arenaSize * sizeof(double), start, room));
        double* slot = quiet + (g.slot - arena.get());
        const auto spread = [&](int k) { for (int p = parentFirst[k]; p < parentFirst[k + 1]; ++p) { reached[parent[p]] = 1; } };
        for (int b = 0; b < g.s; ++b) { slot[g.stack ? 4 * b + q.lane : b] = g.N[4 * g.R * b + q.row]; }
        spread(q.group);
        Context& c = *other;
        const auto shifted = [&](const Upper& u) { Upper v = u; v.result = quiet + (u.result - arena.get()); return v; };
        for (int k = 0; k < blocks; ++k) {
            if (!reached[k]) { continue; }
            const Upper u = shifted(uppers[k]);
            gather_slots(quiet, u, c.z);
            combine(u.F, u.R + u.S, c.z, u.n, zeros.get(), u.result);
            spread(count + k);
        }
        Buffer values = make_buffer(unknowns + 4);
        c.X = values.get();
        for (int k = blocks; k-- > 0;) { solve_upper(c, shifted(uppers[k])); }
        std::copy_n(values.get(), unknowns, x.begin());
        for (int k = 0; k < blocks; ++k) { if (reached[k]) { std::fill_n(quiet + (uppers[k].result - arena.get()), 4 * (uppers[k].R + uppers[k].S), 0.0); reached[k] = 0; } }
        std::fill_n(slot, 4 * g.S, 0.0);
        answered += x.size() * sizeof(double);
        it->second = std::move(x);
        return it->second;
    }
    // Sum over the boundary of the group of a junction: operator row times separator values.
    double from_boundary(const Gap& q, const double* x) const {
        const Group& g = groups[q.group];
        double sum = 0;
        for (int b = 0; b < g.s; ++b) { sum += g.N[4 * g.R * b + q.row] * x[g.boundary[g.stack ? 4 * b + q.lane : b]]; }
        return sum;
    }
    const double* column(const Gap& q) const { return groups[q.group].F + 4 * groups[q.group].R * static_cast<ptrdiff_t>(q.column); }

    // The step has been solved as if every junction were below its gap. Those that are not pass an additional current
    //     u = extra * (phase - past) + shift + noise,
    // which in turn changes their phases, through the circuit, by -W u. That leaves a few equations for u; the rest of
    // the circuit then follows from its response to these currents. The result is that of a matrix with the changed
    // conductances, without having to factor it. False: too many at once.
    // NOLINTNEXTLINE(readability-function-size): runs at every step
    bool cross_gaps() {
        constexpr size_t most = 200, memory = size_t(1) << 26;
        if (crossings.size() > most) { return false; }
        ++gapSteps;
        const size_t m = crossings.size();
        active.clear();
        extra.clear();
        steeper.clear();
        bool curved = false;
        for (const auto& x : crossings) {
            const int id = gapAt[gapsOf[x.group - groups.data()] + 4 * x.check + x.lane];
            const Gap& q = gaps[id];
            const bool normal = !(std::fabs(x.ahead) < q.normal);
            auto r = q.region[normal];
            if (q.smooth.width > 0) { // the tangent at the predicted voltage
                const double v = std::fabs(x.ahead) / phasePerVolt;
                const auto line = q.smooth.at(v);
                r = {(line.slope - q.smooth.leak) / phasePerVolt, line.offset, 0};
                if (q.noise >= 0) { r.amplitude = net.noise[q.noise].amplitude * std::sqrt((line.slope + line.offset / v) / q.smooth.leak); }
                curved = true;
            }
            steeper.push_back(r.extra);
            const Group& g = groups[q.group];
            const double phase = q.a * (g.phase[q.row] + from_boundary(q, X.get())) + (q.state < 0 ? 0 : q.b * g.state[q.state]);
            double current = r.extra * (phase - x.past) + (x.ahead < 0 ? -r.shift : r.shift);
            if (q.noise >= 0 && shotOf[q.noise] >= 0) { // it grows with the current
                const Shot& s = shots[shotOf[q.noise]];
                const double ratio = std::sqrt(1 + phasePerVolt * (r.extra + r.shift / std::fabs(x.ahead)) / s.leak);
                double& noise = s.data[4 * NoiseNow];
                current += q.share * (ratio - 1) * noise;
                noise *= ratio;
            } else if (q.noise >= 0) {
                current += q.share * (r.amplitude - net.noise[q.noise].amplitude) * noise_now(q.noise);
                loudness[q.noise] = r.amplitude;
                changedLoudness.push_back(q.noise);
            }
            active.push_back(2 * id + normal);
            extra.push_back(current);
        }
        if (curved || active != activeBefore) { // the equations have changed
            if (answered + m * unknowns * sizeof(double) > memory) { answers.clear(); answered = 0; }
            feedback.assign(m * m, 0.0);
            pivots.assign(m, 0);
            for (size_t c = 0; c < m; ++c) {
                const Gap& from = gaps[active[c] / 2];
                const auto& x = answer(active[c] / 2);
                for (size_t r = 0; r < m; ++r) {
                    const Gap& to = gaps[active[r] / 2];
                    double w = from_boundary(to, x.data());
                    if (to.group == from.group && (!groups[to.group].stack || to.lane == from.lane)) { w += column(from)[to.row]; }
                    w *= to.a * from.a;
                    if (r == c) { w += to.a * to.b; }
                    feedback[r * m + c] = steeper[r] * w + (r == c);
                }
            }
            for (size_t k = 0; k < m; ++k) {
                size_t p = k;
                for (size_t r = k + 1; r < m; ++r) { if (std::fabs(feedback[r * m + k]) > std::fabs(feedback[p * m + k])) { p = r; } }
                pivots[k] = static_cast<int>(p);
                if (p != k) { std::swap_ranges(feedback.begin() + k * m, feedback.begin() + (k + 1) * m, feedback.begin() + p * m); }
                for (size_t r = k + 1; r < m; ++r) {
                    const double f = feedback[r * m + k] /= feedback[k * m + k];
                    if (f != 0) { for (size_t c = k + 1; c < m; ++c) { feedback[r * m + c] -= f * feedback[k * m + c]; } }
                }
            }
            activeBefore = active;
        }
        for (size_t k = 0; k < m; ++k) { std::swap(extra[k], extra[pivots[k]]); }
        for (size_t k = 0; k < m; ++k) { for (size_t r = k + 1; r < m; ++r) { extra[r] -= feedback[r * m + k] * extra[k]; } }
        for (size_t k = m; k-- > 0;) { for (size_t c = k + 1; c < m; ++c) { extra[k] -= feedback[k * m + c] * extra[c]; } extra[k] /= feedback[k * m + k]; }

        for (size_t c = 0; c < m; ++c) {
            const Gap& q = gaps[active[c] / 2];
            Group& g = groups[q.group];
            const double change = -q.a * extra[c], *F = column(q);
            if (q.state >= 0) { g.state[q.state] += change; }
            if (g.watch >= 0) { for (auto& t : watches[g.watch].leaves) { if (!g.stack || t.lane == q.lane) { t.x[q.column] += change; } } }
            const int by = g.stack ? 4 : 1;
            for (int r = g.stack ? q.lane : 0; r < 4 * g.R; r += by) { g.phase[r] += F[r] * change; }
            for (int b = 0; b < g.s; ++b) { g.slot[g.stack ? 4 * b + q.lane : b] += g.N[4 * g.R * b + q.row] * change; }
            settled.erase(std::remove(settled.begin(), settled.end(), q.group), settled.end());
            extra[c] = change;
        }
        for (int k = static_cast<int>(uppers.size()); k-- > 0;) {
            const Upper& u = uppers[k];
            if (solved[k]) { for (size_t c = 0; c < m; ++c) { const double* x = answer(active[c] / 2).data(); for (int j = u.at; j < u.at + u.n; ++j) { X[j] += x[j] * extra[c]; } } }
            else if (stirs(static_cast<int>(groups.size()) + k, u.boundary, u.s)) { hold_block(k); solved[k] = 1; solve_upper(*context, u); }
        }
        return true;
    }
    // Whether a boundary value of a group or block at rest has moved. Only blocks solved in this step can do that.
    bool stirs(int k, const int* boundary, int n) {
        for (int q = parentFirst[k]; q < parentFirst[k + 1]; ++q) { if (solved[parent[q]]) { return boundary_stirs(X.get(), boundary, n, held(boundary), limit[k]); } }
        return false;
    }

    // recording: note what was recorded of the last step; next: this step will be recorded
    // NOLINTNEXTLINE(readability-function-size): runs at every step
    int step_domains(int64_t step, bool recording, bool next) {
        constexpr int64_t checkEvery = 64;
        next = next || (step + 1) % checkEvery == 0; // for groups that may go to rest then
        Context& c = *context;
        const int turn = static_cast<int>(step & 3), count = static_cast<int>(groups.size());
        const RowFunction* rows = row_functions(turn);
        // Waves that arrive within the step leave before anything is received.
        for (int k = 0; k < plan.near; ++k) {
            if (!awake[k]) { continue; }
            groups[k].finish(c.X, groups[k]);
            const auto& near = plan.groups[k].layout->near;
            send_near(c, groups[k], near.data(), near.size());
        }
        if (plan.withLines) {
            for (size_t z = 0; z < resting.size();) {
                const int k = resting[z];
                if (k >= plan.withLines || !hears_new_waves(c, k)) { ++z; continue; }
                wake(k);
                if (k < plan.near) { groups[k].finish(c.X, groups[k]); }
            }
        }
        if (segmentsStale) { find_segments(); }
        visits += count - asleep;
        int limits = 0;
        if (tolerance > 0 && step > 0 && step % checkEvery == 0) { // see who has come to rest
            for (const auto& s : segments) {
                for (int k = s.first; k < s.last; ++k) {
                    Group& g = groups[k];
                    if (!s.near) { g.finish(c.X, g); }
                    if (s.watched) { observe(g, turn + 3); } // what it shows from now on, should it go to rest
                    bool quiet = false;
                    double still = 0;
                    const Layout& l = *plan.groups[k].layout;
                    if (!restless[k]) {
                        const Motion motion = moved(g.phase, restPhases.get() + restAt[k], g.R);
                        const double size = std::max(motion.size, hold_boundary(X.get(), g.boundary, width(k), held(g.boundary)));
                        limit[k] = at_least_rounding(stirring, size);
                        still = at_least_rounding(tolerance, size);
                        quiet = has_settled(k, motion.change, still) && fedAt[k] != step; // the state shows a source only one step later
                    }
                    if (quiet) { note_state(g.state, l.past.data(), l.past.size(), stateBefore.get()); }
                    limits |= step_group(c, g, rows, turn);
                    if (s.watched) { note_currents(g, c); }
                    if (quiet && repeats(g.state, l.rings.data(), l.rings.size(), l.past.data(), l.past.size(), stateBefore.get(), 0.1 * still)) { settled.push_back(k); }
                }
            }
            return limits;
        }
        for (const auto& s : segments) {
            Group *g = groups.data() + s.first, *end = groups.data() + s.last;
            if (!s.watched || !(recording || next)) { limits |= s.near ? step_groups<false>(c, g, end, rows, turn) : step_groups<true>(c, g, end, rows, turn); continue; }
            for (; g != end; ++g) {
                if (!s.near) { g->finish(c.X, *g); }
                if (recording) { observe(*g, turn + 3); }
                limits |= step_group(c, *g, rows, turn);
                if (next) { note_currents(*g, c); }
            }
        }
        return limits;
    }

    // ------------------------------------------------------------------------------------------------ several threads
    // The same step, divided among the lanes of a team. Every group, every separator block and every random number is
    // calculated exactly as with one thread, only by another one, so the results do not depend on the number of lanes
    // or on who does what. What needs an order (lists of junctions beyond their gap, of groups that settle) is put
    // together in the order of the groups.
    struct alignas(128) Now {                                     // what the lanes have to know about the step at hand
        int64_t step = 0;
        double ramp = 0, drift = 0;
        const double *from = nullptr, *to = nullptr, *from2 = nullptr, *to2 = nullptr; // noise lines
        bool recording = false, next = false, check = false, timed = false;
        bool tick = false, fresh = false, stale = false, drawing = false;
    };
    struct alignas(128) Lane {
        std::unique_ptr<Context> own;
        Context* context = nullptr;
        std::vector<Wave> waves;                                  // lane 0 uses those of the engine
        std::vector<int64_t> ringAt;
        int64_t turned = 0;                                       // the step its rings stand at
        Buffer scratch, stateBefore;
        std::vector<Segment> segments;                            // its share of the groups at work
        std::vector<int> settled, stirred;
        std::vector<Crossing> crossings;
        std::vector<double> values, numbers;
        double extra = 0, noiseNow = 0, noiseTime = 0;            // nanoseconds per step it spends on random numbers: as planned, in the step at hand, on average
    };
    Now now;
    std::unique_ptr<Team> team;
    std::vector<std::unique_ptr<Lane>> lanes;
    NoiseAhead ahead;
    std::vector<int> loudFirst, loudDrive, sourceFirst, sourceOf; // per group: its drives with noise; per such drive: its sources
    std::vector<double> sourceGain;
    std::vector<int> shotFirst, shotAt;                           // per group: its shot noise
    std::vector<double> load, sample;                             // per group: nanoseconds per step, as measured; the last measurement
    std::vector<double> nearTime;                                 // per group: the part of `sample` that goes before the rest of the step
    std::vector<int> laneOfGroup;                                 // who takes a group
    std::vector<std::vector<std::pair<int, int>>> suppliers;      // per separator block: the groups and blocks (numbered after the groups) it sums up, and from how many cache lines
    std::vector<double> laneLoad;
    bool divisionStale = true;
    int64_t nextTimed = 5, sharedSteps = 0;                       // the next step to measure; steps with more than one lane at work
    int samples = 0;
    double clockCost = 0;                                         // nanoseconds to read the clock
    std::vector<int> tier;                                        // per separator block: its height above the groups
    std::vector<std::vector<std::vector<int>>> liftOf, sinkOf;    // per tier and lane: blocks to solve upwards; downwards
    int liftTiers = 0, sinkFrom = 0;                              // tiers below this are lifted by the lanes; tiers from 0 to this are sunk by them
    std::vector<char> due;

    static double nanoseconds() { return std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

    // Which noise drives what, by group.
    void index_noise() {
        const int count = static_cast<int>(groups.size());
        std::vector<std::vector<int>> noiseInto(drives.size()), shotsIn(count);
        for (size_t k = 0; k < into.size(); ++k) { if (into[k] >= 0) { noiseInto[into[k]].push_back(static_cast<int>(k)); } }
        size_t q = 0;
        for (int k = 0; k < count; ++k) {
            loudFirst.push_back(static_cast<int>(loudDrive.size()));
            for (; q < loud.size() && loud[q] < driveFirst[k + 1]; ++q) {
                sourceFirst.push_back(static_cast<int>(sourceOf.size()));
                loudDrive.push_back(loud[q]);
                for (const int j : noiseInto[loud[q]]) { sourceOf.push_back(j); sourceGain.push_back(gain[j]); }
            }
        }
        loudFirst.push_back(static_cast<int>(loudDrive.size()));
        sourceFirst.push_back(static_cast<int>(sourceOf.size()));
        for (size_t k = 0; k < shots.size(); ++k) { shotsIn[shots[k].group].push_back(static_cast<int>(k)); }
        for (const auto& v : shotsIn) { shotFirst.push_back(static_cast<int>(shotAt.size())); shotAt.insert(shotAt.end(), v.begin(), v.end()); }
        shotFirst.push_back(static_cast<int>(shotAt.size()));
    }
    // From whose cache lines each upper block reads, and how many.
    void find_suppliers() {
        const int count = static_cast<int>(groups.size()), blocks = static_cast<int>(uppers.size());
        std::vector<int> writer(arenaSize / 8 + 1, -1), seen(arenaSize / 8 + 1, -1);
        const auto writes = [&](int who, const double* from, int n) { for (int j = 0; j < n; ++j) { writer[static_cast<size_t>(from + j - arena.get()) / 8] = who; } };
        for (int k = 0; k < count; ++k) { writes(k, groups[k].slot, 4 * groups[k].S); }
        for (int k = 0; k < blocks; ++k) { writes(count + k, uppers[k].result, 4 * (uppers[k].R + uppers[k].S)); }
        for (int k = 0; k < blocks; ++k) {
            std::map<int, int> lines;
            for (int j = uppers[k].first[0]; j < uppers[k].first[uppers[k].n]; ++j) { const int a = uppers[k].slot[j] / 8; if (seen[a] != k) { seen[a] = k; ++lines[writer[a]]; } }
            suppliers.emplace_back(lines.begin(), lines.end());
        }
    }
    void add_lane() {
        const bool first = lanes.empty();
        lanes.push_back(std::make_unique<Lane>());
        Lane& l = *lanes.back();
        l.context = context.get();
        if (!first) {
            l.own = std::make_unique<Context>(*context);
            l.context = l.own.get();
            l.scratch = make_buffer(2 * net.lineDelay.size() + 8);
            l.waves = waves;
            for (size_t w = 0; w < l.waves.size(); ++w) { if (w != lossyWave) { l.waves[w].out = l.scratch.get(); } }
            l.ringAt.assign(l.waves.size(), 0);
            l.context->waves = l.waves.data();
        }
        l.context->crossings = &l.crossings;
        l.stateBefore = make_buffer(4 * widestPast);
    }
    void start_team() {
        int size = request.threads;
        if (const auto processors = static_cast<int>(std::thread::hardware_concurrency()); processors && !request.threadsVary) { size = std::min(size, processors); }
        if (size < 2) { return; }
        const int count = static_cast<int>(groups.size()), blocks = static_cast<int>(uppers.size());
        // Rough nanoseconds until there are measurements
        for (const double c : cost) { load.push_back(0.3 * c); }
        sample.assign(count, std::numeric_limits<double>::infinity());
        clockCost = 1e9;
        for (int k = 0; k < 100; ++k) { const double a = nanoseconds(), b = nanoseconds(); clockCost = std::min(clockCost, b - a); }
        index_noise();
        due.assign(blocks, 1);
        tier.assign(blocks, 0);
        for (int k = 0; k < blocks; ++k) { for (int j = parentFirst[count + k]; j < parentFirst[count + k + 1]; ++j) { tier[parent[j]] = std::max(tier[parent[j]], tier[k] + 1); } }
        nearTime.assign(count, 0.0);
        laneOfGroup.assign(count, 0);
        find_suppliers();
        for (int k = 0; k < size; ++k) { add_lane(); }
        team = std::make_unique<Team>(size); // of which one is at work at first, see keep_pace()
    }
    void use_lanes(int count) {
        team->use(count);
        segmentsStale = divisionStale = true;
    }
    // Ports in the order of the groups that send from them, so that each lane writes to cache lines of its own. A cache
    // line that one lane writes and another one needs costs about 20 ns.
    void number_ports() {
        std::vector<std::vector<int>> to;
        for (const auto& w : waves) { to.emplace_back(w.ports, -1); }
        to.pop_back();                                            // the last wave is for packets with fewer than four ports
        std::vector<int> next(to.size(), 0);
        const auto number = [&](size_t wave, int column) { int& c = to[wave][column]; if (c < 0) { c = next[wave]++; } };
        for (int k = 0; k < plan.withLines; ++k) {
            for (int j = 0; j < 4 * plan.groups[k].layout->ports; ++j) { const Port& q = groups[k].port[j]; if (static_cast<size_t>(q.wave) < to.size()) { number(q.wave, q.column); } }
        }
        for (size_t w = 0; w < to.size(); ++w) { for (int c = 0; c < waves[w].ports; ++c) { number(w, c); } }
        if (lossyWave < to.size()) { auto old = lossyPorts; for (size_t c = 0; c < old.size(); ++c) { lossyPorts[to[lossyWave][c]] = old[c]; } }
        for (auto& q : ports) { if (static_cast<size_t>(q.wave) < to.size()) { q.partner = to[q.wave][q.partner]; q.column = to[q.wave][q.column]; } }
    }
    // Which lane solves which separator block. A tier is worth a meeting of the lanes if it saves more than that costs.
    void divide_uppers() {
        const int count = static_cast<int>(groups.size()), blocks = static_cast<int>(uppers.size()), many = team->at_work();
        const int tiers = blocks ? *std::max_element(tier.begin(), tier.end()) + 1 : 0;
        const double meeting = request.threadsVary ? 0 : 300;     // nanoseconds
        constexpr double foreign = 8;                             // per cache line, as several are fetched at once
        std::vector<int> by(laneOfGroup);                              // who writes what the blocks sum up
        by.resize(count + blocks, 0);
        std::vector<std::pair<double, int>> row;
        std::vector<double> filled, votes;
        const auto collect = [&](int t, auto price) { row.clear(); double all = 0; for (int k = 0; k < blocks; ++k) { if (tier[k] == t) { row.push_back({-price(uppers[k]), k}); all -= row.back().first; } } std::sort(row.begin(), row.end()); filled.assign(many, 0.0); return all; };
        liftOf.assign(tiers, std::vector<std::vector<int>>(many));
        sinkOf = liftOf;
        liftTiers = sinkFrom = 0;
        for (int t = 0; t < tiers; ++t) {
            const double all = collect(t, [](const Upper& u) { return 20 + 1.5 * (u.first[u.n] - u.first[0]) + 0.35 * u.n * (u.R + u.S); });
            for (const auto& entry : row) {
                const double c = entry.first;
                const int k = entry.second;
                votes.assign(many, 0.0);
                double lines = 0;
                for (const auto& [item, n] : suppliers[k]) { votes[by[item]] += n; lines += n; }
                const auto end = [&](int l) { return filled[l] - c + foreign * (lines - votes[l]); };
                int best = 0;
                for (int l = 1; l < many; ++l) { if (end(l) < end(best)) { best = l; } }
                filled[best] = end(best);
                liftOf[t][best].push_back(k);
                by[count + k] = best;
            }
            if (many > 1 && liftTiers == t && all - *std::max_element(filled.begin(), filled.end()) > meeting) { ++liftTiers; } else { for (const auto& [c, k] : row) { by[count + k] = 0; } }
            const double down = collect(t, [](const Upper& u) { return 15 + 1.0 * u.s + 0.35 * u.s * u.R; });
            for (const auto& [c, k] : row) { const auto least = std::min_element(filled.begin(), filled.end()); *least -= c; sinkOf[t][least - filled.begin()].push_back(k); }
            if (many > 1 && down - *std::max_element(filled.begin(), filled.end()) > meeting) { sinkFrom = t + 1; }
            for (int l = 0; l < many; ++l) { std::sort(liftOf[t][l].begin(), liftOf[t][l].end()); std::sort(sinkOf[t][l].begin(), sinkOf[t][l].end()); }
        }
    }
    // Consecutive groups to each lane, so that all lanes take the same time. Groups are numbered by kind. Dividing them by
    // their place in the circuit instead moves a fifth less data between the lanes, but it was 5 to 16% slower: each lane
    // then needs the matrices of every kind.
    void divide_groups() {
        const int many = team->at_work();
        double total = 0, extra = 0;
        for (const auto& s : segments) { for (int k = s.first; k < s.last; ++k) { total += load[k]; } }
        for (int k = 0; k < many; ++k) { lanes[k]->extra = now.drawing ? lanes[k]->noiseTime : 0; }
        if (now.drawing && !lanes[0]->noiseTime) { for (int q = 0; q < 2; ++q) { const double c = 0.9 * ahead.drawn_per_step(q); lanes[NoiseAhead::drawer(q, many)]->extra += c; } }
        for (int k = 0; k < many; ++k) { extra += lanes[k]->extra; }
        // Room in each lane: up to a common finishing time, but not less than nothing.
        double level = (total + extra) / many;
        for (int pass = 0; pass < 3; ++pass) { double over = 0; int open = 0; for (int k = 0; k < many; ++k) { if (lanes[k]->extra >= level) { over += lanes[k]->extra; } else { ++open; } } level = (total + extra - over) / std::max(1, open); }
        int lane = 0;
        double end = std::max(0.0, level - lanes[0]->extra), done = 0;
        for (int k = 0; k < static_cast<int>(groups.size()); ++k) {
            if (awake[k]) {
                while (lane + 1 < many && done + 0.5 * load[k] > end) { ++lane; end += std::max(0.0, level - lanes[lane]->extra); }
                done += load[k];
            }
            laneOfGroup[k] = lane;
        }
    }
    // How many lanes are worth it? On a busy computer a lane may have to wait for milliseconds until another one gets its
    // processor back, and the team is then many times slower than a single thread. So keep comparing the two, and send
    // the others to sleep while they do not help. Results do not depend on it.
    struct Pace {
        static constexpr double window = 4e6;                     // nanoseconds
        double begun = 0, alone = 0;                              // of the window at hand; per step with a single lane
        int64_t first = 0;                                        // step in which the window begins
        int left = 1, pause = 8;                                  // windows until the other choice is tried; how many after the next failure
    } pace;
    void keep_pace(int64_t step) {
        if (request.threadsVary) { use_lanes(1 + static_cast<int>(static_cast<uint64_t>(step / 16) * 0x9E3779B97F4A7C15ull >> 33) % team->size()); return; }
        const double time = nanoseconds(), passed = time - pace.begun;
        if (pace.begun > 0 && passed < Pace::window) { return; }
        const double each = passed / static_cast<double>(std::max<int64_t>(1, step - pace.first));
        const bool measured = pace.begun > 0;
        pace.begun = time;
        pace.first = step;
        if (!measured) { return; }
        const auto change = [&](int count, int windows) { use_lanes(count); pace.left = windows; };
        if (team->at_work() == 1) {
            pace.alone = each;
            if (--pace.left <= 0) { change(team->size(), 64); }   // (try) all lanes
        } else if (pace.alone > 0 && each > 0.95 * pace.alone) {
            change(1, pace.pause);
            pace.pause = std::min(2 * pace.pause, 256);
        } else if (--pace.left <= 0) {
            change(1, 1);                                         // the load may have changed, so measure a single lane again
            pace.pause = 8;
        }
    }
    void prepare_lanes() {
        if (!segmentsStale && !divisionStale) { return; }
        if (segmentsStale) { find_segments(); }
        if (!divisionStale) {                                     // groups woke up or went to rest: is the work still divided evenly?
            const int many = team->at_work();
            laneLoad.assign(many, 0.0);
            for (const auto& s : segments) { for (int k = s.first; k < s.last; ++k) { laneLoad[laneOfGroup[k]] += load[k]; } }
            for (int k = 0; k < many; ++k) { laneLoad[k] += lanes[k]->extra; }
            divisionStale = *std::max_element(laneLoad.begin(), laneLoad.end()) * many > 1.15 * std::accumulate(laneLoad.begin(), laneLoad.end(), 0.0);
        }
        if (divisionStale) { divide_groups(); divide_uppers(); divisionStale = false; }
        for (auto& l : lanes) { l->segments.clear(); }
        for (const auto& s : segments) {
            for (int k = s.first; k < s.last; ++k) {
                auto& mine = lanes[laneOfGroup[k]]->segments;
                if (!mine.empty() && mine.back().last == k && mine.back().near == s.near && mine.back().watched == s.watched) { ++mine.back().last; } else { mine.push_back({k, k + 1, s.near, s.watched}); }
            }
        }
    }
    // Each lane counts on its own what the rings of the delay lines stand at.
    void enter_step(Lane& l) {
        Context& c = *l.context;
        std::fill_n(c.ramp, 4, now.ramp);
        std::fill_n(c.drift, 4, now.drift);
        if (now.step <= 0 || !l.own || l.turned == now.step) { return; }
        std::memset(c.begun, 255, sizeof c.begun);
        for (size_t k = 0; k < l.waves.size(); ++k) {
            Wave& w = l.waves[k];
            if (!w.ring) { continue; }
            int64_t at = l.turned == now.step - 1 && l.turned > 0 ? l.ringAt[k] : (now.step - 1) % w.delay;
            w.turn(at);
            l.ringAt[k] = at;
        }
        l.turned = now.step;
    }
    // Noise at a tick, for the branches of a group: see update_noise().
    void noise_into(int k) {
        for (int q = loudFirst[k]; q < loudFirst[k + 1]; ++q) {
            const int d = loudDrive[q];
            double low = goal[d], sum = 0;
            for (int e = sourceFirst[q]; e < sourceFirst[q + 1]; ++e) { sum += sourceGain[e] * now.to[sourceOf[e]]; }
            if (now.fresh) { low = 0; for (int e = sourceFirst[q]; e < sourceFirst[q + 1]; ++e) { low += sourceGain[e] * now.from[sourceOf[e]]; } }
            level[d] = low;
            goal[d] = sum;
            drives[d][0] = fed[d] + low;
            drives[d][4] = sum - low;
        }
        for (int q = shotFirst[k]; q < shotFirst[k + 1]; ++q) {
            const Shot& s = shots[shotAt[q]];
            const double amplitude = net.noise[s.source].amplitude;
            const auto put = [&](const double* from, const double* to, int j, int at, int rise) { s.data[4 * at] = amplitude * from[j]; s.data[4 * rise] = amplitude * (to[j] - from[j]); };
            put(now.from, now.to, s.source, FirstLine, FirstRise);
            if (s.second >= 0) { put(now.from2, now.to2, s.second, SecondLine, SecondRise); }
        }
    }
    void begin_noise(double time, int64_t step) { // in place of update_noise()
        now.tick = now.fresh = false;
        auto& clock = net.clock;
        if (!noisy || time < clock.delay) { return; }
        if (!noiseBegun) {
            if (clock.end <= clock.begin) { clock.end = clock.begin + clock.interval; }
            ahead.start(net, h, step);
            now.drawing = true;
            segmentsStale = true;
            now.fresh = now.tick = true;
        }
        if (ahead.due() == step) { now.fresh = ahead.take(net) != 1 || now.fresh; now.tick = true; }
        noiseBegun = true;
        now.from = net.first.from.data(); now.to = net.first.to.data(); now.from2 = net.second.from.data(); now.to2 = net.second.to.data();
        ramp = (time - clock.begin) / (clock.end - clock.begin);
        std::fill_n(context->ramp, 4, ramp);
    }

    // The groups of a lane. The first loop is step_domains() for one of 64 steps, the second one that for all others.
    int take_groups(Lane& l) {
        Context& c = *l.context;
        const int64_t step = now.step;
        const int turn = static_cast<int>(step & 3);
        const RowFunction* rows = row_functions(turn);
        int limits = 0;
        for (const auto& s : l.segments) {
            if (!now.check && !now.tick && !now.stale && !now.timed && !(s.watched && (now.recording || now.next))) {
                Group *g = groups.data() + s.first, *end = groups.data() + s.last;
                limits |= s.near ? step_groups<false>(c, g, end, rows, turn) : step_groups<true>(c, g, end, rows, turn);
                continue;
            }
            double before = now.timed ? nanoseconds() : 0;
            for (int k = s.first; k < s.last; ++k) {
                Group& g = groups[k];
                if (stale[k]) { feed_group(k, l.values); }
                if (now.tick) { noise_into(k); }
                if (!s.near) { g.finish(c.X, g); }
                if (now.check) {
                    if (s.watched) { observe(g, turn + 3); }
                    bool quiet = false;
                    double still = 0;
                    const Layout& layout = *plan.groups[k].layout;
                    if (!restless[k]) {
                        const Motion motion = moved(g.phase, restPhases.get() + restAt[k], g.R);
                        const double size = std::max(motion.size, hold_boundary(X.get(), g.boundary, width(k), held(g.boundary)));
                        limit[k] = at_least_rounding(stirring, size);
                        still = at_least_rounding(tolerance, size);
                        quiet = has_settled(k, motion.change, still) && fedAt[k] != step;
                    }
                    if (quiet) { note_state(g.state, layout.past.data(), layout.past.size(), l.stateBefore.get()); }
                    limits |= step_group(c, g, rows, turn);
                    if (s.watched) { note_currents(g, c); }
                    if (quiet && repeats(g.state, layout.rings.data(), layout.rings.size(), layout.past.data(), layout.past.size(), l.stateBefore.get(), 0.1 * still)) { l.settled.push_back(k); }
                } else {
                    if (s.watched && now.recording) { observe(g, turn + 3); }
                    limits |= step_group(c, g, rows, turn);
                    if (s.watched && now.next) { note_currents(g, c); }
                }
                if (now.timed) { const double t = nanoseconds(); sample[k] = nearTime[k] + std::max(1.0, t - before - clockCost); before = t; }
            }
        }
        return limits;
    }
    // Solve a separator block upwards.
    void lift(int k, Context& c) {
        const Upper& u = uppers[k];
        gather_slots(c.arena, u, c.z);
        for (int q = upperSourceFirst[k]; q < upperSourceFirst[k + 1]; ++q) { c.z[upperSources[q].row] += upperSources[q].weight * signals[upperSources[q].signal]; }
        combine(u.F, u.R + u.S, c.z, u.n, zeros.get(), u.result);
    }
    // The same downwards, once the blocks above are solved.
    void sink(int k, Context& c) {
        const Upper& u = uppers[k];
        if (asleep && !busyBelow[k]) {
            solved[k] = upperChanged[k] || stirs(static_cast<int>(groups.size()) + k, u.boundary, u.s);
            if (!solved[k]) { return; }
            hold_block(k);
        }
        solved[k] = 1;
        upperChanged[k] = 0;
        solve_upper(c, u);
    }
    // step_domains() and the upward half of solve_separators().
    // NOLINTNEXTLINE(readability-function-size): runs at every step
    int step_together(int64_t step, bool recording, bool next) {
        constexpr int64_t checkEvery = 64;
        now.step = step;
        now.ramp = ramp;
        now.drift = context->drift[0];
        now.recording = recording;
        now.check = tolerance > 0 && step > 0 && step % checkEvery == 0;
        now.next = next || (step + 1) % checkEvery == 0;
        if (step % 16 == 0) { keep_pace(step); }
        now.timed = step >= nextTimed;                            // an odd distance, so that steps with and without new noise take turns
        if (now.timed) { nextTimed = step + (samples < 256 ? 17 : 509); }
        prepare_lanes();
        if (plan.near) {
            team->together([&](int lane) {
                Lane& l = *lanes[lane];
                enter_step(l);
                for (const auto& s : l.segments) {
                    if (!s.near) { continue; }
                    double before = now.timed ? nanoseconds() : 0;
                    for (int k = s.first; k < s.last; ++k) {
                        groups[k].finish(l.context->X, groups[k]);
                        const auto& near = plan.groups[k].layout->near;
                        send_near(*l.context, groups[k], near.data(), near.size());
                        if (now.timed) { const double t = nanoseconds(); nearTime[k] = std::max(0.0, t - before - clockCost); before = t; }
                    }
                }
            });
        }
        if (plan.withLines) {
            Context& c = *context;
            for (size_t z = 0; z < resting.size();) {
                const int k = resting[z];
                if (k >= plan.withLines || !hears_new_waves(c, k)) { ++z; continue; }
                wake(k);
                if (k < plan.near) { groups[k].finish(c.X, groups[k]); }
            }
        }
        prepare_lanes();
        visits += static_cast<int>(groups.size()) - asleep;
        // Which separator blocks take part
        const int count = static_cast<int>(groups.size()), blocks = static_cast<int>(uppers.size());
        if (asleep) {
            for (int k = 0; k < blocks; ++k) {
                if (upperChanged[k]) { for (int q = parentFirst[count + k]; q < parentFirst[count + k + 1]; ++q) { upperChanged[parent[q]] = 1; } }
                due[k] = upperChanged[k] || busyBelow[k];
            }
        }
        const int many = team->at_work();
        sharedSteps += many > 1;
        team->together([&](int lane) {
            Lane& l = *lanes[lane];
            enter_step(l);
            if (now.drawing) { const double before = now.timed ? nanoseconds() : 0; ahead.contribute(step, lane, many, l.numbers); if (now.timed) { l.noiseNow = nanoseconds() - before; } }
            if (const int limits = take_groups(l)) { team->note(lane, limits); }
            for (int t = 0; t < liftTiers; ++t) {
                team->arrive(lane);
                const auto& mine = liftOf[t][lane];
                if (mine.empty()) { continue; }
                team->await_all(lane);
                for (const int k : mine) { if (!asleep || due[k]) { lift(k, *l.context); } }
            }
        }, liftTiers);
        for (int k = 0; k < blocks; ++k) { if (tier[k] >= liftTiers && (!asleep || due[k])) { lift(k, *context); } }
        for (int k = 0; k < many; ++k) {
            Lane& l = *lanes[k];
            if (!l.crossings.empty()) { crossings.insert(crossings.end(), l.crossings.begin(), l.crossings.end()); l.crossings.clear(); }
            if (now.check && !l.settled.empty()) { settled.insert(settled.end(), l.settled.begin(), l.settled.end()); l.settled.clear(); }
        }
        if (crossings.size() > 1) { std::stable_sort(crossings.begin(), crossings.end(), [](const Crossing& a, const Crossing& b) { return a.group < b.group; }); }
        if (now.check) { std::sort(settled.begin(), settled.end()); }
        if (now.timed) { note_loads(); }
        return team->notes();
    }
    // Averages of recent measurements. A step that was interrupted counts as three ordinary ones at most.
    void note_loads() {
        ++samples;
        const double weight = 1.0 / std::min(samples, 16);
        const auto follow = [&](double& x, double now) { x += weight * ((samples > 4 ? std::min(now, 3 * x) : now) - x); };
        for (size_t k = 0; k < groups.size(); ++k) { if (awake[k]) { follow(load[k], sample[k]); } }
        if (now.drawing) { for (int k = 0; k < team->at_work(); ++k) { follow(lanes[k]->noiseTime, lanes[k]->noiseNow); } }
        if (samples < 8 || samples % 16 == 0) { divisionStale = true; }
    }
    void sink_together() {
        for (int k = static_cast<int>(uppers.size()); k-- > 0;) { if (tier[k] >= sinkFrom) { sink(k, *context); } }
        if (!sinkFrom) { return; }
        team->together([&](int lane) {
            for (int t = sinkFrom; t-- > 0;) {
                for (const int k : sinkOf[t][lane]) { sink(k, *lanes[lane]->context); }
                if (t) { team->arrive(lane); team->await_all(lane); }
            }
        }, sinkFrom - 1);
    }
    void stir_together() {
        const int many = team->at_work();
        if (many == 1 || (resting.size() < 64 && !request.threadsVary)) { stir_groups(); return; }
        team->together([&](int lane) {
            auto& stirred = lanes[lane]->stirred;
            for (size_t z = resting.size() * lane / many, end = resting.size() * (lane + 1) / many; z < end; ++z) { const int k = resting[z]; if (stirs(k, groups[k].boundary, width(k))) { stirred.push_back(k); } }
        });
        for (int lane = 0; lane < many; ++lane) { for (const int k : lanes[lane]->stirred) { wake(k); } lanes[lane]->stirred.clear(); }
    }

    // Values that are not numbers spread but never go away, so looking once at the end is enough.
    bool is_finite() const {
        for (int k = 0; k < unknowns; ++k) { if (!std::isfinite(X[k])) { return false; } }
        return std::all_of(groups.begin(), groups.end(), [](const Group& g) { return std::all_of(g.phase, g.phase + 4 * g.R, [](double x) { return std::isfinite(x); }); });
    }

  public:
    struct Setup {
        Network&                        network;
        const std::vector<Observation>& observed;
        const std::vector<Function>&    functions;
        bool                            retainPlan;
    };
    Engine(const Setup& setup, Plan& division, Buffers& storage, Request& r)
        : net(std::move(setup.network)), plan(division), buffers(storage), arena(storage.arena), X(storage.X), request(r), h(r.h), tolerance(r.restTolerance), stirring(0.1 * tolerance * std::min(1.0, (h / 0.05e-12) * (h / 0.05e-12))), steps(static_cast<int64_t>(r.steps)) {
        groupOf.assign(plan.leaves.size(), -1);
        laneOf = groupOf;
        for (size_t k = 0; k < plan.groups.size(); ++k) { const auto& v = plan.groups[k].leaves; for (size_t q = 0; q < v.size(); ++q) { groupOf[v[q]] = static_cast<int>(k); laneOf[v[q]] = static_cast<int>(q); } }
        for (const auto& value : setup.observed) { for (const auto& x : value.inside) { if (const auto at = place_of(x.branch); !at.place.folded) { keep_currents(plan, at.group); } } }
        build_memory();
        build_outputs(setup.observed);
        build_sources(setup.functions);
        build_unsteady();
        build_noise();
        build_rest();
        build_gaps();
        // The time loop needs neither the matrices nor the bookkeeping that led to them.
        if (!setup.retainPlan) {
            plan.domains.clear();
            plan.uppers.clear();
            plan.leaves.clear();
        }
        net.stamps.clear();
        net.pairs.clear();
        net.branches.clear();
        net.injected.clear();
        net.unsteady.clear();
    }

    // NOLINTNEXTLINE(readability-function-size): runs at every step
    Ending run() {
        // Fading states must not turn into denormal numbers, which are slow.
        const FlushToZero guard;
        // Send consecutive one-step ports in one packet, including on a single thread.
        if (plan.near || request.threads > 1) { number_ports(); }
        start_team();
        if (!lossyPorts.empty()) { losses.build(std::move(lossyPorts), steps); }
        const auto* stored = request.stored;
        size_t place = 0; // position in the list of stored steps
        const auto wanted = [&](int64_t step) {
            if (step < 0) { return step >= -2 && !request.before.empty(); }
            if (!stored) { return true; }
            if (place == stored->size() || (*stored)[place] != step) { return false; }
            ++place;
            return true;
        };
        bool recording = false;
        for (int64_t i = -static_cast<int64_t>(request.startup); i < steps; ++i) {
            if (request.bar && i > 0 && i % 256 == 0) { request.bar->update(static_cast<float>(i)); }
            // The solution of step i - 1 becomes complete during step i.
            if (recording) { observe_shared(); }
            for (const int k : changedLoudness) { loudness[k] = net.noise[k].amplitude; }
            changedLoudness.clear();
            const double time = static_cast<double>(i) * h;
            update_sources(time, i);
            if (team) { begin_noise(time, i); } else { update_noise(time); }
            update_drifts(time);
            turn_rings(i);
            const bool next = wanted(i);
            const int limits = team ? step_together(i, recording, next) : step_domains(i, recording, next);
            if (limits) {
                if (limits & NotFinite) { return Ending::NotFinite; }
                if ((limits & StepTooLarge) && static_cast<double>(i) / static_cast<double>(steps) > 0.01) { return Ending::StepTooLarge; } // start-up transients may be coarse
            }
            if (recording) { record(i - 1); if (overflow) { return Ending::NotFinite; } }
            if (team) { sink_together(); } else { solve_separators(); }
            if (!crossings.empty()) { if (!cross_gaps()) { return Ending::LeftSubgap; } crossings.clear(); }
            if (team) { stir_together(); } else { stir_groups(); }
            if (!settled.empty()) { put_to_rest(); }
            recording = next;
            if (recording && i >= 0) { for (const auto& [k, history] : request.sources) { history->push_back(sources[k].value); } }
        }
        for (size_t k = 0; k < groups.size(); ++k) {
            if (!awake[k]) { continue; }
            groups[k].finish(X.get(), groups[k]);
            if (recording && groups[k].watch >= 0) { observe(groups[k], static_cast<int>((steps - 1) & 3)); }
        }
        if (recording) { observe_shared(); record(steps - 1); }
        write_tape();
        return !overflow && is_finite() ? Ending::Complete : Ending::NotFinite;
    }

    int64_t gap_steps() const { return gapSteps; }
    int threads() const { return team ? team->size() : 1; }
    double shared_steps() const { return static_cast<double>(sharedSteps) / std::max(1.0, static_cast<double>(request.steps + request.startup)); }
    double awake_share() const { return static_cast<double>(visits) / std::max(1.0, static_cast<double>(groups.size()) * static_cast<double>(request.steps + request.startup)); }
};

} // namespace
} // namespace josaic::engine::domains
#endif // JOSAIC_DOMAIN_ENGINE

#ifdef JOSAIC_DOMAIN_ENGINE
namespace {
// Why this solver can't take a circuit, or an empty text.
std::string unsuited(const Matrix& matrix, const SimulationOptions& options, double step) {
    if (!domains::processor_suits()) { return "needs a CPU with AVX2 and FMA"; }
    // Voltages follow from differences of phases here, and their rounding errors grow with 1 / step^2.
    if (step < 0.999e-15) { return "a time step below 1 fs"; }
    const auto& c = matrix.components;
    if (!c.of<VCVS>().empty() || !c.of<VCCS>().empty() || !c.of<CCVS>().empty() || !c.of<CCCS>().empty()) { return "controlled sources"; }
    if (matrix.relevantTraces.empty()) { return "records every unknown"; }
    if (std::any_of(matrix.sourcegen.begin(), matrix.sourcegen.end(), [](const Function& f) { return f.stochastic(); })) { return "random source"; }
    // Histories of lines are kept for the solver's sake; only what a trace asks for is of interest here.
    if (options.retainLineHistories && !c.of<TransmissionLine>().empty()) { return "records the histories of lines"; }
    return {};
}
domains::Request request_for(const Matrix& matrix, const SimulationOptions& options, double step) {
    const auto& junctions = matrix.components.of<JJ>();
    const bool  tunnels   = std::any_of(junctions.begin(), junctions.end(), [&](auto k) { return matrix.components.get<JJ>(k).tunnel != nullptr; });
    domains::Request request;
    request.threads = static_cast<int>(std::clamp(options.stepThreads, 1u, 1024u));
    request.threadsVary = options.stepThreadsVary;
    request.h = step;
    request.restTolerance = options.restTolerance > 0 && tunnels ? std::max(options.restTolerance, options.tunnelRestTolerance) : options.restTolerance;
    return request;
}
// Nothing can happen before the start.
bool starts_quiet(const Matrix& matrix) {
    const auto& junctions = matrix.components.of<JJ>();
    return std::all_of(matrix.sourcegen.begin(), matrix.sourcegen.end(), [](const Function& f) { return f.zero_before_start(); })
        && std::all_of(junctions.begin(), junctions.end(), [&](auto k) { return matrix.components.get<JJ>(k).model.phiOff == 0; });
}
} // namespace

Simulation::Outcome Simulation::run_domains(Matrix& matrix) {
    const auto declined = [&](std::string why) { statistics_.domains = 0; statistics_.domainsDeclined = std::move(why); return Outcome::NotUsed; };
    if (auto why = unsuited(matrix, options_, stepSize_); !why.empty()) { return declined(std::move(why)); }
    auto request = request_for(matrix, options_, stepSize_);
    request.steps = static_cast<size_t>(simSize_);
    if (!starts_quiet(matrix)) { request.startup = static_cast<size_t>(startup_steps()); }
    if (!results.storedSteps.empty()) { request.stored = &results.storedSteps; }
    const auto columns = requested_columns();
    for (const auto k : columns) { request.histories.push_back(&results.xVector[k].value()); }
    if (request.startup) { request.before.resize(columns.size()); }
    for (size_t k = 0; k < results.sourceCurrents.size(); ++k) { if (results.sourceCurrents[k]) { request.sources.push_back({k, &results.sourceCurrents[k].value()}); } }

    domains::Plan temporary;
    domains::Buffers local;
    auto* workspace = options_.workspace;
    if (workspace && !workspace->buffers) { workspace->buffers = std::make_shared<domains::Buffers>(); }
    std::unique_ptr<domains::Engine> engine;
    try {
        auto [net, observed] = domains::reduce(matrix, stepSize_, request.startup == 0, columns);
        auto& plan = domains::make_plan(net, options_.reuseDomainWeight, temporary, workspace ? &workspace->division : nullptr);
        statistics_.domains = plan.leaves.size();
        statistics_.domainGroups = plan.groups.size();
        statistics_.separators = static_cast<size_t>(plan.separators);
        engine = std::make_unique<domains::Engine>(domains::Engine::Setup{net, observed, matrix.sourcegen, &plan != &temporary}, plan, workspace ? *workspace->buffers : local, request);
    } catch (const domains::NotCovered& reason) { return declined(reason.reason); }
    drop_unrequested();
    if (options_.releaseComponentsAfterPrepare) { matrix.release_devices(); }
    ProgressBar bar(!minOut_, "Simulating", request.steps);
    if (!minOut_) { request.bar = &bar; }
    const auto ending = engine->run();
    statistics_.awakeShare = engine->awake_share();
    statistics_.gapSteps = engine->gap_steps();
    statistics_.workers = static_cast<size_t>(engine->threads());
    statistics_.sharedSteps = engine->shared_steps();
    const auto abandoned = [&](const char* why) { declined(why); return Outcome::Abandoned; };
    switch (ending) {
        case domains::Ending::StepTooLarge: return Outcome::StepTooLarge;
        case domains::Ending::LeftSubgap: return abandoned("too many junctions beyond their gap at once");
        case domains::Ending::NotFinite: return abandoned("the solution is not finite");
        case domains::Ending::Complete: break;
    }
    bar.complete();
    for (size_t k = 0; k < request.before.size(); ++k) { if (const auto it = results.phaseBefore.find(columns[k]); it != results.phaseBefore.end()) { it->second = request.before[k]; } }
    statistics_.solverUnknowns = statistics_.separators;
    statistics_.originalUnknowns = static_cast<size_t>(matrix.branchIndex);
    statistics_.domainsDeclined.clear();
    return Outcome::Complete;
}
#else
Simulation::Outcome Simulation::run_domains(Matrix&) {
    statistics_.domains = 0;
    statistics_.domainsDeclined = "not available on this platform";
    return Outcome::NotUsed;
}
#endif
