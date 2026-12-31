// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

// The block solver (-b). Parts of a circuit that share no equation are calculated separately, each with the junctions,
// resistors and node voltages eliminated that a step does not need.

#include "BlockPackets.hpp"
#include "Constants.hpp"
#include "Errors.hpp"
#include "LinearSolver.hpp"
#include "NodalReduction.hpp"
#include "NumericChecks.hpp"
#include "PhaseOffset.hpp"
#include "ProgressBar.hpp"
#include "Simulation.hpp"
#include "SymmetricSolve.hpp"
#include "VectorMath.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <deque>
#include <exception>
#include <limits>
#include <functional>
#include <map>
#include <numeric>
#include <optional>
#include <system_error>
#include <thread>

#ifdef __linux__
#include <sched.h>
#endif

using namespace josaic::engine;

namespace {

using detail::Unknown;

struct SparseMatrix {
    std::vector<int64_t> rp{0}, ci;
    std::vector<double>  nz;
};

// Whether x solves the equations up to rounding. scale: how large x is, by unknown.
template <class Rows, class Scale> bool solved(const Rows& m, const std::vector<double>& x, const std::vector<double>& b, Scale&& scale) {
    for (size_t row = 0; row + 1 < m.rp.size(); ++row) {
        double residual = -b[row], size = std::abs(b[row]);
        for (auto k = static_cast<size_t>(m.rp[row]); k < static_cast<size_t>(m.rp[row + 1]); ++k) {
            const auto column = static_cast<size_t>(m.ci[k]);
            residual += m.nz[k] * x[column];
            size += std::abs(m.nz[k]) * scale(column);
        }
        if (!std::isfinite(residual) || !std::isfinite(size) || std::abs(residual) > 1e-10 * size + 1e-300) { return false; }
    }
    return true;
}

// The equations of a block. Solves the smallest system that works: what is left after eliminating unknowns, with a
// symmetric factorization or with KLU, or else the whole one.
class Equations {
  public:
    SparseMatrix         matrix;
    std::vector<Unknown> kinds;
    std::vector<bool>    needed, written; // unknowns that a step reads, and rows of the right-hand side that it writes
    std::vector<std::pair<size_t, size_t>> equal; // rows whose right-hand sides are the same: the second one is not written
    bool                 linesWithinStep = false;

    size_t dimension = 0, symmetricFallbacks = 0, nodalFallbacks = 0;
    bool   condensed = false, symmetric = false;

    explicit Equations(const SimulationOptions& options) : options_(options) {}

    void prepare() {
        const size_t n = kinds.size();
        eligible_ = options_.condenseNodes && n >= options_.minNodalUnknowns;
        // Without blocks of its own, KLU keeps larger matrices closer to the order of the circuit.
        whole_.emplace(n < 16);
        nodal_.emplace(n < 16);
        if (equal.empty()) { return; }
        aliases_.resize(n);
        std::iota(aliases_.begin(), aliases_.end(), size_t{0});
        for (const auto& [from, to] : equal) { aliases_[to] = from; }
    }

    // Counts steps that were left out, for the schedule of the checks.
    void skip(int64_t steps) { solves_ = static_cast<size_t>(steps); }

    // Call this when the matrix has changed.
    void factor() {
        solves_ = 0;
        // Sub-step line delays add current-sample cross terms. The resulting
        // reduced matrix stays symmetric, but its symbolic LDL fill can exceed
        // the denser guard, so keep the reduction and solve it with KLU rather
        // than discarding the reduction and solving the full system.
        const bool wantSymmetric = options_.symmetricSolve && !linesWithinStep;
        condensed = reduce(options_.symmetricSolve && kinds.size() >= 512) || reduce(false);
        symmetric = condensed && dimension && wantSymmetric && symmetric_.factor(reduction_.rp, reduction_.ci, reduction_.nz);
        if (condensed && dimension && wantSymmetric && !symmetric && reduction_.algebraicNodes()) {
            condensed = reduce(false);
            symmetric = condensed && dimension && symmetric_.factor(reduction_.rp, reduction_.ci, reduction_.nz);
        }
        if (condensed && !dimension) { return; }
        if (symmetric) { return symmetric_.pack_projection(reduction_); }
        if (condensed && wantSymmetric) {
            ++symmetricFallbacks;
            solve_everything();
        }
        if (condensed) { nodal_->factor(reduction_.rp, reduction_.ci, reduction_.nz); }
        else { whole_->factor(matrix.rp, matrix.ci, matrix.nz); }
    }

    // Both have one more entry than there are unknowns, for ground. Without condensation they are swapped.
    void solve(std::vector<double>& rhs, std::vector<double>& x, bool last) {
        const bool check = solves_ < 4 || solves_ % 256 == 0;
        ++solves_;
        if (!condensed || check || last) {
            for (const auto& [from, to] : equal) { rhs[to] = rhs[from]; }
        }
        if (condensed && solve_condensed(rhs, x, check, last)) { return; }
        if (!condensed) {
            whole_->solve(rhs);
            x.swap(rhs);
        }
        if (!detail::bounded_values(x.data(), x.size())) { fail::solver("Non-finite solution; model or numerical range exceeded"); }
    }

  private:
    const SimulationOptions&    options_;
    bool                        eligible_ = false;
    size_t                      solves_   = 0; // since the last factorization
    std::vector<size_t>         aliases_;
    detail::NodalReduction      reduction_;
    detail::SymmetricSolve      symmetric_;
    std::optional<LinearSolver> whole_, nodal_;
    std::vector<double>         unmodified_;

    bool reduce(bool algebraicNodes) {
        const bool reduced = eligible_ && reduction_.build({matrix.rp, matrix.ci, matrix.nz, kinds, needed, written, aliases_, algebraicNodes});
        dimension = reduced ? reduction_.size() : kinds.size();
        return reduced;
    }
    void solve_everything() {
        ++nodalFallbacks;
        eligible_ = condensed = symmetric = false;
        dimension = kinds.size();
    }

    // True if that proved the solution to be finite.
    bool solve_condensed(std::vector<double>& rhs, std::vector<double>& x, bool check, bool last) {
        const std::vector<double>* projected = symmetric && !check ? &symmetric_.solve_projected(reduction_, rhs) : nullptr;
        if (!projected) {
            reduction_.project_from(rhs);
            if (dimension) { solve_reduced(); }
        }
        // Device stamps have finished using the previous solution.
        // Leave unobserved slots alone except on complete reconstructions.
        const bool finite = reduction_.expand_into(rhs, x, check || last, projected);
        return (!(check || last) || verified(rhs, x)) && finite;
    }
    void solve_reduced() {
        auto& b = reduction_.rhs;
        if (symmetric) {
            unmodified_ = b;
            symmetric_.solve(b);
            double largest = 0;
            for (const double value : b) { largest = std::max(largest, std::abs(value)); }
            if (solved(reduction_, b, unmodified_, [&](size_t) { return largest; })) { return; }
            symmetric = false;
            ++symmetricFallbacks;
            nodal_->factor(reduction_.rp, reduction_.ci, reduction_.nz);
            b = unmodified_;
        }
        nodal_->solve(b);
    }
    // Checks a solution against the whole system, and gives up on condensing if it is not accurate.
    bool verified(const std::vector<double>& rhs, const std::vector<double>& x) {
        // Backward error is normalized within physical units.
        // A nearly zero row can inherit roundoff from nonzero
        // neighboring phases/currents; its own tiny terms alone
        // are not a meaningful error scale.
        std::array<double, 3> largest{};
        const auto unit = [&](size_t k) -> double& { return largest[kinds[k] == Unknown::Node ? 0 : kinds[k] == Unknown::JunctionVoltage ? 1 : 2]; };
        for (size_t k = 0; k < kinds.size(); ++k) { unit(k) = std::max(unit(k), std::abs(x[k])); }
        if (solved(matrix, x, rhs, unit)) { return true; }
        solve_everything();
        whole_->factor(matrix.rp, matrix.ci, matrix.nz);
        return false;
    }
};

struct Capture { size_t original, local; std::array<double, 2> phases{}; };

struct Block {
    Equations                        equations;
    std::vector<size_t>              original; // the unknown of the whole circuit, by that of the block
    std::vector<blocks::Junction>    junctions;
    std::vector<CompactResistor>     resistors;
    std::vector<blocks::Capacitor>   capacitors;
    std::vector<blocks::VoltageSource> voltages;
    std::vector<blocks::PhaseSource> phases;
    std::map<int64_t, blocks::Lines> lines; // by delay
    struct Injection { size_t row, source; double coefficient; };
    std::vector<Injection>           injections; // of current sources
    std::vector<Function>            sources;
    std::map<size_t, size_t>         sourceIndex; // by that in the whole circuit
    std::vector<Capture>             captures, before;
    std::vector<std::pair<size_t, size_t>> recorded; // sources whose currents are results
    std::exception_ptr               error;
    bool                             retry = false;
    size_t                           vectorized = 0;

    explicit Block(const SimulationOptions& options) : equations(options) {}

    size_t add_source(const Matrix& matrix, int64_t index) {
        const auto [entry, isNew] = sourceIndex.emplace(static_cast<size_t>(index), sources.size());
        if (isNew) { sources.push_back(matrix.sourcegen[static_cast<size_t>(index)]); }
        return entry->second;
    }
};

// How many steps all blocks have done together.
struct Progress {
    ProgressBar          bar;
    std::atomic<int64_t> done{0};
    void add(int64_t steps) { bar.update(static_cast<double>(done.fetch_add(steps, std::memory_order_relaxed) + steps)); }
};

// Calculates the steps of a block.
class BlockRun {
    Block&               block_;
    Equations&           equations_;
    Results&             results_;
    const double         h_;
    const int64_t        samples_;
    const size_t         n_;
    blocks::Packets      packets_;
    std::vector<double>  x_, rhs_, sourceValues_, angles_, sines_;
    std::vector<size_t>  cleared_;                 // rows that several devices add to
    std::vector<Block::Injection> direct_, added_; // to rows that nothing else writes, and to others
    // Sources come to rest one after the other. The last ones of each list are the first to do so.
    std::vector<double>  restsAt_;
    std::vector<size_t>  moving_;
    size_t               movingInjections_ = 0;
    std::vector<size_t>  ownResistors_;
    std::vector<std::pair<std::vector<double>*, size_t>> histories_, sourceHistories_;
    bool                 vectors_ = false;

    void split_injections() {
        std::vector<size_t> perRow(n_);
        for (const auto& injection : block_.injections) { ++perRow[injection.row]; }
        std::vector<char> added(n_);
        for (const auto& d : block_.junctions) { mark_noise(added, d.d.noise.source, d.d); }
        for (const auto& d : block_.resistors) { mark_noise(added, d.noise, d); }
        for (const auto& injection : block_.injections) {
            const bool alone = perRow[injection.row] == 1 && !equations_.written[injection.row];
            (alone ? direct_ : added_).push_back(injection);
            if (!alone) { added[injection.row] = 1; }
        }
        for (const auto& injection : block_.injections) { equations_.written[injection.row] = true; }
        for (size_t row = 0; row < n_; ++row) {
            if (added[row]) { cleared_.push_back(row); }
        }
    }
    template <class Device> void mark_noise(std::vector<char>& added, const WhiteNoise* noise, const Device& d) {
        if (!noise) { return; }
        for (const auto node : {static_cast<size_t>(d.positive), static_cast<size_t>(d.negative)}) {
            if (node < n_) { added[node] = 1; equations_.written[node] = true; }
        }
    }

    // What the steps read and write. The rest can be eliminated.
    void mark_used() {
        equations_.needed.assign(n_, false);
        equations_.written.assign(n_, false);
        const auto reads  = [&](auto... unknowns) { ((static_cast<size_t>(unknowns) < n_ ? void(equations_.needed[static_cast<size_t>(unknowns)] = true) : void()), ...); };
        const auto writes = [&](int64_t row) { equations_.written[static_cast<size_t>(row)] = true; };
        for (const auto& j : block_.junctions) { reads(j.d.positive, j.d.negative); writes(j.d.variable); writes(j.d.current); }
        for (const auto& d : block_.resistors) { reads(d.positive, d.negative); writes(d.current); }
        for (const auto& d : block_.capacitors) { reads(d.positive, d.negative); writes(d.current); }
        for (const auto& group : block_.lines) {
            for (const auto& line : group.second.lines) {
                equations_.linesWithinStep = equations_.linesWithinStep || line.within_step();
                for (const auto& end : line.ends) { reads(end.positive, end.negative); writes(end.row); }
            }
        }
        for (const auto& d : block_.voltages) { writes(d.current); }
        for (const auto& d : block_.phases) { writes(d.current); }
        for (const auto& capture : block_.captures) { reads(capture.local); }
        for (const auto& capture : block_.before) { reads(capture.local); }
    }

    // A resistor beside a junction has the same phase, and thus the same right-hand side.
    void share_junction_phases() {
        std::map<std::pair<int64_t, int64_t>, const CompactJunction*> junctions;
        for (const auto& j : block_.junctions) {
            if (!j.d.noise.source) { junctions.try_emplace({j.d.positive, j.d.negative}, &j.d); }
        }
        std::vector<CompactResistor> own;
        for (const auto& d : block_.resistors) {
            const auto found = junctions.find({d.positive, d.negative});
            if (d.noise || found == junctions.end()) { own.push_back(d); }
            else { equations_.equal.emplace_back(found->second->variable, d.current); }
        }
        block_.resistors.swap(own);
    }

    void order_sources() {
        for (const auto& source : block_.sources) { restsAt_.push_back(source.constant_after().value_or(std::numeric_limits<double>::infinity())); }
        moving_.resize(block_.sources.size());
        std::iota(moving_.begin(), moving_.end(), size_t{0});
        std::sort(moving_.begin(), moving_.end(), [&](size_t a, size_t b) { return restsAt_[a] > restsAt_[b]; });
        std::sort(direct_.begin(), direct_.end(), [&](const auto& a, const auto& b) { return restsAt_[a.source] > restsAt_[b.source]; });
        movingInjections_ = direct_.size();
    }

    // Nothing can happen before the start.
    bool quiet() const {
        return std::all_of(block_.sources.begin(), block_.sources.end(), [](const Function& f) { return f.zero_before_start(); })
            && std::all_of(block_.junctions.begin(), block_.junctions.end(), [](const auto& j) {
                   return !j.d.noise.source && j.d.offset == 0.0 && (!j.d.variableResistance || j.d.lower > 0);
               })
            && std::none_of(block_.resistors.begin(), block_.resistors.end(), [](const auto& d) { return d.noise; });
    }

    void collect_histories() {
        for (const auto& capture : block_.captures) { histories_.emplace_back(&results_.xVector[capture.original].value(), capture.local); }
        for (const auto& [original, local] : block_.recorded) { sourceHistories_.emplace_back(&*results_.sourceCurrents[original], local); }
    }

    blocks::Prepared stamp_junctions(const blocks::Step& s, NoiseTime& noise) {
        auto  outcome   = packets_.junctions(s);
        auto& junctions = block_.junctions;
        for (size_t k = 0; k < junctions.size() && outcome != blocks::Prepared::StepTooLarge; ++k) {
            const auto own = blocks::prepare(junctions[k], s, noise);
            if (own != blocks::Prepared::Same) { outcome = own; }
            angles_[k] = junctions[k].phase - junctions[k].d.offset;
        }
        if (outcome == blocks::Prepared::StepTooLarge) { return outcome; }
        detail::sine_batch(angles_.data(), sines_.data(), junctions.size(), vectors_);
        for (size_t k = 0; k < junctions.size(); ++k) {
            blocks::finish(junctions[k], detail::offset_sine(sines_[k], junctions[k].phase, junctions[k].d.offset), rhs_.data());
        }
        return outcome;
    }

    void stamp_sources(double time) {
        for (const auto& injection : added_) { rhs_[injection.row] += injection.coefficient * sourceValues_[injection.source]; }
        // Once a source has settled, its rows keep their value unless the solver takes the right-hand side away.
        const size_t updates = equations_.condensed ? movingInjections_ : direct_.size();
        for (size_t k = 0; k < updates; ++k) { rhs_[direct_[k].row] = 0.0 + direct_[k].coefficient * sourceValues_[direct_[k].source]; }
        while (movingInjections_ && time >= restsAt_[direct_[movingInjections_ - 1].source]) { --movingInjections_; }
    }

    // False if the timestep is too large.
    bool step(int64_t i) {
        // Rows with a single device are overwritten, and what nothing writes stays zero.
        if (equations_.condensed) { for (const auto row : cleared_) { rhs_[row] = 0.0; } }
        else { std::fill(rhs_.begin(), rhs_.end(), 0.0); }
        const double time = static_cast<double>(i) * h_;
        for (const auto k : moving_) { sourceValues_[k] = block_.sources[k].value(time); }
        while (!moving_.empty() && time >= restsAt_[moving_.back()]) { moving_.pop_back(); }

        NoiseTime noise{time};
        const blocks::Step s{x_.data(), rhs_.data(), equations_.matrix.nz.data(), sourceValues_.data(),
                             (1.0 / Constants::SIGMA) * ((2.0 * h_) / 3.0), (2.0 * h_) / (3.0 * Constants::SIGMA),
                             static_cast<double>(i) / static_cast<double>(samples_) > 0.01, equations_.condensed};
        const auto outcome = stamp_junctions(s, noise);
        if (outcome == blocks::Prepared::StepTooLarge) { return false; }
        if (outcome == blocks::Prepared::NewStamp) { equations_.factor(); }
        stamp_sources(time);
        packets_.resistors(s);
        for (auto& d : block_.resistors) { stamp(d, s, noise); }
        packets_.capacitors(s);
        for (auto& d : block_.capacitors) { stamp(d, s); }
        packets_.voltages(s);
        for (auto& d : block_.voltages) { stamp(d, s); }
        for (const auto& d : block_.phases) { rhs_[static_cast<size_t>(d.current)] = sourceValues_[d.source]; }
        for (auto& group : block_.lines) { group.second.stamp(i, s); }
        rhs_.back() = 0.0; // ground
        equations_.solve(rhs_, x_, i == samples_ - 1);
        return true;
    }

  public:
    BlockRun(Block& block, Results& results, double h, int64_t samples)
        : block_(block), equations_(block.equations), results_(results), h_(h), samples_(samples), n_(block.original.size()) {}

    // False if the timestep is too large.
    bool run(int64_t startup, const SimulationOptions& options, Progress& progress) {
        vectors_ = options.vectorJunctions && block_.junctions.size() >= 4 && detail::vector_sine_available();
        mark_used();
        split_injections();
        share_junction_phases();
        order_sources();
        collect_histories();
        for (auto& j : block_.junctions) {
            j.cap1 = (2.0 * j.d.capacitance) / h_;
            j.cap2 = j.d.capacitance / (2.0 * h_);
        }
        for (auto& group : block_.lines) { group.second.allocate(); }
        equations_.prepare();
        equations_.factor();
        const bool skipped = startup > 0 && quiet();
        if (skipped) { equations_.skip(startup); }
        if (vectors_) { packets_.take_all(block_.junctions, block_.resistors, block_.capacitors, block_.voltages); }
        block_.vectorized = packets_.junction_count();
        x_.assign(n_ + 1, 0.0);
        rhs_.assign(n_ + 1, 0.0);
        sourceValues_.assign(block_.sources.size(), 0.0);
        angles_.resize(block_.junctions.size());
        sines_.resize(block_.junctions.size());
        for (int64_t i = skipped ? 0 : -startup; i < 0; ++i) {
            if (!step(i)) { return false; }
            for (auto& capture : block_.before) { capture.phases = {x_[capture.local], capture.phases[0]}; }
        }
        const auto& stored = results_.storedSteps;
        size_t      next   = 0;
        for (int64_t i = 0; i < samples_; ++i) {
            if (i > 0 && i % 256 == 0) { progress.add(256); }
            if (!step(i)) { return false; }
            if (!stored.empty() && (next == stored.size() || stored[next] != i)) { continue; }
            ++next;
            for (const auto& [history, local] : histories_) { history->push_back(x_[local]); }
            for (const auto& [history, local] : sourceHistories_) { history->push_back(sourceValues_[local]); }
        }
        return true;
    }
};

unsigned available_cpus() {
#ifdef __linux__
    cpu_set_t allowed;
    if (sched_getaffinity(0, sizeof(allowed), &allowed) == 0) { return static_cast<unsigned>(std::max(1, CPU_COUNT(&allowed))); }
#endif
    return std::max(1u, std::thread::hardware_concurrency());
}

// Divides a circuit into blocks.
class Division {
    Matrix&               matrix_;
    DrivenInductors&      driven_;
    const SimulationOptions& options_;
    const int64_t         samples_;
    const std::vector<int64_t>&rp_, &ci_;
    const std::vector<double>& nz_;
    std::vector<int32_t>  reduced_; // equation of each unknown, -1 if it is eliminated
    std::vector<int32_t>  parent_, group_, local_;
    bool                  noisy_ = false;

    size_t find(size_t k) {
        while (static_cast<size_t>(parent_[k]) != k) {
            parent_[k] = parent_[static_cast<size_t>(parent_[k])];
            k          = static_cast<size_t>(parent_[k]);
        }
        return k;
    }
    void join(size_t a, size_t b) {
        const auto first = find(a), second = find(b);
        if (first != second) { parent_[second] = static_cast<int32_t>(first); }
    }
    bool link(int64_t current, const int_o& other) {
        if (!other) { return true; }
        const auto a = reduced_[static_cast<size_t>(current)], b = reduced_[static_cast<size_t>(*other)];
        if (a < 0 || b < 0) { return false; }
        join(static_cast<size_t>(a), static_cast<size_t>(b));
        return true;
    }
    // History reads are dependencies too. In particular a junction with equal
    // terminals can have its nodal entries cancel out of the sparse matrix,
    // even though the ordinary kernel still reads that node's previous phase.
    bool link_device(const Device& device) {
        return std::visit([&](const auto& d) {
            using T = std::decay_t<decltype(d)>;
            if constexpr (std::is_same_v<T, Inductor>) { return true; }
            bool linked = link(d.current, d.current) && link(d.current, d.port.positive) && link(d.current, d.port.negative);
            // The ports share delayed samples even if their
            // instantaneous matrix equations are disconnected.
            if constexpr (std::is_same_v<T, TransmissionLine>) {
                linked = linked && link(d.current, d.current2) && link(d.current, d.port2.positive) && link(d.current, d.port2.negative);
            }
            if constexpr (std::is_same_v<T, JJ>) { linked = linked && link(d.current, d.variable); }
            return linked;
        }, device);
    }

    size_t owner(int64_t unknown) const { return static_cast<size_t>(group_[static_cast<size_t>(reduced_[static_cast<size_t>(unknown)])]); }
    size_t local(int64_t unknown) const { return static_cast<size_t>(local_[static_cast<size_t>(reduced_[static_cast<size_t>(unknown)])]); }
    int64_t row(int64_t unknown) const { return static_cast<int64_t>(local(unknown)); }
    int64_t node(const int_o& unknown, const Block& block) const { return unknown ? row(*unknown) : static_cast<int64_t>(block.original.size()); }
    static void place(Block& block, int64_t row, Unknown kind) { block.equations.kinds[static_cast<size_t>(row)] = kind; }

    void add(Block& block, Resistor& d) const {
        block.resistors.push_back({node(d.port.positive, block), node(d.port.negative, block), row(d.current), 0.0, d.noise.get()});
        place(block, row(d.current), Unknown::ResistorCurrent);
    }
    void add(Block& block, const Inductor& d) const {
        if (reduced_[static_cast<size_t>(d.current)] >= 0) { place(block, row(d.current), Unknown::InductorCurrent); }
    }
    void add(Block& block, const Capacitor& d) const {
        block.capacitors.push_back({node(d.port.positive, block), node(d.port.negative, block), row(d.current)});
        place(block, row(d.current), Unknown::CapacitorCurrent);
    }
    void add(Block& block, JJ& d) const {
        blocks::Junction j;
        j.d          = compact_junction(d);
        j.d.positive = node(d.port.positive, block);
        j.d.negative = node(d.port.negative, block);
        j.d.variable = row(d.variable);
        j.d.current  = row(d.current);
        block.junctions.push_back(j);
        place(block, j.d.current, Unknown::JunctionCurrent);
        place(block, j.d.variable, Unknown::JunctionVoltage);
    }
    void add(Block& block, const VoltageSource& d) const {
        block.voltages.push_back({row(d.current), block.add_source(matrix_, d.source)});
        place(block, row(d.current), Unknown::SourceCurrent);
    }
    void add(Block& block, const PhaseSource& d) const {
        block.phases.push_back({row(d.current), block.add_source(matrix_, d.source)});
        place(block, row(d.current), Unknown::SourceCurrent);
    }
    void add(Block& block, const TransmissionLine& d) const {
        const auto delay = d.fractional ? static_cast<int64_t>(std::ceil(d.exactSteps)) : d.steps;
        auto&      group = block.lines.try_emplace(delay, delay, samples_).first->second;
        const auto end   = [&](int64_t current, const Port& port) {
            place(block, row(current), Unknown::LineCurrent);
            return blocks::Lines::End{row(current), node(port.positive, block), node(port.negative, block)};
        };
        group.lines.push_back({{end(d.current, d.port), end(d.current2, d.port2)}, d.exactSteps, d.fractional});
    }
    template <class T> void add(Block&, const T&) const {} // excluded by covered()

    void add_injections(std::deque<Block>& blocks) {
        const auto add = [&](size_t equation, int64_t source, double coefficient) {
            auto& block = blocks[static_cast<size_t>(group_[equation])];
            block.injections.push_back({static_cast<size_t>(local_[equation]), block.add_source(matrix_, source), coefficient});
        };
        std::vector<double> unit, known(reduced_.size());
        for (const auto& d : matrix_.components.currentsources) {
            const auto& [positive, negative] = d.port;
            if (positive == negative) { continue; }
            if (!driven_.active()) {
                if (positive) { add(static_cast<size_t>(*positive), d.source, -1.0); }
                if (negative) { add(static_cast<size_t>(*negative), d.source, 1.0); }
                continue;
            }
            // Eliminated inductors pass the current on, possibly to several equations.
            unit.assign(reduced_.size(), 0.0);
            if (positive) { unit[static_cast<size_t>(*positive)] -= 1.0; }
            if (negative) { unit[static_cast<size_t>(*negative)] += 1.0; }
            driven_.project(unit, known);
            for (size_t k = 0; k < driven_.rhs.size(); ++k) {
                if (driven_.rhs[k] != 0.0) { add(k, d.source, driven_.rhs[k]); }
            }
        }
    }

  public:
    Division(Matrix& matrix, DrivenInductors& driven, const SimulationOptions& options, int64_t samples)
        : matrix_(matrix), driven_(driven), options_(options), samples_(samples), rp_(driven.active() ? driven.rp : matrix.rp),
          ci_(driven.active() ? driven.ci : matrix.ci), nz_(driven.active() ? driven.nz : matrix.nz) {}

    static bool covers(const Matrix& matrix) {
        const auto& c = matrix.components;
        if (matrix.branchIndex >= std::numeric_limits<int32_t>::max()) { return false; }
        if (std::any_of(matrix.sourcegen.begin(), matrix.sourcegen.end(), [](const Function& f) { return f.stochastic(); })) { return false; }
        return std::all_of(c.devices.begin(), c.devices.end(), [](const Device& device) {
            return std::visit(match{[](const VCCS&) { return false; }, [](const VCVS&) { return false; }, [](const CCCS&) { return false; },
                                    [](const CCVS&) { return false; }, [](const Inductor& d) { return d.alpha == 0; },
                                    [](const Capacitor& d) { return !d.initialVoltage; }, [](const TransmissionLine& d) { return !d.loss; },
                                    [](const JJ& d) { return !general_junction(d); }, [](const auto&) { return true; }}, device);
        });
    }

    // Empty if this circuit is better left to the scalar solver.
    std::deque<Block> divide(const std::vector<size_t>& wanted) {
        const size_t         n = rp_.size() - 1;
        std::vector<int64_t> retained = driven_.retained();
        if (!driven_.active()) {
            retained.resize(n);
            std::iota(retained.begin(), retained.end(), int64_t{0});
        }
        reduced_.assign(static_cast<size_t>(matrix_.branchIndex) + 1, -1);
        for (size_t k = 0; k < n; ++k) { reduced_[static_cast<size_t>(retained[k])] = static_cast<int32_t>(k); }
        // Requested eliminated potentials/currents need original-row reconstruction, which only the scalar solver does.
        if (std::any_of(wanted.begin(), wanted.end(), [&](size_t k) { return reduced_[k] < 0; })) { return {}; }

        parent_.resize(n);
        std::iota(parent_.begin(), parent_.end(), int32_t{0});
        for (size_t k = 0; k < n; ++k) {
            for (auto entry = rp_[k]; entry < rp_[k + 1]; ++entry) { join(k, static_cast<size_t>(ci_[static_cast<size_t>(entry)])); }
        }
        const auto& devices = matrix_.components.devices;
        if (!std::all_of(devices.begin(), devices.end(), [&](const Device& d) { return link_device(d); })) { return {}; }

        std::deque<Block>    blocks;
        std::vector<int32_t> blockOf(n, -1);
        group_.resize(n);
        local_.resize(n);
        for (size_t k = 0; k < n; ++k) {
            auto& own = blockOf[find(k)];
            if (own < 0) {
                own = static_cast<int32_t>(blocks.size());
                blocks.emplace_back(options_);
            }
            auto& block = blocks[static_cast<size_t>(own)];
            group_[k]   = own;
            local_[k]   = static_cast<int32_t>(block.original.size());
            block.original.push_back(static_cast<size_t>(retained[k]));
        }
        // All noise comes from one stream of random numbers, in the order of the devices.
        noisy_ = std::any_of(devices.begin(), devices.end(), [](const Device& device) {
            return std::visit(match{[](const JJ& d) { return bool(d.noise); }, [](const Resistor& d) { return bool(d.noise); }, [](const auto&) { return false; }}, device);
        });
        if (noisy_ && blocks.size() > 1) { return {}; }
        fill(blocks);
        return blocks;
    }
    bool noisy() const { return noisy_; }

    Capture capture(size_t unknown) const { return {unknown, local(static_cast<int64_t>(unknown))}; }
    size_t  owner_of(size_t unknown) const { return owner(static_cast<int64_t>(unknown)); }

  private:
    void fill(std::deque<Block>& blocks) {
        for (auto& block : blocks) { block.equations.kinds.assign(block.original.size(), Unknown::Node); }
        for (auto& device : matrix_.components.devices) {
            std::visit([&](auto& d) {
                const auto equation = reduced_[static_cast<size_t>(d.current)];
                if (equation >= 0) { add(blocks[static_cast<size_t>(group_[static_cast<size_t>(equation)])], d); }
            }, device);
        }
        add_injections(blocks);
        // The devices take more memory than all the rest, and only the sources of noise are still needed.
        if (options_.releaseComponentsAfterPrepare && !noisy_) { matrix_.release_devices(); }
        for (size_t k = 0; k < group_.size(); ++k) {
            auto& m = blocks[static_cast<size_t>(group_[k])].equations.matrix;
            for (auto entry = static_cast<size_t>(rp_[k]); entry < static_cast<size_t>(rp_[k + 1]); ++entry) {
                m.ci.push_back(local_[static_cast<size_t>(ci_[entry])]);
                m.nz.push_back(nz_[entry]);
            }
            m.rp.push_back(static_cast<int64_t>(m.nz.size()));
        }
        for (auto& block : blocks) {
            const auto& m = block.equations.matrix;
            for (auto& j : block.junctions) {
                j.coefficient = static_cast<size_t>(m.rp[static_cast<size_t>(j.d.current)]);
                while (m.ci[j.coefficient] != j.d.current) { ++j.coefficient; }
            }
        }
    }
};

// Runs jobs on up to this many threads, this one included. Returns the number that took part.
size_t share_work(size_t workers, const std::function<void()>& work) {
    std::vector<std::thread> threads;
    try {
        while (threads.size() + 1 < workers) { threads.emplace_back(work); }
    } catch (const std::system_error&) { /* Existing workers and caller finish the queue. */ }
    work();
    for (auto& thread : threads) { thread.join(); }
    return threads.size() + 1;
}

void count(SimulationStatistics& statistics, const std::deque<Block>& blocks) {
    statistics.directLayout      = true;
    statistics.independentBlocks = blocks.size();
    statistics.solverUnknowns    = 0;
    for (const auto& block : blocks) {
        statistics.solverUnknowns += block.equations.dimension;
        statistics.condensedBlocks += block.equations.condensed;
        statistics.symmetricBlocks += block.equations.symmetric;
        statistics.symmetricFallbacks += block.equations.symmetricFallbacks;
        statistics.nodalFallbacks += block.equations.nodalFallbacks;
        statistics.vectorizedJunctions += block.vectorized;
    }
}

} // namespace

Simulation::Outcome Simulation::run_blocks(Matrix& mObj) {
    if (!Division::covers(mObj)) { return Outcome::NotUsed; }
    prepare_elimination(mObj);
    Division            division(mObj, driven_, options_, simSize_);
    const auto          captures = requested_columns();
    std::vector<size_t> before;
    for (const auto& history : results.phaseBefore) { before.push_back(static_cast<size_t>(history.first)); }
    std::vector<size_t> wanted(captures.begin(), captures.end());
    wanted.insert(wanted.end(), before.begin(), before.end());
    statistics_.compactJunctions = mObj.components.of<JJ>().size();
    statistics_.compactResistors = mObj.components.of<Resistor>().size();
    auto blocks = division.divide(wanted);
    if (blocks.empty()) { return Outcome::NotUsed; }
    drop_unrequested();
    for (const auto k : captures) { blocks[division.owner_of(k)].captures.push_back(division.capture(k)); }
    for (const auto k : before) { blocks[division.owner_of(k)].before.push_back(division.capture(k)); }
    // What a source supplies is recorded by one block, even if none uses it.
    for (size_t k = 0; k < results.sourceCurrents.size(); ++k) {
        if (!results.sourceCurrents[k]) { continue; }
        const auto user = std::find_if(blocks.begin(), blocks.end(), [&](const Block& block) { return block.sourceIndex.count(k) != 0; });
        auto&      block = user == blocks.end() ? blocks.front() : *user;
        block.recorded.push_back({k, block.add_source(mObj, static_cast<int64_t>(k))});
    }

    // Largest first keeps an uneven set of fixtures from leaving one worker
    // with all the long jobs. No timestep barriers or shared solver state.
    std::vector<Block*> order;
    for (auto& block : blocks) { order.push_back(&block); }
    std::stable_sort(order.begin(), order.end(), [](const Block* a, const Block* b) { return a->equations.matrix.nz.size() > b->equations.matrix.nz.size(); });
    Progress            progress{{!minOut_, "Simulating", static_cast<size_t>(simSize_) * blocks.size()}};
    const int64_t       startup = startup_steps();
    std::atomic<size_t> next{0};
    const auto          work = [&] {
        for (size_t job = next++; job < order.size(); job = next++) {
            auto& block = *order[job];
            try { block.retry = !BlockRun(block, results, stepSize_, simSize_).run(startup, options_, progress); }
            catch (...) { block.error = std::current_exception(); }
        }
    };
    size_t workers = 1;
    if (options_.parallelBlocks) { workers = std::min<size_t>(blocks.size(), options_.maxWorkers ? options_.maxWorkers : available_cpus()); }
    statistics_.workers = share_work(workers, work);

    // Errors and restart requests are inspected only after all workers join.
    for (const auto& block : blocks) { if (block.error) { std::rethrow_exception(block.error); } }
    if (std::any_of(blocks.begin(), blocks.end(), [](const Block& block) { return block.retry; })) { return Outcome::StepTooLarge; }
    progress.bar.complete();
    count(statistics_, blocks);
    for (const auto& block : blocks) {
        for (const auto& capture : block.before) { results.phaseBefore[static_cast<int64_t>(capture.original)] = capture.phases; }
    }
    return Outcome::Complete;
}
