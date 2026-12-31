// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSAIC_SIMULATION_HPP
#define JOSAIC_SIMULATION_HPP

#include "CompactDevices.hpp"
#include "DrivenInductors.hpp"
#include "Matrix.hpp"

#include <array>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace josaic::engine {

// A requested history. The vector is heap-owned so an unused slot costs a
// pointer rather than an inline std::vector object; most matrix unknowns are
// not retained when explicit traces are selected.
class History {
    std::unique_ptr<std::vector<double>> data_;

  public:
    History() = default;
    History(const History& other) : data_(other ? std::make_unique<std::vector<double>>(*other) : nullptr) {}
    History(History&&) noexcept = default;
    History& operator=(History other) noexcept {
        data_ = std::move(other.data_);
        return *this;
    }
    ~History() = default;

    explicit operator bool() const noexcept { return data_ != nullptr; }
    bool     has_value() const noexcept { return data_ != nullptr; }
    std::vector<double>& value() const {
        if (!data_) { throw std::runtime_error("History is not engaged"); }
        return *data_;
    }
    std::vector<double>& operator*() const { return value(); }
    std::vector<double>* operator->() const { return data_.get(); }
    void emplace() { data_ = std::make_unique<std::vector<double>>(); }
    void reset() noexcept { data_.reset(); }
    friend bool operator==(const History& a, const History& b) { return a && b ? *a == *b : !a && !b; }
    friend bool operator!=(const History& a, const History& b) { return !(a == b); }
};

struct Results {
    std::vector<History> xVector;
    std::vector<double>  timeAxis;
    // Requested applied current-source samples, indexed by sourcegen index.
    std::vector<History> sourceCurrents;
    // Phase of nodes one and two steps before the first, for the voltages of the output.
    std::unordered_map<int64_t, std::array<double, 2>> phaseBefore;
    // Steps the histories hold, in ascending order; empty if they hold every
    // step. timeAxis then has the times of these steps only.
    std::vector<int64_t> storedSteps;
    int64_t              simulatedSteps = 0;
};

namespace domains { struct PlanCache; struct Buffers; }

// One simulation at a time. No waveform or integrator history lives here.
struct SimulationWorkspace {
    std::shared_ptr<domains::PlanCache> division;
    std::shared_ptr<domains::Buffers> buffers;
    std::vector<int64_t> ci, rp;
    std::vector<double> nz;
};

struct SimulationOptions {
    bool parallelBlocks = true;
    // Zero selects the available CPU count; workers are bounded by block count.
    unsigned maxWorkers = 0;
    bool condenseNodes = true;
    bool symmetricSolve = true;
    bool vectorJunctions = true;
    // Transformation overhead dominates tiny blocks.
    size_t minNodalUnknowns = 16;
    // Reduced lines keep their own delay buffers. CLI output can omit unrequested histories.
    bool retainLineHistories = true;
    // Use the full scalar reference path (no reduced block layout).
    bool referenceMode = false;
    // CLI ownership: drop generic device objects after compact block setup.
    bool releaseComponentsAfterPrepare = false;
    // CLI ownership: reparse the original input if a timestep retry needs the
    // expanded netlist after it has been released.
    std::function<void(Input&)> reloadRetryData;
    // Divide the circuit into small domains that are solved in advance. Falls
    // back to the solvers above for circuits it does not cover. Devices keep
    // their initial state; only the requested histories are results.
    bool domains = false;
    // For repeated library runs on a thread. Never reuse numeric factors.
    bool reuseDomainWeight = false;
    SimulationWorkspace* workspace = nullptr;
    // Threads that share every step of the domain solver, at most one per processor. They sleep while a single
    // one is as fast. The results are the same with any number of them.
    unsigned stepThreads = 1;
    // For tests: share all work that can be shared among another number of threads every few steps, faster or not.
    bool stepThreadsVary = false;
    // Domains whose phases have settled to within this many radians are skipped
    // until something reaches them. Zero: every domain takes part in every step.
    double restTolerance = 1e-12;
    // The same for circuits with microscopic tunnel junctions (LEVEL=3), unless restTolerance is larger. These
    // remember the past for hundreds of picoseconds, and their model is accurate to about 0.1% only.
    double tunnelRestTolerance = 1e-8;
    // Keep only the steps that the output files of a run need.
    bool outputSamplesOnly = false;

    // What the program and the library use. The defaults above are for tests of single solvers.
    static SimulationOptions standard(unsigned threads, Engine engine);
};

struct SimulationStatistics {
    size_t originalUnknowns = 0, solverUnknowns = 0, eliminatedBranches = 0;
    size_t compactJunctions = 0, compactResistors = 0;
    bool directLayout = false;
    size_t independentBlocks = 0, workers = 1;
    size_t condensedBlocks = 0, symmetricBlocks = 0, symmetricFallbacks = 0;
    size_t vectorizedJunctions = 0, nodalFallbacks = 0;
    // Domain solver: number of domains, of groups processed together, of unknowns
    // between domains, and the average share of groups that took part in a step.
    size_t domains = 0, domainGroups = 0, separators = 0;
    double awakeShare = 1;
    int64_t gapSteps = 0;        // steps in which some junction was beyond its subgap region
    double sharedSteps = 0;      // share of the steps that more than one thread calculated
    std::string domainsDeclined; // why another solver was used
};

class LinearSolver;

// What the flux of the nonlinear inductors lacks from what their voltage asks for, and what counts as none.
struct FluxError { std::vector<double> residuals, tolerances; };

class Simulation {
  public:
    Results results;

    Simulation(Input& iObj, Matrix& mObj, SimulationOptions options = {});
    const SimulationStatistics& statistics() const { return statistics_; }
    void release_runtime_storage();

  private:
    enum class Outcome { NotUsed, Complete, StepTooLarge, Abandoned };

    SimulationOptions    options_;
    SimulationStatistics statistics_;
    double               stepSize_ = 0;
    int64_t              simSize_  = 0;
    bool                 minOut_ = false, startup_ = false;
    std::vector<size_t>  retainedIndices_;
    std::vector<char>    requested_; // by unknown; empty: every history that is kept is an output
    std::vector<int64_t> requested_columns() const;
    void                 drop_unrequested(); // the histories that only some solvers need
    size_t               nextStored_ = 0; // position in results.storedSteps

    void    setup(Input& iObj, Matrix& mObj);
    void    select_outputs(const Matrix& mObj);
    void    reserve_outputs();
    void    set_times();
    int64_t startup_steps() const;
    void    rebuild(Input& iObj, Matrix& mObj);

    // The three solvers. The last one covers every circuit.
    Outcome run_domains(Matrix& mObj);
    Outcome run_blocks(Matrix& mObj);
    Outcome run_scalar(Matrix& mObj);

    // Data of the scalar solver
    struct Sparse { std::vector<int64_t>&rp, &ci; std::vector<double>& nz; };
    std::vector<double>          x_, b_, next_; // one more than the unknowns: ground
    std::vector<double>          sourceValues_;
    DrivenInductors              driven_;
    std::vector<CompactJunction> compactJunctions_;
    std::vector<CompactResistor> compactResistors_;
    std::vector<int64_t>         genericJunctions_, nonlinearInductors_;
    int                          nonlinearRetries_ = 0;
    std::string                  nonlinearFailure_;
    bool                         needsLU_ = false, capacitorIC_ = false;
    LinearSolver*                linear_  = nullptr;
    struct { FluxError error, trial; std::vector<double> solution, damped; } newton_; // storage of solve_nonlinear()

    Sparse equations(Matrix& mObj);
    void   prepare_elimination(const Matrix& mObj);
    void   prepare_compact(Matrix& matrix);
    bool   initialize_capacitors(Matrix& mObj);
    void   factorize(Matrix& mObj);
    void   store_step(int64_t step);

    // False if the timestep is too large.
    bool   run_steps(Matrix& mObj);
    bool   setup_b(Matrix& mObj, int64_t i, double time); // the right-hand side
    bool   linearize_inductors(Matrix& mObj);
    bool   compact_junctions(Matrix& mObj, double time, bool checkAdvance);
    bool   generic_junctions(Matrix& mObj, double time, bool checkAdvance);
    bool   solve_step(Matrix& mObj);
    bool   solve_nonlinear(Matrix& mObj);

    void   currentsources(Matrix& mObj, double time);
    void   phase_devices(Matrix& mObj, double time);
    void   transmission_line(TransmissionLine& line, int64_t i, double time);
    void   solve_linear(std::vector<double>& solution);
    double across(const Port& port) const;
    void   inject(const Port& port, double current);
};

} // namespace josaic::engine

#endif // JOSAIC_SIMULATION_HPP
