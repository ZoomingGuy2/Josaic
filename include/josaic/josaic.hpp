// SPDX-License-Identifier: MIT
// The library interface of Josaic. This header is all of it: whatever it does not declare can change with any version.
//
//     auto circuit = josaic::Circuit::from_file("jtl.cir");
//     circuit.set_parameter("ib", 150e-6);
//     const josaic::Result result = circuit.run();
//     for (const double phase : result["P(B1|X1)"]) { ... }
#ifndef JOSAIC_JOSAIC_HPP
#define JOSAIC_JOSAIC_HPP

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// The CMake target josaic::josaic defines JOSAIC_SHARED if the library is a shared one.
#if defined(_WIN32) && defined(JOSAIC_SHARED)
#    if defined(JOSAIC_BUILDING)
#        define JOSAIC_API __declspec(dllexport)
#    else
#        define JOSAIC_API __declspec(dllimport)
#    endif
#    define JOSAIC_VISIBLE
#elif defined(__GNUC__) && !defined(_WIN32)
#    define JOSAIC_API __attribute__((visibility("default")))
#    define JOSAIC_VISIBLE __attribute__((visibility("default")))
#else
#    define JOSAIC_API
#    define JOSAIC_VISIBLE
#endif

namespace josaic {

// Library errors. Allocation failures can throw std::bad_alloc. Exceptions from an application
// objective propagate to the caller without conversion.
class JOSAIC_VISIBLE Error : public std::runtime_error {
  public:
    using std::runtime_error::runtime_error;
};

// Something in the netlist, its parameters or the arguments of a call is wrong. Nothing was simulated.
class JOSAIC_VISIBLE NetlistError : public Error {
  public:
    using Error::Error;
};

// The simulation started, but it has no result.
class JOSAIC_VISIBLE SimulationError : public Error {
  public:
    using Error::Error;
};

enum class Analysis { Phase, Voltage };

enum class Solver {
    Fast,     // the default; circuits that it does not cover use Blocks
    Blocks,   // the previous engine, option -b of the program
    Reference // without any shortcut, option -r of the program
};

// The defaults are those of the program, and so are the results.
struct Options {
    Analysis analysis = Analysis::Phase;
    Solver   solver   = Solver::Fast;
    // Threads that share the work of this one run. The results are the same with any number of them.
    unsigned threads = 1;
    // Transmission lines keep their exact delay instead of a whole number of timesteps, option -A of the program.
    bool exactDelays = false;
    // For noise and spread. Without it, the seed of the netlist (.option seed=) counts, and without that one a random one.
    std::optional<std::uint64_t> seed;
};

enum class Quantity { Voltage, Phase, Current };

// One output of a run: a voltage in V, a phase in rad or a current in A for each of the times of its result. Copies share
// the numbers. They exist as long as the result or any copy of the trace does.
class Trace {
  public:
    const std::string&         name() const noexcept { return name_; }
    Quantity                   quantity() const noexcept { return quantity_; }
    const std::vector<double>& values() const noexcept { return *values_; }

    std::size_t                         size() const noexcept { return values_->size(); }
    double                              operator[](std::size_t k) const { return (*values_)[k]; }
    std::vector<double>::const_iterator begin() const noexcept { return values_->begin(); }
    std::vector<double>::const_iterator end() const noexcept { return values_->end(); }

  private:
    friend class Circuit;
    Trace(std::string name, Quantity quantity, std::shared_ptr<const std::vector<double>> values)
        : name_(std::move(name)), quantity_(quantity), values_(std::move(values)) {}

    std::string                                name_;
    Quantity                                   quantity_;
    std::shared_ptr<const std::vector<double>> values_;
};

struct RunInfo {
    std::uint64_t seed = 0;     // gives the same noise and spread again
    double        timestep = 0; // in s; smaller than that of the netlist if that one was too large
    std::int64_t  steps    = 0; // simulated steps
    std::string   notFast;      // why Solver::Fast did not cover the circuit; empty if it did or was not asked for
};

// The outcome of a run. Copies are cheap: they share everything.
class Result {
  public:
    // The times of the output in s. Every trace has one value for each.
    JOSAIC_API const std::vector<double>& time() const noexcept;
    // In the order of the netlist. Without .print, .plot or .save in the netlist: all nodes.
    JOSAIC_API const std::vector<Trace>& traces() const noexcept;
    // By the name in the output file, such as "V(OUT)" or "P(B1|X1)". Small letters and a dot for the bar work as well.
    // The first throws an Error if there is no such trace, the second returns a null pointer.
    JOSAIC_API const Trace& operator[](const std::string& name) const;
    JOSAIC_API const Trace* find(const std::string& name) const;

    JOSAIC_API const RunInfo& info() const noexcept;
    // What the program would have printed as warnings, those about the netlist first.
    JOSAIC_API const std::vector<std::string>& warnings() const noexcept;

    // Writes all traces. The ending selects the format as it does for the program: .csv, .dat or .raw.
    JOSAIC_API void write(const std::filesystem::path& file) const;
    // Writes the files that .file lines in the netlist ask for. Running a circuit alone does not write anything.
    JOSAIC_API void write_requested_files() const;

  private:
    friend class Circuit;
    struct Data;
    explicit Result(std::shared_ptr<const Data> data);
    std::shared_ptr<const Data> data_;
};

// The curve of a .iv line in the netlist, in the order in which the current was swept.
struct IvCurve {
    std::string         model;
    std::vector<double> voltage; // in V
    std::vector<double> current; // in A
};

// A top-level .param override for a single run. Values use the base units of the netlist.
struct ParameterValue {
    std::string name;
    double      value;
};

// A borrowed row on the output grid. A solver retry starts a fresh sequence.
// Reset any per-run detector state on first. Check for missing pulses on last.
struct Sample {
    double time;
    const std::vector<std::string>& names;
    const std::vector<double>& values;
    bool first, last;
};

using SampleTest = std::function<bool(const Sample&)>;

struct Screening {
    bool passed = true;        // the test accepted every row
    bool stoppedEarly = false; // rejected before the last row during simulation
    double time = 0;           // last examined output time in seconds
    std::size_t samples = 0;
    std::uint64_t seed = 0;
};

class SimulationSession;

// A netlist, read and ready to run any number of times. Runs do not change it and do not depend on each other, so
// several threads may run one circuit, or several, at the same time.
class Circuit {
  public:
    JOSAIC_API static Circuit from_file(const std::filesystem::path& netlist);
    // Files that the netlist names, as in .include, are looked for in the directory; the current one if it is empty.
    JOSAIC_API static Circuit from_text(const std::string& netlist, const std::filesystem::path& directory = {});

    // Gives a .param of the main netlist another value, also in the expressions that use it. There has to be such a
    // parameter. Not while another thread uses this circuit; copy the circuit for that.
    JOSAIC_API void set_parameter(const std::string& name, double value);

    JOSAIC_API Result run(const Options& options = {}) const;
    // Apply the overrides only to this run, without changing the circuit. Names are case-insensitive.
    // The last value for a repeated name wins. Concurrent calls may use different values and seeds.
    JOSAIC_API Result run_with(const std::vector<ParameterValue>& overrides, const Options& options = {}) const;
    // Calculates the curves of all .iv lines. The program does this before each run, run() does not.
    JOSAIC_API std::vector<IvCurve> iv_curves() const;

    JOSAIC_API Circuit(const Circuit& other);
    JOSAIC_API Circuit(Circuit&& other) noexcept;
    JOSAIC_API Circuit& operator=(const Circuit& other);
    JOSAIC_API Circuit& operator=(Circuit&& other) noexcept;
    JOSAIC_API ~Circuit();

  private:
    struct Data;
    friend class SimulationSession;
    struct Screen;
    std::optional<Result> simulate(const std::vector<ParameterValue>& overrides, const Options& options,
                                   SimulationSession* session, Screen* screen = nullptr) const;
    explicit Circuit(std::unique_ptr<Data> data);
    std::unique_ptr<Data> data_;
};

// A sequential margin scan. Own one session per particle thread and reuse it
// across points. Each run starts from fresh initial conditions. Results stay
// valid across calls. Parameters and optional P/V/I probes are bound once.
class SimulationSession {
  public:
    JOSAIC_API SimulationSession(const Circuit& circuit, const std::vector<std::string>& parameters,
                                 const std::vector<std::string>& probes = {});
    JOSAIC_API ~SimulationSession();
    JOSAIC_API SimulationSession(SimulationSession&&) noexcept;
    JOSAIC_API SimulationSession& operator=(SimulationSession&&) noexcept;
    SimulationSession(const SimulationSession&) = delete;
    SimulationSession& operator=(const SimulationSession&) = delete;

    // One finite value per parameter in constructor order. No background threads.
    Result run(const std::vector<double>& values, const Options& options = {}) {
        return run(values.data(), values.size(), options);
    }
    JOSAIC_API Result run(const double* values, std::size_t count, const Options& options = {});

    // Return false to reject a candidate. Streaming can skip a later solver retry.
    // Centered filters and unsynchronized outputs are checked after simulation.
    Screening screen(const std::vector<double>& values, const SampleTest& test, const Options& options = {}) {
        return screen(values.data(), values.size(), test, options);
    }
    JOSAIC_API Screening screen(const double* values, std::size_t count, const SampleTest& test, const Options& options = {});

  private:
    friend class Circuit;
    struct Data;
    std::unique_ptr<Data> data_;
};

// One candidate. Check valid() before ranking. A failed simulation or a
// non-finite objective leaves score as NaN and supplies an error message.
struct Evaluation {
    double        score = std::numeric_limits<double>::quiet_NaN();
    std::uint64_t seed = 0; // actual simulation seed if a result was produced
    std::string   error;
    bool valid() const noexcept { return error.empty() && std::isfinite(score); }
};

// Reuse one evaluator across generations. The circuit and parameter names are
// snapshotted on construction. Each worker runs independent simulations.
class PopulationEvaluator {
  public:
    // Called concurrently, once per successful run. The index is the input row.
    using Objective = std::function<double(std::size_t, const Result&)>;

    // workers includes the calling thread. Optional probes such as {"P(B1)", "V(OUT)"}
    // replace the netlist's output requests for these trials only.
    JOSAIC_API PopulationEvaluator(const Circuit& circuit, const std::vector<std::string>& parameters,
                                   unsigned workers, const std::vector<std::string>& probes = {});
    JOSAIC_API ~PopulationEvaluator();
    PopulationEvaluator(const PopulationEvaluator&) = delete;
    PopulationEvaluator& operator=(const PopulationEvaluator&) = delete;

    // Row-major coordinates, in the parameter order above. An optional seed per
    // row overrides options.seed. The rows and objective are borrowed until return.
    // One active batch per evaluator. Objective exceptions propagate to the caller.
    std::vector<Evaluation> evaluate(const std::vector<double>& coordinates, const Objective& objective,
                                     const Options& options = {}, const std::vector<std::uint64_t>& seeds = {}) {
        return evaluate(coordinates.data(), coordinates.size(), objective, options, seeds);
    }
    // For optimizers that already own a contiguous array. valueCount is the total number of doubles.
    JOSAIC_API std::vector<Evaluation> evaluate(const double* coordinates, std::size_t valueCount, const Objective& objective,
                                               const Options& options = {}, const std::vector<std::uint64_t>& seeds = {});

  private:
    struct Data;
    std::unique_ptr<Data> data_;
};

// The version of the library, such as "1.2.0".
JOSAIC_API std::string version();

} // namespace josaic

#endif // JOSAIC_JOSAIC_HPP
