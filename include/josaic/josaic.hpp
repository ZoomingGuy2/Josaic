// SPDX-License-Identifier: MIT
// The library interface of Josaic. This header is all of it: whatever it does not declare can change with any version.
//
//     auto circuit = josaic::Circuit::from_file("jtl.cir");
//     circuit.set_parameter("ib", 150e-6);
//     const josaic::Result result = circuit.run();
//     for (const double phase : result["P(B1|X1)"]) { ... }
#ifndef JOSAIC_JOSAIC_HPP
#define JOSAIC_JOSAIC_HPP

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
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

// Every error of the library. what() has the same text that the program prints. The only other exception is
// std::bad_alloc, if memory runs out.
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
    // Calculates the curves of all .iv lines. The program does this before each run, run() does not.
    JOSAIC_API std::vector<IvCurve> iv_curves() const;

    JOSAIC_API Circuit(const Circuit& other);
    JOSAIC_API Circuit(Circuit&& other) noexcept;
    JOSAIC_API Circuit& operator=(const Circuit& other);
    JOSAIC_API Circuit& operator=(Circuit&& other) noexcept;
    JOSAIC_API ~Circuit();

  private:
    struct Data;
    explicit Circuit(std::unique_ptr<Data> data);
    std::unique_ptr<Data> data_;
};

// The version of the library, such as "1.2.0".
JOSAIC_API std::string version();

} // namespace josaic

#endif // JOSAIC_JOSAIC_HPP
