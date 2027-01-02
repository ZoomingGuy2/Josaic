# Embedding Josaic

The C++17 library runs a netlist in your process and returns the requested traces in memory.
For a parameter sweep, load the netlist once and run a trial for each value. The default solver
and output grid are the same as those of the command-line program.

[Install the library](DEVELOPMENT.md#install-the-library) and set `CMAKE_PREFIX_PATH` to its installation
directory when configuring your application. On Linux, do not take the library from the downloaded package: it only fits programs
built with the same old compiler. Save the following as `CMakeLists.txt`.

```cmake
cmake_minimum_required(VERSION 3.21)
project(BiasSweep LANGUAGES CXX)
find_package(josaic 1.3.0 CONFIG REQUIRED)
add_executable(sweep main.cpp)
target_link_libraries(sweep PRIVATE josaic::josaic)
```

## Repeated trials

This example uses `run_with()`, which needs version 1.2.2.
It changes the bias current of a shunted junction. It prints the final phase in radians for
each current in amperes. Save it as `main.cpp` alongside `CMakeLists.txt`.

```cpp
#include <josaic/josaic.hpp>
#include <exception>
#include <iostream>

int main() {
    try {
        const auto circuit = josaic::Circuit::from_text(R"(* Shunted junction
.model jj jj(rtype=1, vg=2.8m, cap=0.07p, r0=160, rn=16, icrit=0.1m)
.param ib=130u
B1 a 0 jj area=1
RB1 a 0 6
IBIAS 0 a pwl(0 0 5p ib)
.tran 0.05p 300p 0 0.5p
.print P(B1)
.end
)");
        for (double bias : {90e-6, 110e-6, 130e-6}) {
            const auto result = circuit.run_with({{"ib", bias}});
            for (const auto& warning : result.warnings()) {
                std::cerr << warning << '\n';
            }
            std::cout << bias << ' ' << result["P(B1)"].values().back() << '\n';
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
```

```sh
cmake -S . -B build -DCMAKE_PREFIX_PATH=/path/to/josaic
cmake --build build --config Release
```

Run `build/sweep` or, for a multi-configuration Windows build, `build/Release/sweep.exe`.

### Use it in your own program

Load a fixed design once with `Circuit::from_file(path)` or `Circuit::from_text(text, directory)`.
The directory resolves relative paths such as `.include`. Express the quantities to optimize as
top-level `.param` values. Keep the circuit unchanged and give each trial its own values and seed.

```cpp
josaic::Options options;
options.seed = 42;
std::vector<josaic::ParameterValue> candidate{{"ib", 105e-6}};
const auto result = circuit.run_with(candidate, options);
const auto& seconds = result.time();
const auto& radians = result["P(B1)"].values();
```

- For a search with many candidates, reuse the vector in each thread and update its `value` fields.
  Each call reads the overrides synchronously. Names ignore case. If a name occurs twice, the last value wins.
- An omitted parameter uses its existing value or expression. Overrides apply before dependent
  expressions and subcircuit parameters are evaluated. The next run starts from the same circuit,
  even after an error. Use `set_parameter` to change a default between runs.
- The library shares the parsed definitions across trials and checks the subcircuit graph once.
  Each run expands the instances with its own values and builds fresh solver state. Load a new
  circuit if a candidate changes the topology.
- Use `.print` to request only the traces needed for a decision. Read the vectors by reference,
  keep event detection and scoring in your program, and release the result after scoring. Values retain
  full precision. Time is in seconds, so multiply by `1e12` for timing windows in picoseconds.

## Margin scans on one thread

To search the margins of a gate, or to scan a bias current or an inductance, use a `SimulationSession`.
If your program works on several designs at once, give each of its threads a session of its own.
Construct it once outside the margin loop. Use a fixed list of top-level parameters and
pass their values in that order at each point. The next point can depend on the previous
result. This uses the [shunted junction above](#repeated-trials).

```cpp
josaic::SimulationSession scan(circuit, {"ib"}, {"P(B1)", "V(B1)", "I(RB1)"});
josaic::Options options;
options.seed = 42;
for (double bias : {90e-6, 110e-6, 130e-6}) {
    const auto result = scan.run(&bias, 1, options);
    const auto& current = result["I(RB1)"].values();
    std::cout << bias << ' ' << current.back() << '\n';
}
```

- The session snapshots the circuit. It starts no worker pool. Keep `options.threads = 1`
  when your program already has a thread per design. Use one active call per session.
- `scan.run({bias}, options)` also works. The pointer overload borrows a contiguous array for
  the duration of the call. Supply exactly one finite value per parameter. An empty parameter
  list is useful for repeating noise trials with different seeds.
- Optional probes replace the circuit's output controls for this session. Without them, the
  original requests apply. Phase, voltage and current are output quantities in either
  `Analysis::Phase` or `Analysis::Voltage`. Use `I(R_TERM_sum0)` for an AQFP termination current.
- The session keeps scratch buffers and a compatible [domain plan](performance.md#domain-solver).
  Each simulation starts with fresh initial conditions. Retained results keep their own data
  across later runs, including failed ones. Release them after scoring to limit memory use.
- Apply [pulse and skew checks](#timing-checks-in-the-optimizer) to the returned traces.
  Changing a threshold or timing tolerance only requires rescoring a retained result.

## Scoring a population

For particle swarm or genetic searches, construct one `PopulationEvaluator` per design and reuse
it for every generation. Josaic runs the candidates. Your application defines a successful circuit
and turns the measurements into a fitness score. This example uses the junction from
[Repeated trials](#repeated-trials) and minimizes the distance from a target phase.

```cpp
josaic::PopulationEvaluator pool(circuit, {"ib"}, 4, {"P(B1)"});
josaic::Options options;
options.seed = 42;
const std::vector<double> positions{90e-6, 110e-6, 130e-6, 150e-6};
const auto scores = pool.evaluate(positions, [](const josaic::Trial& trial) {
    const auto run = trial.run();
    return std::abs(run["P(B1)"].values().back() - 6.283185307179586);
}, options);
for (std::size_t i = 0; i < scores.size(); ++i) {
    if (!scores[i].valid()) {
        std::cerr << "Candidate " << i << " failed to score. " << scores[i].error << '\n';
        continue;
    }
    std::cout << positions[i] << ' ' << scores[i].score << '\n';
}
```

### Scoring margins

The scoring function gets the worker's own `SimulationSession`, so it can run a candidate as often as
it needs, and each run can depend on the last. This one asks for 70 to 120 pulses. It runs the candidate
as it is, then searches how far `ib` can move down and up before the count is wrong:

```cpp
const auto works = [](const josaic::Result& run) {
    const double pulses = run["P(B1)"].values().back() / 6.283185307179586;
    return pulses >= 70 && pulses <= 120;
};
// The smaller of the lower and the upper margin of ib, from 0 to 0.5. Larger is better.
const auto margin = [&](const josaic::Trial& trial) {
    if (!works(trial.run())) { return 0.0; }
    double smallest = 0.5;
    for (double sign : {-1.0, 1.0}) {
        double good = 0, bad = 0.5;
        for (int step = 0; step < 6; ++step) {
            const double middle = (good + bad) / 2;
            auto point = trial.values;
            point[0] *= 1 + sign * middle;
            (works(trial.session.run(point, trial.options)) ? good : bad) = middle;
        }
        smallest = std::min(smallest, good);
    }
    return smallest;
};
const auto margins = pool.evaluate(positions, margin, options);
```

- `trial.values` holds the candidate's parameters in constructor order and `trial.row` its index.
  `trial.run()` is short for `trial.session.run(trial.values, trial.options)`. Any other point works
  as well. Use the trial only until the function returns. A `Result` can be kept.
- `trial.options` always holds a seed, the same for all runs of a candidate, so that the points of a
  search differ only in their parameters. `Evaluation::seed` returns it.
- A run that fails throws. Catch `josaic::SimulationError` around a run to count that point as a failure
  of the circuit. Otherwise the error ends the scoring of this candidate only.

### Rules for populations

- The evaluator owns one session per worker, each with its own snapshot and parameter bindings.
  Names must be unique, ignoring case. Later changes to the original circuit leave the pool unchanged.
  A nonempty probe list replaces the output requests for these trials. Repeated probes share one trace.
- Supply one row per candidate. For parameters `{"bias", "shunt"}`, two rows look like
  `{120e-6, 5, 130e-6, 6}`. If you already have contiguous row-major storage, call
  `pool.evaluate(data, numberOfDoubles, objective, options)`. Keep the input unchanged until return.
- The worker count includes the caller. Start with one thread per simulation and enough workers
  to fit in memory. Each worker needs space for one full simulation. The pool keeps its threads
  between calls and schedules new rows as workers finish. Submit one batch at a time per pool.
- The objective runs concurrently, once per candidate. Use `trial.row` to write diagnostics into
  separate preallocated entries. Return a finite score. Scores arrive in input order.
- Use a fixed `options.seed` for common random inputs. For independent or repeated noise trials,
  pass a vector of one seed per row as the last argument after `options`. These seeds take precedence.
  Replay a winner with `run_with()` on the original circuit using its parameters and returned seed.
- `valid()` means the objective returned a finite score. A circuit that missed its timing target
  can still have a valid score. Nonfinite coordinates, nonfinite scores and a `NetlistError` or
  `SimulationError` from a run leave that row with a NaN score and an error message. Invalid batch
  arguments throw. If the objective throws anything else, the evaluator waits for active callbacks and rethrows on the calling
  thread. The pool can be used again.

### Timing checks in the optimizer

The source tree includes a runnable one-thread margin scan in `examples/optimizer/`.
Use its `main.cpp` and `Timing.hpp` with the CMake project above. The application owns
the rules. Each specifies an observation interval, an expected arrival, maximum absolute
skew, threshold, required peak or trough, rising or falling direction and slew limits.
Use radians, volts or amperes for trace levels, trace units per second for slew, and
seconds for all times.

For example, check a rising output current against an expected arrival at 100 ps.
The default in this example is **±5 ps**, inclusive. Set `arrival.maxSkew` for a
different tolerance on each output. A positive measured skew means a late pulse.

```cpp
optimizer::PulseRule rule{70e-12, 130e-12, {100e-12}, 5e-6, 12e-6, 1e6};
rule.validate();
const auto& current = result["I(R_TERM_sum0)"].values();
const auto pulse = optimizer::measure(rule, result.time(), current);

// The same output should arrive 10 ps after a measured clock edge, within 2 ps.
rule.arrival = {10e-12, 2e-12};
rule.validate();
const auto relative = optimizer::measure(rule, result.time(), current, clockEdge.time);
```

For relative checks, first require a valid reference edge. To compare two outputs
that should arrive together, set the target delay to zero and pass the first
crossing as the reference. The observation interval stays in absolute time.
Validate the rules once before dispatch. A missing pulse has no crossing time or skew.
Count missing or extra crossings as failures even if the first arrival looks good.

The example expects one crossing per check in `(begin, end]`. It interpolates between adjacent
output samples and uses the slope of that segment. A crossing exactly on a shared boundary belongs
to the earlier slot. The required level must be reached at or after crossing and by the end of
the slot. Choose a print interval fine enough to resolve the fastest pulse. Interpolation cannot
recover a pulse entirely between samples. For cumulative phase, set the threshold for each expected
phase step.

The example calls `measure()` once per probe on the completed run. It keeps counting extra
edges after a mismatch, so the measurements also serve for graded fitness and diagnostics.

## Results and files

`result.traces()` lists outputs in netlist order. Without `.print`, `.plot` or `.save`, the result
includes all nodes. Each trace has a name, a quantity and one value per output time.
Voltages are in volts, phases in radians and currents in amperes.

Trace lookup ignores case and accepts a dot for the hierarchy separator `|`. Use
`result.find("P(B1.X1)")` for an optional trace. It returns a null pointer if the trace is absent.
The indexing operator throws `josaic::Error` for a missing trace. Keep the result alive while using
references into it. Copying a `Trace` shares its values and keeps them alive independently.

A run writes no files. Use `result.write("trial.csv")` to save all traces or
`result.write_requested_files()` to honor the netlist's `.file` lines. Call `circuit.iv_curves()`
separately for [IV curves](sweeps.md#circuit-iv-versus-model-iv). It returns one `IvCurve` per `.iv` line: the name of the
`model`, the `voltage` in volts and the `current` in amperes, in the order of the sweep. On Windows, pass file paths as
`std::filesystem::path`. Names within netlists are read as UTF-8 first.

## Runtime options

Pass a `josaic::Options` object to `circuit.run(options)` to change these defaults.

| Field | Default | Use |
|---|---|---|
| `solver` | `josaic::Solver::Fast` | Try the [domain solver](performance.md#domain-solver) with automatic fallback. Choose `Blocks` for `-b` or `Reference` for `-r`. |
| `analysis` | `josaic::Analysis::Phase` | What a netlist without a `.print` line records: the phases of the nodes, or with `josaic::Analysis::Voltage` their voltages. |
| `threads` | `1` | Set the maximum number of threads for one run. |
| `exactDelays` | `false` | Set to `true` for fractional transmission-line delays, as with `-A`. |
| `seed` | Unset | Override the netlist seed. With neither seed supplied, Josaic chooses one. |

`result.info()` reports the seed, actual internal timestep in seconds, number of simulated steps
and the reason for a fallback in `notFast`. The solver may retry with a smaller timestep.
Use the returned time axis for measurements, since the print interval can differ from the internal step.

Independent runs can execute concurrently, including calls to `run()` on the same unchanged circuit.
Use `run_with()` for concurrent parameter changes. Do not call `set_parameter()` while another
thread uses the same circuit. For independent trials, start with one simulation thread per trial.

## Handling errors

Catch `josaic::NetlistError` for invalid input or options and `josaic::SimulationError` for a
failed simulation. Both derive from `josaic::Error`, which also covers trace lookup and output errors.
Memory allocation can throw `std::bad_alloc`. A failed trial leaves the circuit available for another run.
