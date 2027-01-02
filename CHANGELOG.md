# Changelog

## 1.3.0

- Every run calculates with phases. `-a 0` and `Analysis::Voltage` still record the node voltages of a netlist without `.print`,
  and such runs are now as fast as the others. Their results differ from before only by rounding.
- The `.iv` curves come from the same calculation, with differences far below the resolution of a plot.
- Unbalanced braces in expressions are an error.
- `-V 1` counts all compact devices of the previous engine and lines its table up on the right.
- Simulations start faster, and output files and noise take less time. The results are the same to the last digit.
- The manual explains the table of `-V 1`, lists the functions for expressions and more error messages, and has new measurements.
- The source is a quarter smaller. `tools/lint.py` checks [rules for the code](docs/DEVELOPMENT.md#rules-for-the-code) in every build.

## 1.2.2

- Removed `josaic-worker` and its binary protocol. For repeated simulations, use the
  [C++ library](docs/API.md#repeated-trials). The `josaic` command line is unchanged.
- Added `SimulationSession` for sequential margin scans. Sessions retain compatible solver
  plans and workspace. The example measures phase, voltage and current pulses with
  configurable thresholds and skew relative to a target time or a reference edge.
- Added `PopulationEvaluator` for parallel parameter searches with per-row seeds, selective probes
  and an application-defined objective. The objective gets the worker's session, so that it can
  score margins with many runs of one candidate.
- Added `Circuit::run_with()` for independent parameter trials on one parsed circuit. Each call can
  use different values and a different seed. Trials share the parsed definitions and can run concurrently.
- The domain solver accounts for scattered separator reads when selecting partitions. Repeated
  library trials can reuse the selected weight. Changing the partition can change rounding.
- Short lines and small source groups use vector operations. Unfiltered traces can reuse their
  simulation storage. The fast solvers skip reservations for unrequested line histories.
- Independent transmission-line fits can run concurrently. The CLI avoids copying the netlist for IV analysis.
- Node voltage and phase requests skip device scans when the label table rules out a device.
- The shared-library ABI is still version 16. Programs built with 1.2.1 work without a change.

## 1.2.1

- The C++ library is called `josaic` and has a new, small interface: one header, `josaic/josaic.hpp`, with the classes `Circuit` and `Result`. Programs that
  were built with the old library `josim` need changes in their source.
- One call runs a circuit, with the same defaults and results as the program. Values of `.param` can be changed between runs.
- Several simulations can run at the same time in one process, on different threads.
- The library prints nothing, writes no file unasked and never ends the process. Warnings are part of the result, and errors have their own types.
- The installation contains one library file, with the solver inside, and no longer the headers of the engine and of KLU.
- The helper `josim-worker` is called `josaic-worker`. Its protocol is the same.
- CMake options that began with `JOSIM_` begin with `JOSAIC_`, for example `JOSAIC_USE_JEMALLOC`.
- Netlists, options of the program and results do not change.

## 1.2.0

- New [transmission lines with losses](docs/lossy_lines.md): `.model name ptl(...)`, and the name on the line, `T1 a 0 b 0 name Z0=5 TD=100p`.
  The metal follows the theory of Mattis and Bardeen, the insulator has a loss tangent, and the defaults are those of niobium with silicon dioxide at 4.2 K.
  With `.temp` the losses make noise. They run on the fast solver. Lines without such a model give the same results as before.
- A junction with `PHI=PI` in a superconducting loop leaves the top of its potential by itself on the fast solver, as it did with `-b` and `-r`. Before, it
  stayed at zero for the whole run if nothing else acted on it. In loops with little more than the smallest inductance for a spontaneous current
  it stayed there with every solver, also in JoSIM. Circuits without `PHI` give the same results as before.
- `PWL` and `PWS` sources accept the same time twice, as a jump: `pwl(0 0 10p 0 10p 1m)`. A time that decreases is still an error, and the message shows both times.
- On Windows, netlists, included files, waveforms and output files can have any name and be in any folder, for example a Chinese one on an English Windows.
  Programs that use Josaic as a library can pass names in UTF-8. Names in the code page of the system still work.
- The shared-library ABI is version 15, so C++ applications have to be compiled again.

## 1.1.0

- `-A` (exact delays of transmission lines) runs on the fast solver, for any delay, also for lines shorter than a timestep. Such
  circuits used the previous, slower solver before.
- With `-A`, a circuit that already carries current at the first sample keeps the right flux in lines whose delay is not a multiple
  of the timestep. Before, a small part of the first wave was lost, so currents and phases stayed slightly off for the whole run. Circuits
  whose sources start at zero are not affected.
- The [manual](https://zoomingguy2.github.io/Josaic/) is new: installing, a first simulation, guides with complete examples (gates, margins
  and yield, SQUIDs, AQFP, transmission lines, jitter, long runs, Python), and pages about options, messages, output files and what Josaic
  cannot do. All examples are in `docs/examples`, and a test runs them.
- New [microscopic tunnel junction model](docs/tunnel_junctions.md), `LEVEL=3` in a junction model. It follows from the BCS
  theory of tunnelling, for any temperature and gap, and runs on the fast solver. Netlists without it give the same results as before.
  `.option noise=quantum,shot` gives it the [noise of the same theory](docs/tunnel_junctions.md#noise), across the gap and including the pair current.
- `RTYPE=2` in a junction model gives the quasiparticle current a [smooth gap](docs/model_limits.md#smooth-gap), with the
  same curve as `RTYPE=2` in WRspice. It was an error before.
- More kinds of automatic noise. `.option noise=` adds them to the thermal noise that `.temp` gives all resistors
  and junctions: `quantum` for the zero-point fluctuations at high frequencies, (2hf/R)·coth(hf/2kT) instead of 4kT/R; `shot`
  for the shot noise of tunnel junctions (`RTYPE=1`), 2eI·coth(eV/2kT); `1/f` (or `flicker`) for slow fluctuations of the critical
  currents; or `all`. They run on the fast solver. Without this option a seed gives the same output as before.
- `KF` in a junction model sets the strength of the 1/f noise.
- `-j`/`--threads` works with the default solver too: the threads share the work of every step of one simulation. This helps
  long simulations of large circuits. The results are the same, bit by bit, with any number of threads. While several threads are
  not faster than one, as in small circuits or on a busy computer, only one works. `-V 1` shows how much they were used.
- Josaic warns if the timestep or the bandwidth (`.neb`) is too coarse for the noise of the junctions, and suggests
  better values. It also warns if a temperature looks like a misprint (`4.2K` means 4200 kelvin), and if kinds of noise are
  chosen but nothing in the netlist has a temperature.
- A resistor of 0 Ω no longer stops a simulation with noise. It has none.
- Mistakes in a netlist that used to go unnoticed or crash the program are reported now:
    - A misspelt waveform, `PULS(...)`, and missing or unclosed parentheses are errors that show the line.
    - A constant source has the value after `DC`, no longer the last word of the line. `I1 0 1 DC 100u * about 70` was 70 A.
    - A warning lists the words that have no effect, such as `* RX` in `R1 1 0 2 * RX`.
    - Coupling factors above 1 and transmission lines without `TD=` or `Z0=` are errors.
- `.spread` and `spread=` now also work for junctions without `area=` and `ic=`, with `spread=` anywhere on the line, and with
  parameters whose names start with R, L, C or B. In these cases a seed gives other random values than before.
- Perfectly coupled inductors, with a factor of exactly 1 or -1, gave wrong results in the default solver since version 0.1.0.
- `tools/circuit_sweep.py --analysis` selected the opposite mode. The default is now called what it always was: phase mode.
- Some error messages showed the wrong arguments for `NOISE`, `EXP`, `PULSE` and `PWL`.
- The page [Noise](docs/noise_sources.md) explains formulas, settings, accuracy and limits.
  [`noise.py`](benchmarks/accuracy/noise.py) compares the noise with exact formulas, and
  [`jitter.py`](benchmarks/accuracy/jitter.py) the jitter of SFQ pulses with a separate, short Python solver in the same file.
- The shared-library ABI is version 14, so C++ applications have to be compiled again.

## 1.0.0

- New name: Josaic, from *Josephson* and *mosaic*. The program is now called `josaic` instead of `josim-cli`, so
  it can be installed next to the original JoSIM. In scripts only this name has to change: options, netlists,
  output files and results are those of 0.1.0.
- The names of the packages start with `Josaic`, for example `Josaic-v1.0.0-windows-x64.zip`.
- The C++ library `josim` and the helper `josim-worker` for persistent clients keep their names. C++ applications
  that ask for version 0.1.0 in `find_package(josim …)` have to ask for 1.0.0. The shared-library ABI is still
  version 13.

## 0.1.0

- New default solver for phase-mode circuits. It cuts the network into small
  domains and solves their linear equations once, before the run starts. A step
  then multiplies small dense matrices and solves a small tree of equations
  between the domains. Identical domains share their matrices and run four at a
  time, and domains that have come to rest are skipped until something
  reaches them. The equations are the same as before: BDF2 with the junction
  phase predicted from the previous steps.
- All packages contain this solver, built from the same code: Linux and macOS on
  Intel, AMD and ARM processors, and Windows. It uses AVX2 and FMA on x86-64 and NEON on
  64-bit ARM. x86-64 processors without AVX2 use the previous solver. The set-up calculates with
  80-bit numbers, or with pairs of doubles where the platform has none. The
  Windows package is built with Clang instead of Microsoft's compiler, which works too.
- Whole runs on one core of an i9-12900K, with both versions built by GCC 16, are 16.2× faster than 0.0.4 on a noisy
  2,657-junction testbench with 9.1 million steps, 13.9× on a 112-junction
  testbench, 5.9× on the JTL string, 4.2× on the 500 ps AQFP deck, 3.5× on
  `gen_pp_ipht`, 2.9× on MAC MCM, 2.3× on the 4-bit KSA, 2.2× on the 8-bit KSA
  and 2.0× on the MUX. Dense meshes of junctions gain little. The Linux x86-64 package gains more,
  5 to 13× on these decks, because the solver of 0.0.4 needs a fast sine from the system's library, which
  that package does without. Compared with stock
  JoSIM 3.1.0 the package is 20 to 65× faster on these decks, and 13× on the 4-bit KSA with
  thermal noise. On the RSFQ and PCL decks no printed voltage differs from stock JoSIM by more
  than 10⁻¹⁰ V; see [runtime and memory](docs/performance.md#measured-results).
- `-b`/`--blocks` selects the previous solver, which also takes over by itself
  for circuits the new one does not cover; `-V 1` names the reason. Apart from
  the fixes below its output is byte-identical to 0.0.4. `-j`/`--threads`
  applies to this solver only.
- What is printed, how often and for how long no longer influences the waveforms.
  With the same timestep and noise seed, two runs of a circuit agree in every bit
  of every value that both of them record, so an extra probe is harmless even in
  circuits that decide by a hair. This holds for the new solver only.
- A warning appears when the delays of transmission lines fit the timestep badly, that is, when
  rounding makes some lines more than 10% too long or too short and these errors
  add up to more than 0.1 ps and one timestep. It suggests a timestep that fits.
- Every solver shows its progress now. Before, only reference mode (`-r`) did, and long
  runs looked as if they had stopped. `-m` still turns it off.
- `FCHECK` after the value of an inductor, a mark of some layout tools, is ignored.
- The CLI keeps only the samples that the output file needs. The 9.1-million-step
  testbench peaks at 584 MB instead of 6.6 GB.
- A seed gives the same thermal noise as before, but not the same rounding.
  Circuits that decide by a hair can therefore decide a few cases differently
  than with 0.0.4, just as 0.0.4 does when a component changes by one part in
  10¹³. Use `-b` to repeat an earlier run exactly.
- A line shorter than the timestep no longer makes the set-up start again for
  every halving of the step.
- Output files are written faster, with the same characters as before. The program formats
  the numbers itself now, in about 25 ns each. The C++ library needs 200 ns or more, or 85 ns with
  `std::to_chars`, which the compiler of the Linux packages does not have. That took up to a third
  of a run with the new solver. Raw files and terminal output gain in the same way.
- Thermal noise takes less time, with the same numbers. The generator of the C++ library that the
  Linux x86-64 package is built with jumps on a random bit, which no processor can predict; without that jump
  a number takes 2.9 instead of 9.5 ns. On ARM the normally distributed numbers are now calculated with
  vector instructions, as before on x86-64 only.
- Fixed wrong printed currents of coupled inductors. When a printed coil was
  coupled to one that was not printed, and that one to a third, its current was
  wrong in most samples. Voltages, phases and the simulation itself were not
  affected. All earlier releases of this fork have this error; stock JoSIM does not.
- Fixed a capacitor in a subcircuit that was merged with a parallel one, and
  could then not be printed, when it was requested with `.` as the separator.
- Fixed "Non-finite solution" in reference mode on some large circuits. KLU's
  default pivot threshold can let the factors grow without bound; they are now
  checked and, if necessary, computed again with stricter pivoting.
- Fixed a crash when the model of a junction does not exist, for example because its name is
  misspelled. The program announced a default model and then crashed, as stock JoSIM does. It is
  an error now, as the manual says.
- Fixed `-A` with delays far longer than the run. It reserved memory for the whole delay, and could stop
  without a message when there was not enough.
- Fixed lost digits on Windows and Apple Silicon. The program passes some values on
  as text, such as the sum of parallel capacitors, and wrote 16 digits there where a double needs 17.
- A seed gives the same noise on every platform now. Microsoft's library drops the last 11 of
  the 64 random bits of each number, so noise on Windows differed by rounding.
- The shared library ABI is now version 13. Rebuild C++ consumers against these
  headers. The library keeps the previous solver unless
  `SimulationOptions::domains` is set.
- New page [accuracy](docs/accuracy.md): the timestep error of the reference decks, a comparison with
  WRspice at decreasing timesteps, and the effect of rounded line delays.
  `benchmarks/accuracy/timestep.py` does the same check for any netlist.
- `benchmarks/memory/measure_memory.py` reports the largest difference between both
  programs and the clock of each run.
- The README is written for circuit designers now. The details of the solvers moved
  to the page [runtime and memory](docs/performance.md), and the history of the versions before 2.7
  to the end of this file.

## 0.0.4

- Reduced SIMD device-packet state. Junction, resistor, capacitor and
  voltage-source packets no longer carry final-five-step diagnostic history;
  those steps run through the scalar kernels.
- Shared static junction model data across packets. Grouping junctions by model
  and restoring original junction locality reduced the hot junction packet from
  960 to 352 bytes.
- Matched scalar fallback retry-state commit rules and voltage-recurrence
  rounding to the vector kernels, preserving retry behavior and accuracy.
- Paired single-core measurements against 0.0.3 show 1.12× on MAC MCM, 1.17× on
  the 4-bit KSA, 1.16× on the JTL string, 1.10× on `gen_pp_ipht`, 1.04× on the
  full 3.587 ns AQFP KSA reduced path and 1.05× on its 500 ps deck. The MUX is
  unchanged within run-to-run variation and the 8-bit KSA is about 1.5–2%
  slower in those paired runs. All 43 CTest targets pass, and MAC MCM and full
  AQFP outputs are bit-identical to 0.0.3.
- Clarified the accuracy documentation, including why the four-junction AQFP
  Sum 11 testbench is used to expose the worst line-rounding error from the
  larger simulation and why the rounded row depends on the platform math
  library. The accuracy regression now accepts that rounded-edge variation
  while still requiring fractional mode to reduce the error.

## 0.0.3

- Restored jemalloc as the default allocator for maximum speed. The CLI and
  worker use a 50 ms dirty-page decay and zero muzzy decay so freed pages are
  returned promptly instead of inflating peak RSS. Configure with
  `-DJOSIM_USE_JEMALLOC=OFF` to use the system allocator; arithmetic and output
  values are unchanged.
- Release packages now ship jemalloc themselves: Linux bundles
  `lib/libjemalloc.so.2` beside the executable, while the macOS and Windows
  packages link jemalloc statically.
- Refreshed the runtime and memory benchmarks with the default jemalloc build.
  Peak RSS is 34.6% lower on the MUX, 26.4% lower on the 8-bit KSA, 53.9% lower
  on the 4-bit KSA, 35.5% lower on the JTL string, 46.0% lower on gen_pp_ipht,
  51.1% lower on MAC MCM, and 99.0% lower on the full 3.587 ns AQFP KSA reduced
  path. End-to-end speedups are 9.12–15.74× on the small reduced-path cases and
  9.29× on full AQFP. The full-AQFP memory reduction remains dominated by stock
  JoSIM retaining unrequested ideal-transmission-line histories.

## 0.0.2

- Reduced peak memory without changing floating-point arithmetic or output
  semantics. Colored-noise state and per-component thermal/IC noise functions
  are stored out of line; subcircuit node-name strings, whole-circuit sanity
  copies, and cold parse-time netlist data are avoided or released; generic
  devices and setup metadata are released once block state owns their data;
  solver, matrix, and consumed output histories are freed as soon as they are
  no longer needed. Retry-only netlist data is dropped during the transient and
  reparsed on demand by the CLI. Result histories use pointer-sized handles,
  transient graph maps use 32-bit indices, and state arrays reserve exact
  capacities. The CLI now frees history after output conversion; library
  callers can opt in with the `Output(..., true)` overload.
- The default build uses the system allocator; jemalloc remains available with
  `-DJOSIM_USE_JEMALLOC=ON` for speed-first builds.
- The shared library ABI is now version 12 because the component and waveform
  layouts changed. Rebuild C++ consumers against these headers.
- Added the peak-RSS benchmark in `benchmarks/memory` and documented the
  memory goal, tricks, accuracy and stock comparisons in the README. Measured
  peak RSS is 38.3% lower on the MUX, 27.0% lower on the 8-bit KSA, 50.9% lower
  on the 4-bit KSA, 42.1% lower on the JTL string, 48.5% lower on gen_pp_ipht,
  50.5% lower on MAC MCM, and 99.0% lower on the full 3.587 ns AQFP KSA reduced
  path. The full-AQFP figure is dominated by stock JoSIM retaining unrequested
  histories for its 7,517 ideal transmission lines, not by the new compact
  component-storage changes. Runtime remains 8.8–15.5× faster than stock on the
  small reduced-path cases and 9.34× on full AQFP. The 500 ps AQFP prefix was
  removed from the benchmark set in favor of the full transient.


## 0.0.1-alpha.1

- Added an optimized runtime for eligible phase-mode circuits, including
  driven-inductor and nodal reduction, independent blocks, sparse LDLᵀ sweeps,
  SIMD junction updates, and packed numerical checks.
- Added a persistent local trial worker for compatible callers and buffered
  CSV/DAT formatting on toolchains with floating-point `std::to_chars`.
- Preserved seeded thermal-noise draw order in the optimized single-block path.
- Added coupled-inductor Schur reduction with automatic selection for all
  positive stop times and `-r`/`--reference` for the full scalar path. A finite
  `coupledReductionHorizon` remains configurable.
- Added compact AVX2 transform packets with unrolled projection/reconstruction,
  padded sparse sweep groups, vectorized capacitor and voltage-source stamping,
  cold-history trimming, and deterministic parallel-capacitor merging.
- Eliminated runtime reconstruction of lossless transmission-line port currents
  and voltage-source phase histories by advancing those histories locally from
  solved node phases. On reduced blocks junction voltages are derived from
  phase history; blocks that solve the full system retain the solved
  junction-voltage state so long compact trajectories stay stock-matching.
  Requested traces and full-state residual checks still recover the complete
  state.
- Added optional physical transmission-line delays: `-A`/`--accuracy` (alias
  `--accurate-delays`) interpolates fractional delays and treats sub-step delays
  implicitly, while the default still rounds delays to the timestep for legacy
  compatibility. Added the AQFP Sum 11 accuracy benchmark and its regression
  test.
- Added component-aware separator ordering for large coupled systems, flat
  sorted sparse reduction and affine-expression storage, output-certified direct
  reconstruction, pruned affine compilation with numeric full-state replay and
  an overflow guard for unobserved variables, fast paths for bare numeric
  parameter literals and `CUS(...)` paths, in-place component construction, and
  exact capacity reservations.
- Added regex-free whitespace parsing and optional jemalloc linking for lower
  setup allocation overhead. Updated benchmark documentation with the latest
  six-circuit results and the full AQFP stock/reference comparison.
- The final six-circuit medians are 9.18×–15.86× stock with maximum trace error
  at or below 1 × 10⁻¹² V (1 × 10⁻¹³ A for AQFP current). The stock-matching
  full AQFP reference path (`-r`) is 1.27× and byte-identical.
- The shared library on this branch uses ABI version 11. Rebuild C++ consumers
  against the matching headers and library.

- Extended capacitor `IC=` initialization to phase sources and all four linear
  controlled sources (`E`, `F`, `G`, `H`) in both analysis modes. Initial source
  constraints, derivatives and phase offsets now supply consistent histories,
  including after timestep restarts. Inconsistent or underdetermined states
  produce an error. See the [initial-state guide](docs/model_limits.md#capacitor-voltage).

## 3.1.0

- Added `BETA_C` model input for `RTYPE=0` junctions. It calculates RN from the
  nominal Stewart–McCumber parameter, Ic and C. See the
  [damping guide](docs/model_limits.md#beta-c) for requirements and examples.
- Added capacitor `IC=` for `.TRAN ... DST`, with consistent initial voltages,
  currents and histories in both analysis modes and after timestep restarts.
  Phase sources and controlled sources are not yet supported in these IC runs.
  See the [initial-state guide](docs/model_limits.md#capacitor-voltage).
- Corrected voltage-mode mutual-inductor history ordering so coupled branches
  use the same preceding current samples.
- Added quadratic nonlinear inductors with `ALPHA=`, using differential
  `Ld(I)=L0*(1+ALPHA*I^2)`. Both modes solve the corresponding flux law, including
  reciprocal constant mutual coupling, with bounded Newton correction and
  timestep retries. See the [inductor guide](docs/model_limits.md#nonlinear-inductance).
- Capacitor initialization and nonlinear inductors change public C++ component
  layouts. Rebuild applications with matching 3.1 headers and libraries. Shared
  libraries use ABI version 4.

## 3.0.0

This release adds gate-controlled junctions, additional noise sources and
parameter-sweep tools, along with fixes to phase accumulation, startup and
subcircuit handling. C++ applications must be rebuilt with matching 3.0 headers
and libraries. See [updating to 3.0](docs/compatibility.md).

### Added

- Gate-controlled Josephson junctions using `GC=node` and `GWIDTH`, with gate
  voltage interpreted in volts in both analysis modes.
- Power-law noise, flux noise and fractional critical-current fluctuations.
  The [noise guide](docs/noise_sources.md) describes their units and bandwidth.
- Model-IV controls `STEP`/`ISTEP`, `TSTEP`, `TSTOP` and `TSTART` for current
  increments, simulation duration and averaging windows. `GTJJ` sets gate bias.
- A circuit-sweep helper for independent parameter points and complete-circuit
  IV curves. Each point runs in a separate simulator process.
- Named subcircuit parameters with header defaults, per-instance overrides,
  nested scopes and local junction models.
- Examples for floating flux lines, SQUID noise, capacitor charging and
  Stewart–McCumber parameter conversion.
- Verbose output showing the effective random seed, final internal timestep
  and computed sample count.

### Fixed

- Corrected accumulating voltage-mode junction phase error caused by differing
  Josephson constants in the matrix and history equations (#91).
- Corrected junction and phase-source histories during startup, including phase
  integration and the first voltage samples after startup.
- Noise-source output now contains the samples applied during simulation,
  rather than re-evaluating an advanced random generator at earlier times.
- Corrected white-noise bandwidth normalization for linear interpolation.
  Automatic thermal noise now follows the junction's active resistive slope,
  including the transition region.
- Corrected power-law noise weights and sampled-process normalization. These
  noise fixes change seeded waveforms; see the [migration notes](docs/compatibility.md).
- Seeded repeated runs and timestep retries reset cached Gaussian samples as
  well as random-number engines.
- Model-IV points start with fresh device histories and retain their requested
  bias when a timestep retry rebuilds the testbench.
- Corrected hierarchical pin aliases, ground handling and trace differences.
  Names such as `GNDREF` no longer short to ground; `C()` again aliases current.
- Corrected expression parsing for engineering suffixes, signed exponents,
  unary signs, function powers and `LOG10`. Invalid expressions report errors.
- Corrected custom-waveform timing, interpolation, delayed repetition and
  relative paths. File paths and model-IV output names retain their case.
- Corrected print-grid rounding that produced uneven output intervals for
  integral timestep ratios. Output still uses actual internal samples.
- Validated sine cycle counts, pulse timing, piecewise waveform grids, junction
  model domains and transient sample counts. Invalid inputs fail with a useful
  diagnostic instead of crashing or producing non-finite output.
- Cyclic includes and recursive subcircuits report errors. Output cannot
  overwrite an input netlist, including through a hard-link alias.
- Failed writes and flushes are reported for CSV, DAT, RAW, model-IV files and
  standard output. Non-finite derived traces are rejected before opening files.
- Library failures throw exceptions instead of terminating the host process;
  solver allocations are released after failures and timestep retries.
- Reduced transient-history allocations, per-step copying and progress-worker
  CPU use. Impossible result-storage requests report an error.
- Updated plotting tools for Pandas 3, phase scaling, comparison timestamps and
  image dimensions. HTML and image exports check inputs and output paths.
- Phase-count specifications support nonuniform timestamps, reversals and
  returns toward zero after the requested stability interval.

### Build and distribution

- CMake/CTest 3.21 or newer is required. Builds use C++17 and C11, with pinned
  solver archives and checksum verification.
- Fixed installed CMake dependencies, exported headers, static runtimes and
  filesystem linking on older GNU toolchains. Static and shared libraries are
  supported; CMake packages and Unix shared libraries use major version 3.
- Packages are available for Linux x86_64 and AArch64, Windows x64, and macOS
  Apple Silicon and Intel. Downloads include manifests and SHA-256 checksums.
- Added cross-platform build, library, numerical, documentation and Python-tool
  checks, plus optional sanitizer and LLVM coverage builds.
- Removed inactive SuperLU and OpenMP selections. KLU is the supported solver.
- Retired `ivcurve.py` and `noise_insert.py`. Use the circuit-sweep helper and
  native `.TEMP`/`.NEB` controls respectively.
- Unsupported capacitor `IC=` requests now report an error. See the
  [model guide](docs/model_limits.md) for preparing a charged capacitor.

## 2.7 — 2025-12-19

- Added deterministic noise and component spread through `.option seed=value`.
- Added phase offset and finite cycle counts to sinusoidal sources.
- Documented piecewise sinusoidal sources and corrected waveform handling.
- Updated platform builds and included accumulated bug fixes.

## 2.6.10

- Fixed a bug resulting in sub optimal performance in the custom function.

## 2.6.9

- Fixed a bug resulting in bad optional access when shorting transmission line components.

## 2.6.8

- Add a fix to warn of subcircuit redefenitions. Redefintions now overwrite the previous definition.
- Add a fix when parameters are used in subcircuits but defined within the global scope.

## 2.6.7

- Added ability to parameterize time points specified for `.tran` and `pwl` commands.

## 2.6.6

- Fixed a bug in noise source generation when noise step is less than or equal to the simulation step.
- Reduced aggressiveness of timestep scale down when close to transmission line step delay size. Now only scales down if TX delay is less than 1 step (previously 4)
- Added output dimensions option to josim-plot script when writing directly to PDF, SVG, EPS, etc.

## 2.6.5

- Updated the CPR specification in the JJ model to allow multiple simulataneous harmonics.
- Added a Notepad++ UDL syntax highlighting script to the scripts folder.

## 2.6.4

- Added the ability to specify CPR in the JJ model to enable non-sinusoidal CPRs needed for pi-junctions.

## 2.6.3

- Fixed a bug where Windows and CentOS parameters do not coincide. Issue was due to expression substitution.

## 2.6.2

- Fixed sp_generator.py having invalid tab spacing
- Fixed Area= and Ic= JJ parameters not producing the same result for the same critical current

## 2.6.1

- Fixed an issue with custom waveform where it wasn't reading from the file properly
- Added spline method for cubic interpolation of custom waveform
- Moved entire codebase to 64bit integers to allow larger/longer simulations
- Fixed parameters
- Fixed transmission line integer step delay rounding issue that caused an error build up

## 2.6

- Full Johnson-Nyquist temperature noise for Resistors and Resistive branch of RCSJ model
- Phi-junction model with verified Pi junction results
- Various bug fixes and code clean up

## 2.5.8

- Updated KLU to a 64-bit version capable of handling non-zero count larger than the maximum value of a 32-bit integer.
- Included SuperLU 64-bit that can be activated using the *-x 1* switch (default 0 for KLU).
- Bug fixes to pulse command.

## 2.5.7

- Fixed an issue with comparison of double values for small numbers between various compilers.

## 2.5.6

- Fixed a initial values when converting between phase and voltage when simulation output does not start at 0.

## 2.5.5

- Fixed a bug in output conversion when plotting voltage in a phase simulation and vice versa.

## 2.5.4

- Fixed comparison function for GCC interpretation of double values

## 2.5.3

- Fixed an issue with the pulse command producing incorrect pulses
- Fixed an issue where timesteps smaller than 10fs were causing out-of-range issues
- Various other bug fixes

## 2.5.2

- Fixed a major issue with relative paths not being correctly evaluated causing files to not be found even though the correct path was specified.

## 2.5.1 — 2021-05-18

- Added .spread command. See documentation for more details.
- Added .file command. See documentation for more detauls.
- Added .iv command. See documentation for more details.
- Fixed a bug where .neb value was not being read properly
- Fixed a bug where pulse source type was outputting incorrect number of pulses.
- Fixed a bug where custom waveform was not allowing cubic interpolation method.
- Code cleanup.

## 2.5 — 2021-03-05

- Phase mode is now the standard analysis mode. Produces the exact same results as voltage.
- Trapezoidal method has been replaced by superior 2nd order Gear method.
- JoSIM now internally determines the convention. (-c option removed)
- New progress indicators added. Spawns a seperate non blocking thread.
- New verbose modes. 1: Circuit statistics. 2: 1 + Parameters and evaluated values. 3: 2 + Complete expanded netlist.
- New DC source type. I.e. V01 1 0 DC 5V
- JJ has new IC= parameters that supersedes AREA= but ultimately performs similar model parameter scaling.
- Fixed NOISE source type to have syntax NOISE(AMP TD TSTEP)
- New '.temp' and '.neb' commands for noise thermal noise analysis
- Transient simulation command now allows PRSTART and PRSTEP commands. .tran TSTEP TSTOP PRSTART PSTEP
- Various memory improvements and overall speed-up
- Reduced output file size.
- Rewrote documentation: [JoSIM Documentation](https://joeydelp.github.io/JoSIM)
- Various bug fixes

## 2.4.1 — 2020-03-09

- Fixed an issue where "GND" was not recognized as ground, creating a new node causing matrix singularity.
- Fixed an issue with multiport devices (TX, CCCS, CCVS, VCCS, VCVS) not adding the 3rd and 4th node to the node map.
- Fixed an issue with multiport devices not expanding properly if part of subcircuits.
- Various other bug fixes

## 2.4 — 2020-02-07

- Complete rewrite of core internals
- Modularization of each component allowing easier implementation of integration methods
- Error reporting major improvment. Less random exits with no warnings. Better exits.
- Focus on object orientation for improved library access
- Speed up of matrix creation algorithm
- Improvements to output format
- Inclusion of '.include' control card
- Capability to read from standard in using '-i' command
- Various bug fixes

## 2.3 — 2019-05-10

- Major changes to JoSIM internal engine
- Removal of plotting engines in favor of external tools such as Python
- Introduction of pyJoSIM and libjosim packages
- Immense speed-up of internals
- Various bug fixes

## 2.2 — 2019-02-12

- Major rewrite of most of JoSIM code to accommodate library creation for use in C++ and Python
- Implementation of a phase source for use in phase-mode simulation

## 2.1 — 2019-01-16

- Inclusion of the Haberkorn junction current which allows for user switching between ballistic and normal electron tunneling
- Various bug fixes

## 2.0 — 2018-10-10

- New analysis method that allows Modified Nodal Phase Analysis (see ReadMe)
- Major memory improvement by not creating intermediate A matrix
- Various bug fixes

## 1.3 — 2018-07-28

- Addition of mutual inductance with the netlist label **K**
- Addition of the sinusoidal source (Voltage and Current)
- Various bug fixes
- AQFP now works

## 1.2 — 2018-07-17

- New Release brings RType=1 to the RCSJ model of the Josephson Junction.
- Various bugs have been fixed.
- Data structures have been majorly altered.
- Other changes and fixes

## 1.1 — 2018-06-04

- Ability to change between plotting libraries (NONE, FLTK or Matplotlib [Default])
- Major bug fixes
- JoSIM now supports WRSpice syntax (mostly)
- Parameterization of component values with expression parsing
- Code cleanup and commenting

## 1.0 — 2018-05-03

- Initial release of JoSIM
- Default FLTK plotting engine
- Replaces JSIM as default simulator
