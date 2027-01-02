# Updating

## From 1.2.2 to 1.3.0

Netlists run as before and give the same results, with one exception: with `-a 0`, or `Analysis::Voltage` in the library, every run now calculates
with phases, as it always did with `-a 1`. Such results change only by rounding, and the runs are as fast as the others.

Programs that use the C++ library keep working without a change, and the ABI is still version 16.

## From 1.2.1 to 1.2.2

The separate `josaic-worker` executable and its binary protocol have been removed. Applications that
used the helper can [call the C++ library directly](API.md#repeated-trials). Scripts that invoke
`josaic` and read CSV files can continue to do so. The CLI still supports `--threads`.

Programs that use the C++ library keep working without a change, and the ABI is still version 16. Those that use
the new classes ask for version 1.2.2 in `find_package`.

Netlists run as before. In a large circuit the last digits of a result can change, because the fast solver may divide it in another way.

## From 1.2.0 to 1.2.1

The library was renamed from `josim` to `josaic`. Its public interface changed to
`josaic::Circuit` and `josaic::Result`. Update the source and rebuild against ABI 16.
CMake options with the prefix `JOSIM_` now use `JOSAIC_`.

## From 1.1.0 to 1.2.0

Netlists run as before and give the same results, except for circuits with [pi junctions](numerics.md) (`PHI=PI` in the junction model). In a
superconducting loop such a junction could stay at zero, the top of its potential, for a whole run. Now it carries its spontaneous current, as a real one does.
If you simulated such circuits with an earlier version, run them again.

[Losses](lossy_lines.md) are off unless a transmission line names a model of type `ptl`.

C++ applications have to be compiled again, because the ABI is now version 15, and those that ask for version 1.1.0 in `find_package`
can ask for 1.2.0. On Windows, names of files that they pass are read as [UTF-8](API.md) first.

## From 1.0.0 to 1.1.0

Correct netlists run as before and give the same results. The new [junction models](tunnel_junctions.md) and
[kinds of noise](noise_sources.md) are off unless the netlist asks for them. With the same seed, thermal noise is the same as before.
What can differ:

- Some mistakes in a netlist that went unnoticed are [errors or warnings](messages.md#errors-in-the-netlist) now.
- [`.spread`](syntax.md#spread) also reaches junctions without `area=` and `ic=`. Such netlists get other random values for a seed.
- Inductors coupled with a factor of exactly 1 or -1 give right results now.
- With `-A`, a circuit that already carries current at time 0 no longer loses a small part of the first wave in its lines.

C++ applications have to be compiled again, because the ABI is version 14, and those that ask for version 1.0.0 in `find_package`
can ask for 1.1.0.

## From 0.1.0 to 1.0.0

The program is now called `josaic` instead of `josim-cli`. Change the name in your scripts, or give
them [a link with the old one](install.md#timex-and-other-tools). Netlists, options, output files and results
stay the same.

The C++ library `josim` and the helper `josim-worker` keep their names, and the ABI is the same. C++
applications that ask for version 0.1.0 in `find_package` have to ask for 1.0.0.

## From JoSIM 3.1 to Josaic

Netlists, options and output files stay the same. At the same timestep the results
do, too; the [accuracy page](accuracy.md) lists how closely they agree. What can differ:

- Rounding errors, in the last digits. A circuit that
  [decides by a hair](accuracy.md#circuits-that-decide-by-a-hair) can therefore
  decide differently in a few cases.
- The command line has additional options: `-A` uses exact delays of transmission
  lines, `-b` selects the previous engine, and `-r` follows JoSIM's own method.
  `-j N` lets N threads share the work of one simulation, with the same results.
- C++ applications have to be rebuilt; see [below](#c-applications).

## From JoSIM 3.0 to 3.1

JoSIM 3.1 adds [capacitor initial voltages](model_limits.md#capacitor-voltage),
[BETA_C for RTYPE=0 junctions](model_limits.md#beta-c) and
[quadratic nonlinear inductors](model_limits.md#nonlinear-inductance).
Capacitor `IC=` requires `.TRAN ... DST`. `ALPHA=` specifies differential inductance,
so its cubic self-flux term includes a factor of one third.

Voltage-mode mutual inductors now use the same preceding current samples for
all coupled branches. This correction can change results in existing coupled
circuits. Recheck timestep convergence when comparing them with 3.0.

## From releases before 3.0

Several fixes change simulation results, particularly phase accumulation,
startup, subcircuit parameters, model IV curves and noise. Recheck timestep,
settling time and output sampling when comparing older results with 3.0.
A matching seed does not reproduce the same noise waveform across versions.
The [noise guide](noise_sources.md) explains how noise is calculated.

Named subcircuit parameters and hierarchical pin outputs now work as described
in the [syntax guide](syntax.md#subcircuits). Invalid trace requests, malformed
waveforms and invalid model values produce errors. Output files cannot overwrite
the main netlist or one of its includes.

KLU is the supported solver. The old SuperLU and OpenMP options (`SLU=ON`,
`USING_OPENMP=ON`, `-x` and `-p`) have been removed because they did not provide
working alternative simulation modes. Independent simulations can run on separate threads. Eligible deterministic phase-mode
circuits support several threads within one simulation. The CLI
defaults to one thread; use `--threads N` for more.
See [runtime options](API.md#runtime-options).

The old `ivcurve.py` and `noise_insert.py` scripts are retired. Use the
[circuit-sweep helper](sweeps.md) and native `.TEMP`/`.NEB` controls instead.

## C++ applications

Include `<josaic/josaic.hpp>` and use the headers and library from the same installation.
The compiler and C++ runtime must also be compatible. The [library guide](API.md) covers the
CMake target, parameter changes, concurrent runs and error handling.
