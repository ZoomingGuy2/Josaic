<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/img/banner-dark.svg">
    <img src="docs/img/banner-light.svg" alt="Josaic: fast simulation of superconducting circuits" width="100%">
  </picture>
</p>

**A fast simulator for superconducting circuits. It is a fork of JoSIM with a new engine, more junction models and
more kinds of noise, and it runs your JoSIM netlists as they are.**

- **Speed:** typically 20 to 90 times faster than JoSIM on one core, with [the same waveforms](#can-i-trust-the-results).
- **Several threads:** `-j 4` shares one long simulation of a large circuit among four threads, with the same results.
- **Two more junction models:** the [microscopic theory](docs/tunnel_junctions.md) of the tunnel current, and an RCSJ model with a
  [smooth gap](docs/model_limits.md#smooth-gap). Both run on the fast engine.
- **Transmission lines with losses:** a pulse on a long niobium line fades as it does on a chip, once the line names [a model](docs/lossy_lines.md).
- **Noise beyond thermal noise:** [quantum noise, shot noise and 1/f noise](#noise) take one more line in the netlist.

Josaic simulates superconducting circuits over time: RSFQ, AQFP, PCL, SQUIDs and
anything else made of Josephson junctions, inductors, capacitors, resistors and transmission lines.
You describe the circuit in a SPICE-style netlist and get voltages, currents and phases as
a CSV file. It is based on [JoSIM](https://github.com/JoeyDelp/JoSIM) by Johannes Delport:

```sh
josaic -o result.csv my_circuit.cir
```

The name combines *Josephson* and *mosaic*: Josaic cuts a circuit into many small pieces, solves each one
in advance and [puts them back together](#how-does-it-work).

**[How much faster?](#how-much-faster)** ·
**[Can I trust the results?](#can-i-trust-the-results)** ·
**[Noise](#noise)** ·
**[Get it](#get-it)** ·
**[Use it](#use-it)** ·
**[Limits](#limits)**

## Why use it?

- **You run the same circuit many times.** Margins, yield and optimization take hundreds or
  thousands of runs. 1,000 runs of the 4-bit adder below take JoSIM 42 minutes and Josaic
  one and a half, on one core.
- **Your circuit is big.** The 32-bit AQFP adder below has 8,908 junctions and 7,517 line
  segments. For its full 3.6 ns JoSIM needs 26 GiB of memory. Josaic needs 0.15 GiB and
  15 seconds, so it runs on a laptop.
- **You need accurate timing.** At a timestep of 0.25 ps, as in the RSFQ circuits below, pulses are
  up to 1.4 ps off. With Josaic you can make the step so small that this error almost vanishes, and
  still finish before JoSIM does. See [below](#is-your-timestep-small-enough).
- **You simulate noise and jitter.** Thermal noise, quantum noise, shot noise and 1/f noise are built in, run on
  the fast engine, and are [checked against exact formulas](#noise).

## How much faster?

Whole runs on one core, from reading the netlist to writing the CSV file, with the same
timestep and the same output:

| Circuit | Logic | Junctions | JoSIM 3.1.0 | Josaic | Faster | Memory |
|---|---|---:|---:|---:|---:|---:|
| [JTL string](test/ex_jtl_string.cir) | RSFQ | 2,006 | 4.57 s | 0.049 s | **94×** | 48 → 31 MiB |
| [Partial-product generator of an 8-bit multiplier](test/ex_gen_pp_ipht.cir) | RSFQ | 3,904 | 5.65 s | 0.13 s | **43×** | 87 → 48 MiB |
| [4-bit Kogge–Stone adder](test/ex_ksa4bit.cir) | RSFQ | 2,095 | 2.53 s | 0.088 s | **29×** | 66 → 33 MiB |
| the same with thermal noise at 4.2 K | RSFQ | 2,095 | 3.15 s | 0.16 s | **20×** | 66 → 33 MiB |
| Multiply–accumulate unit on a multi-chip module | RSFQ | 5,672 | 54.4 s | 1.38 s | **40×** | 140 → 76 MiB |
| Multiplexer | PCL | 1,060 | 6.79 s | 0.18 s | **37×** | 37 → 27 MiB |
| 8-bit Kogge–Stone adder | PCL | 1,105 | 189 s | 5.82 s | **32×** | 141 → 96 MiB |
| 32-bit Kogge–Stone adder, first 1.5 ns | AQFP | 8,908 | 231 s | 6.60 s | **35×** | 10.9 GiB → 152 MiB |

These are measured times on Linux with an Intel Core i9-12900K at 2.7 GHz. Both programs ran on the
same core, in turns. The three circuits with a link are in this repository, so you can
[repeat the measurement](benchmarks/memory/README.md). [Runtime and memory](docs/performance.md) has the
details.

**Windows, Mac and ARM.** All packages contain the same engine. On the test computers of GitHub it ran
the three circuits with a link 16 to 117 times faster than the official JoSIM for the same system:

| Computer | JTL string | 4-bit adder | Partial products |
|---|---:|---:|---:|
| Linux, Intel Xeon 6975P-C | 92× | 30× | 40× |
| Linux, ARM Neoverse-V3 | 55× | 16× | 24× |
| macOS, Apple M1 | 117× | 34× | 55× |
| macOS, Intel Core i7-8700B | 72× | 22× | 53× |
| Windows, AMD EPYC 9V45 | 50× | 20× | 27× |

## Can I trust the results?

**At the same timestep you get the waveforms of JoSIM.** Josaic solves the same equations with the
same integration method and the same junction model. In the RSFQ and PCL
circuits above, no printed voltage differs from JoSIM by more than 10⁻¹⁰ V.

**An independent simulator agrees.** We also ran the circuits in
[WRspice](http://wrcad.com), which shares no code with JoSIM. The smaller the timesteps of
both programs, the closer their results came.

### Is your timestep small enough?

A timestep that is too coarse shifts pulses in time. The error falls with the square of the step: a
step 10 times smaller is 100 times more accurate, and takes 10 times as long. That is a good
use for a faster engine.

The table shows how far the worst pulse of each circuit is off at the timestep in its
netlist, and how far at the smaller step that Josaic can run **in the time JoSIM needs for
the coarse one, or less**:

| Circuit | Netlist's step | Off by, JoSIM 3.1.0 | Off by, Josaic in the same time or less | More accurate | WRspice check |
|---|---:|---:|---:|---:|---:|
| 4-bit Kogge–Stone adder, RSFQ | 0.25 ps | 159 fs | 0.009 fs at 0.005 ps | **10,000×** | 3.92 fs |
| Partial-product generator, RSFQ | 0.25 ps | 49.3 fs | 0.049 fs at 0.005 ps | **1,000×** | 5.13 fs |
| JTL string, RSFQ | 0.25 ps | 88.6 fs | 0.040 fs at 0.0039 ps | **2,000×** | 2.07 fs |
| Multiply–accumulate unit, RSFQ | 0.25 ps | 1,362 fs | 1.24 fs at 0.01 ps | **1,000×** | 42.8 fs |
| Multiplexer, PCL | 0.1 ps | 34.1 fs | 0.038 fs at 0.0031 ps | **800×** | 1.59 fs |
| 8-bit Kogge–Stone adder, PCL | 0.02 ps | 1.02 fs | 0.016 fs at 0.0025 ps | **60×** | 0.009 fs |

"Off by" is the largest shift of any pulse against the converged result, a Josaic run
at a still smaller step. The 4-bit adder gains the most because its transmission lines fit the smaller
step, but not the coarse one. "WRspice check" is how close WRspice comes to the converged result at the
smallest step we gave it. What is left there is mostly the timestep error of WRspice.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/timestep-dark.png">
  <img src="docs/img/timestep.png" alt="Clock output of the multiply–accumulate unit: JoSIM at 0.25 ps is 1.4 ps late; Josaic at 0.01 ps and WRspice agree">
</picture>

*The clock pulse at the output of the multiply–accumulate unit, 1.05 ns after it entered. Josaic needed
less time for the red curve than JoSIM for the gold one.*

At the same step, JoSIM and Josaic are off by the same amount. A good start for RSFQ circuits is a step of
0.05 ps: it kept all pulses in these circuits within 41 fs, and Josaic still ran
8 to 56 times faster than JoSIM at 0.25 ps. To check your own circuit, save the script
[`timestep.py`](benchmarks/accuracy/timestep.py). It runs a netlist at several steps and shows how far
each result is off:

```sh
python3 timestep.py josaic my_circuit.cir
```

### Many short transmission lines?

JoSIM rounds the delay of every line to a whole number of timesteps, at least one, and Josaic does the
same by default. In the 32-bit AQFP adder the clock runs through 3,485 segments in series, and 2,584 of
them have a delay of only 20 fs. At the timestep of the netlist each of these becomes 31 fs long. This
adds up: the clock reaches the outputs 28 ps late, and some of them carry wrong bits, in both programs.
JoSIM does not tell you. Josaic prints a warning if the delays in your netlist fit the timestep badly, and
it suggests a better one. Two things help:

- Choose a smaller timestep that divides your shortest delays. At 0.01 ps the outputs of the adder are
  typically within 0.03 ps of the right time, and Josaic needs 35 seconds for it.
- Or add `-A`. Josaic then uses the exact delays at any timestep, with the same fast engine. This adder then takes
  about twice as long, 33 seconds, and its outputs are typically within 0.002 ps of the right time.

All measurements are on the page [Accuracy](docs/accuracy.md).

## Noise

Every resistor and every junction gets its noise by itself. Two or three lines in the netlist are enough:

```spice
.temp 4.2
.neb 5T
.option noise=quantum,shot,1/f seed=7
```

`.temp` switches thermal noise on, at this temperature in kelvin. `noise=` adds the other kinds, `.neb` is the bandwidth in Hz,
and a run with the same `seed` repeats the same noise.

| Noise | Density | When you need it |
|---|---|---|
| Thermal | 4kT/R | always |
| Quantum | (2hf/R)·coth(hf/2kT) instead of 4kT/R | for unshunted junctions, and for everything well below 4 K |
| Shot | 2eI·coth(eV/2kT) for the tunnel current I | for unshunted junctions that carry a voltage |
| 1/f | K·Ic²/f in the critical current Ic | for slow signals below about 1 kHz, as in SQUIDs |

It makes a difference: after 20 unshunted junctions of 100 µA the timing jitter of a pulse is 59 fs with thermal noise only, and
97 fs with quantum and shot noise. In a JTL with shunted junctions it is 147 and 158 fs.

### Is the noise right?

**Each kind of noise follows its formula, also inside running junctions, and pulses get the right jitter.** The dots are
Josaic. The lines are exact formulas. For the jitter, where there is none, they come from a short Python solver in this
repository, written only for this check. It shares no code with Josaic and draws other random numbers:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/noise-dark.png">
  <img src="docs/img/noise.png" alt="Noise of a resistor, of an unshunted junction, voltage of shunted junctions near their critical current, and jitter of SFQ pulses: Josaic agrees with the formulas and with the short Python solver">
</picture>

| At 4.2 K | Expected | Josaic |
|---|---:|---:|
| Mean square voltage of a 1 pF capacitor with a resistor, kT/C | 58.0 µV² | 58.2 µV² |
| Quantum noise of a 10 Ω resistor at 1 THz | 132.5 pA²/Hz | 131.9 pA²/Hz |
| Shot noise of an unshunted junction at 3.5 mV | 70.1 pA²/Hz | 70.3 pA²/Hz |
| Voltage of a 50 µA junction at its critical current | 60.5 µV | 61.2 µV |
| Linewidth of a junction that oscillates at 545 GHz, with quantum noise | 518 MHz | 533 MHz |
| Jitter after 20 junctions of a JTL, thermal noise | 147.0 fs | 147.1 fs |
| Jitter after 20 unshunted junctions, quantum noise | 97.1 fs | 94.2 fs |

The remaining differences of up to 3% come from the timestep and the bandwidth. They shrink to about 1% when the timestep is made smaller.

**Check it yourself.** Both tests are in this repository as single files:
[`noise.py`](benchmarks/accuracy/noise.py) compares 14 values with formulas and needs only Python,
[`jitter.py`](benchmarks/accuracy/jitter.py) contains the Python solver and needs NumPy. Each takes about a minute:

```sh
python3 noise.py josaic
python3 jitter.py josaic
```

### Which settings does it need?

- **Shunted junctions, as in RSFQ:** the defaults are enough. Even at 0.25 ps the jitter after 20 junctions of a JTL is right within 2%.
- **Unshunted junctions:** use `.neb 5T` and a timestep of 0.025 ps. Their noise is concentrated at about 0.5 THz, where the
  defaults (`.neb 1T`, 0.25 ps) lose most of it, and a third of the jitter with it.

Josaic warns you when junctions lose a noticeable part of their noise, and suggests better values.

### What is not included?

- **Quantum tunnelling of the phase.** The tunnel currents through a junction are simulated. Its phase, however, is an ordinary
  number, which noise can push over an energy barrier but which cannot tunnel through one. That is right for jitter and
  grey zones, but not for the rates of extremely rare switching errors in unshunted junctions.
- **Heating.** Every component has the temperature you give it. Set `TEMP=` on a shunt that is warmer than the rest.
- **Noise from outside,** such as that of a supply. Add a [noise source](docs/noise_sources.md#noise-sources-in-the-netlist) for it.

[Noise](docs/noise_sources.md) explains the formulas, their implementation, the settings and all measurements.

## Get it

Download the package for your computer from the
[latest release](https://github.com/ZoomingGuy2/Josaic/releases/latest), unpack it and run
`bin/josaic`. There is nothing to install.

| Computer | Package |
|---|---|
| Windows | `windows-x64` |
| Mac with Apple Silicon | `macos-arm64` |
| Mac with Intel processor | `macos-x86_64` |
| Linux, Intel or AMD | `linux-x64-rhel6` |
| Linux, ARM | `linux-arm64-rhel7` |

All packages are built from the same code and contain the same engine. An Intel or AMD processor needs AVX2 for
it, which Intel Core has since 2013 and every AMD Ryzen has. On an older one Josaic uses its previous
engine, which is slower and gives the same results.

- **Linux:** keep the directories `bin` and `lib` together.
- **macOS:** if the system refuses to open the program, run
  `xattr -dr com.apple.quarantine bin/josaic` once.
- **Windows:** if SmartScreen warns, choose **More info → Run anyway**.

### Build it yourself

You need Git, Python 3, CMake 3.21 or newer, and GCC or Clang:

```sh
git clone https://github.com/ZoomingGuy2/Josaic.git
cd Josaic
cmake -S . -B build/dev -DCMAKE_BUILD_TYPE=Release
cmake --build build/dev --parallel 4
build/dev/josaic -o adder.csv test/ex_ksa4bit.cir
```

The [build instructions](docs/DEVELOPMENT.md) cover Windows, the tests and the C++ library.

### Run repeated simulations

For parameter sweeps, margin and yield analysis, or an optimizer of your own, use the [C++ library](docs/API.md#repeated-trials).
Load a circuit once and call `circuit.run_with({{"ib", 125e-6}})` to vary a top-level `.param ib` for one trial.
Concurrent trials can use different values on the same circuit.
The result contains the time axis and requested traces in memory, so each trial can skip process startup and CSV files.

If your program manages its own threads, use one `SimulationSession` per thread for
[adaptive margin scans](docs/API.md#margin-scans-on-one-thread). To let Josaic schedule the
trials, [score a population](docs/API.md#scoring-a-population) with `PopulationEvaluator`.
Your scoring function can run each candidate many times, for example to [score its margins](docs/API.md#scoring-margins).
The [optimizer example](examples/optimizer/main.cpp) checks phase, voltage and current timing in the application.

## Use it

```sh
josaic -o result.csv my_circuit.cir        # .csv, .dat or .raw
josaic -V 1 -o result.csv my_circuit.cir   # also show the timestep and the engine that were used
josaic -A -o result.csv my_circuit.cir     # exact delays of transmission lines
josaic -j 4 -o result.csv my_circuit.cir   # four threads, for a long simulation of a large circuit
```

The options are those of `josim-cli`, the program of JoSIM, so in your scripts only the name of the program has
to change. Both can be installed side by side.

Everything else works as in JoSIM 3.1.0: see the [syntax guide](docs/syntax.md) and the
[examples](docs/ex_usage.md). For sweeps, start one process per value, as many at a time as you
have cores; [this helper](docs/sweeps.md) prepares and collects the runs.

## Limits

Josaic takes the same netlists as JoSIM 3.1.0. All circuits in the tables above use the new engine, but some netlists
cannot. The following run with older methods, which were still 1.8 to 5.6 times faster than JoSIM in our tests:

- netlists without `.print`, `.plot` or `.save`, because then every signal is recorded;
- junctions with a gate, with a temperature-dependent critical current, with several harmonics in the
  current–phase relation or with `ICNOISE=`;
- controlled sources, random sources such as `NOISE(…)`, nonlinear inductors and capacitors with `IC=`;
- runs in which more than 200 junctions are above their gap voltage at the same time.

With `-V 1`, a line that starts with `Domains` shows that the new engine ran.

Also keep in mind:

- One simulation uses one core, unless you give it more threads with `-j`.
- AQFP gates with almost no input current decide by a hair. Any small change, such as another
  timestep or another simulator, can flip such a bit. In the 32-bit adder this
  affects about one output bit in ten; [here](docs/accuracy.md#circuits-that-decide-by-a-hair) is how to find them.
- The project is young. If a result looks wrong, compare it with `josaic -r`, which follows
  JoSIM's own method, and [tell us](https://github.com/ZoomingGuy2/Josaic/issues).

## How does it work?

JoSIM solves one large system of equations again at every timestep. Josaic cuts the circuit into
small pieces, about the size of a gate, and solves the linear equations of each piece once, before the
run starts. A timestep then takes a few multiplications of small matrices. Several things keep it fast:

- **Four at a time.** The engine uses the vector instructions of the processor and works on packets of four numbers. Identical
  cells, such as the gates of an adder, are simulated four at a time.
- **Identical cells share their matrices.** Each number is stored once for all of them, so more of the circuit fits into the
  fast memory of the processor.
- **Quiet parts are skipped** until a pulse arrives.
- **Noise is calculated the same way.** The random currents of the junctions and resistors are filtered and added up
  in packets of four, too.
- **Only what you print is recorded.** Output values are put together from the results of a piece only where the netlist
  asks for them.
- **The start is short.** Josaic reads a junction model or a supply once for all equal cells, which matters in
  runs of a fraction of a second.

[Runtime and memory](docs/performance.md#domain-solver) explains the details.

## More

- [Manual](docs/index.md) · [Accuracy](docs/accuracy.md) · [Runtime and memory](docs/performance.md) ·
  [Changelog](CHANGELOG.md)
- For developers: [build and test](docs/DEVELOPMENT.md) · [C++ library](docs/API.md) ·
  [releases](docs/RELEASE_POLICY.md)

## Credits

Josaic is developed by Arda Caliskan at the [SPORT Lab](https://sportlab.usc.edu), University of Southern California.

Johannes Delport wrote JoSIM, under IARPA contract SuperTools (via the U.S. Army Research Office
grant W911NF-17-1-0120). Josaic is a fork of it that is maintained separately and builds on upstream commit
[`febd56f`](https://github.com/JoeyDelp/JoSIM/commit/febd56f6fc97773c14d6ff02267cb6d9c851bbb4). Please report
problems with Josaic [here](https://github.com/ZoomingGuy2/Josaic/issues), not to the
original project.

If you publish results, please cite the JoSIM paper,
[JoSIM — Superconductor SPICE Simulator](https://ieeexplore.ieee.org/document/8633946/), and name the
version of Josaic that you used. You can support the author of JoSIM here:

[!["Buy Me A Coffee"](https://www.buymeacoffee.com/assets/img/custom_images/orange_img.png)](https://www.buymeacoffee.com/joeydelp)
[![Sponsor](https://img.shields.io/static/v1?label=Sponsor&message=%E2%9D%A4&logo=GitHub&color=%23fe8e86)](https://github.com/sponsors/JoeyDelp)

Josaic is free software under the [MIT license](LICENSE). Some components have
[their own licenses](THIRD_PARTY_NOTICES.md).
