# Runtime and memory

Josaic runs the transients of JoSIM 3.1.0 with the same equations, the same timestep
and the same output. This page lists how long that takes and how much memory it needs,
explains [how the new engine works](#domain-solver) and which circuits it covers, and shows how to
[repeat the measurements](#reproducing-a-comparison). How right the results are is the subject of
the [accuracy page](accuracy.md).

## Measured results

Whole runs on one core: start-up, reading the netlist, simulation and CSV file. Both
programs got the same netlist, timestep and print step.

| Circuit | Logic | Junctions | Timestep | Steps | JoSIM 3.1.0 | Josaic | Faster | Memory, JoSIM | Memory, Josaic | Largest difference |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| JTL string | RSFQ | 2,006 | 0.25 ps | 8,000 | 4.57 s | 0.067 s | 68× | 48 MiB | 37 MiB | 1 × 10⁻¹⁶ V |
| Partial-product generator of an 8-bit multiplier | RSFQ | 3,904 | 0.25 ps | 4,000 | 5.62 s | 0.17 s | 32× | 88 MiB | 62 MiB | 1 × 10⁻¹³ V |
| 4-bit Kogge–Stone adder | RSFQ | 2,095 | 0.25 ps | 4,000 | 2.53 s | 0.11 s | 23× | 65 MiB | 50 MiB | 1 × 10⁻¹⁴ V |
| the same with thermal noise at 4.2 K | RSFQ | 2,095 | 0.25 ps | 4,000 | 3.15 s | 0.25 s | 13× | 67 MiB | 54 MiB | identical |
| Multiply–accumulate unit on a multi-chip module | RSFQ | 5,672 | 0.25 ps | 24,000 | 54.4 s | 1.63 s | 33× | 141 MiB | 91 MiB | 1 × 10⁻¹¹ V |
| Multiplexer | PCL | 1,060 | 0.1 ps | 23,450 | 6.79 s | 0.21 s | 33× | 37 MiB | 31 MiB | identical |
| 8-bit Kogge–Stone adder | PCL | 1,105 | 0.02 ps | 658,100 | 189 s | 5.81 s | 32× | 141 MiB | 92 MiB | 1 × 10⁻¹⁰ V |
| 32-bit Kogge–Stone adder, first 1.5 ns | AQFP | 8,908 | 0.03125 ps | 48,000 | 231 s | 7.06 s | 33× | 10.9 GiB | 187 MiB | 2 × 10⁻¹¹ A |

- The baseline is the official Linux x86-64 binary of the
  [JoSIM 3.1.0 release](https://github.com/JoeyDelp/JoSIM/releases/tag/v3.1.0), SHA-256
  `62b3c43fbea1ebb57e3685f52f0124e6d0f7b35901dac1a7a5c3efa2a622a6f8`.
  Josaic is the Linux x86-64 package of version 0.1.0, which has the same engine as version 1.0.0.
- Both packages were built with GCC 8.3.1. To see how much the compiler matters,
  JoSIM 3.1.0 was also built from its source with GCC 16.2.1 for this processor
  (`-O3 -march=native`). It then needs between 9% less (partial-product generator) and 6% more time (multiply–accumulate unit)
  than the official binary, measured on five of the circuits.
- The computer is an Intel Core i9-12900K with Linux. All runs used one performance
  core (logical CPU 2), one after the other. JoSIM and Josaic took turns. A run counted only if all other
  programs together kept less than half a core busy. The table gives medians of five runs of each program,
  three for the multiply–accumulate unit and two for the 8-bit adder. The AQFP adder ran once with JoSIM and
  twice with Josaic; during these two runs other programs used other cores.
- The clock was measured in every run by counting cycles. The median was 2.7 GHz for each
  circuit and program, except for JoSIM with the multiply–accumulate unit: there the processor chose 2.5 GHz in
  two of the three runs, which took 57.7 and 57.8 s. The table gives the third run, at 2.7 GHz.
- Memory is the peak resident memory (`ru_maxrss`).
- The largest difference is taken over all printed values. "Identical" means that both
  output files are the same, byte for byte.

The JTL string, the 4-bit adder and the partial-product generator are in the repository
([`ex_jtl_string.cir`](https://github.com/ZoomingGuy2/Josaic/blob/master/test/ex_jtl_string.cir),
[`ex_ksa4bit.cir`](https://github.com/ZoomingGuy2/Josaic/blob/master/test/ex_ksa4bit.cir) and
[`ex_gen_pp_ipht.cir`](https://github.com/ZoomingGuy2/Josaic/blob/master/test/ex_gen_pp_ipht.cir)).
The other netlists are not public. The complete records of all runs are in
[benchmarks/memory](https://github.com/ZoomingGuy2/Josaic/blob/master/benchmarks/memory/README.md).

**Thermal noise.** The noisy row is the 4-bit adder with `.temp 4.2` and `.neb 1T`. It gains less because
Josaic spends more than half of this run on random numbers, and those take 0.62 s in JoSIM and
0.14 s in Josaic. Josaic draws the same numbers in the same order, so both output files are
identical.

The other [kinds of noise](noise_sources.md) need more random numbers and more arithmetic. In this adder, at a timestep of
0.05 ps and with `.neb 5T`, quantum noise, shot noise and 1/f noise each add 20 to 40% to the time of a run with thermal
noise. With all three it takes about twice as long.

**AQFP.** Stock JoSIM keeps the history of all 7,517 lines for the whole run. For the complete
3.6 ns that takes 26 GiB (an earlier run), more than was free on this computer, so the table
compares the first 1.5 ns. Josaic keeps only what the lines and the requested outputs need:
254 MiB for the complete run, which takes 16.2 s. How far the outputs of the complete runs
agree is described [here](accuracy.md#josaic-and-josim-at-the-same-timestep).

### Junction models

The times above are for the RCSJ model with `RTYPE=0` or `RTYPE=1`. This table shows what the two more advanced models cost:
the [smooth gap](model_limits.md#smooth-gap), `RTYPE=2`, and the [microscopic tunnel junction model](tunnel_junctions.md), `LEVEL=3`.

| Circuit | Noise | `RTYPE=1` | `RTYPE=2` | `LEVEL=3` | `LEVEL=3` against `RTYPE=1` |
|---|---|---:|---:|---:|---:|
| JTL string | none | 0.0722 s | 0.0739 s | 0.134 s | 1.9× |
| Partial-product generator | none | 0.173 s | 0.173 s | 0.284 s | 1.6× |
| 4-bit Kogge–Stone adder | none | 0.109 s | 0.107 s | 0.182 s | 1.7× |
| Multiply–accumulate unit | none | 1.16 s | 1.16 s | 1.55 s | 1.3× |
| JTL string | thermal | 0.265 s | 0.270 s | 0.389 s | 1.5× |
| Partial-product generator | thermal | 0.390 s | 0.394 s | 0.582 s | 1.5× |
| 4-bit Kogge–Stone adder | thermal | 0.201 s | 0.201 s | 0.281 s | 1.4× |
| Multiply–accumulate unit | thermal | 4.02 s | 4.01 s | 5.45 s | 1.4× |
| JTL string | quantum and shot | 0.469 s | 0.466 s | 0.725 s | 1.5× |
| Partial-product generator | quantum and shot | 0.724 s | 0.715 s | 1.66 s | 2.3× |
| 4-bit Kogge–Stone adder | quantum and shot | 0.306 s | 0.305 s | 0.481 s | 1.6× |
| Multiply–accumulate unit | quantum and shot | 7.41 s | 7.36 s | 9.62 s | 1.3× |

- **The smooth gap** costs nothing measurable in these circuits: all times are within 3% of those with `RTYPE=1`.
- **The tunnel junction model** takes 1.3 to 1.9 times as long without noise, and 1.3 to 2.3 times with it. It runs on the fast engine too.
- The timestep is that of the netlist, 0.25 ps. Noise is at 4.2 K, with `.option noise=quantum,shot` for the last four rows. In each circuit
  the printed signals carry the same number of pulses with all three models.
- The original partial-product generator has junctions with `RTYPE=0`, which has no gap. For this table they have a gap of 2.8 mV, IcRN = 1.6 mV and
  a subgap resistance ten times as large as RN.
- **These times come from another computer** than those above, so compare them only with each other: one core of a cloud server with an Intel Xeon
  at 2.3 GHz, with a build by GCC 13.3.0. They are medians of 5 to 15 runs, in turns.

### Windows, macOS and ARM

All packages are built from the same code and contain the same engine. It computes with four numbers at a time:
in one AVX2 register on Intel and AMD processors, in two NEON registers on ARM processors
and Apple Silicon. The packages of this version ran the three public circuits on the computers that GitHub
provides for tests, against the official JoSIM 3.1.0 package for the same system:

| Computer | JTL string | 4-bit adder | Partial products | 4-bit adder, step 0.05 ps | 4-bit adder, noise |
|---|---:|---:|---:|---:|---:|
| Linux, AMD EPYC 7763 | 3.79 s → 0.082 s, **46×** | 2.23 s → 0.13 s, **18×** | 4.82 s → 0.21 s, **23×** | 10.0 s → 0.31 s, **32×** | 3.17 s → 0.27 s, **12×** |
| Linux, ARM Neoverse-N2 | 4.12 s → 0.078 s, **53×** | 2.65 s → 0.15 s, **18×** | 5.45 s → 0.24 s, **23×** | 11.9 s → 0.45 s, **26×** | 3.34 s → 0.34 s, **9.8×** |
| macOS, Apple M1 | 5.26 s → 0.051 s, **103×** | 3.14 s → 0.12 s, **25×** | 7.38 s → 0.15 s, **48×** | 13.7 s → 0.30 s, **45×** | 3.46 s → 0.25 s, **14×** |
| macOS, Intel Core i7-8700B | 5.12 s → 0.095 s, **54×** | 2.92 s → 0.15 s, **20×** | 9.89 s → 0.24 s, **41×** | 14.4 s → 0.36 s, **39×** | 3.87 s → 0.37 s, **10×** |
| Windows, AMD EPYC 7763 | 4.25 s → 0.10 s, **41×** | 2.49 s → 0.15 s, **17×** | 4.54 s → 0.22 s, **21×** | 11.2 s → 0.35 s, **32×** | 3.21 s → 0.36 s, **8.9×** |

Each time is the fastest of seven runs, or of three for JoSIM on Linux and Windows. These are virtual machines, so the numbers are
less exact than those above. The last two columns are the 4-bit adder at a smaller timestep, and with thermal noise.
On these computers the new engine is 3.0 to 13 times faster than the previous one (`-b`). At the timesteps
of the netlists no printed voltage differs from JoSIM by more than 10⁻¹² V.

### Intel and AMD processors without AVX2

There Josaic runs the [block solver](#block-solver) with portable code. To see what that means, the
circuits of the first table were run with a build without the AVX2 parts, on the same computer. Both builds of
Josaic in this table come from GCC 16.2.1:

| Circuit | JoSIM 3.1.0 | Josaic, portable | Faster | Josaic, new engine |
|---|---:|---:|---:|---:|
| JTL string | 4.56 s | 1.00 s | 4.6× | 0.061 s |
| Partial-product generator of an 8-bit multiplier | 5.64 s | 1.23 s | 4.6× | 0.15 s |
| 4-bit Kogge–Stone adder | 2.53 s | 0.55 s | 4.6× | 0.10 s |
| the same with thermal noise at 4.2 K | 3.19 s | 1.22 s | 2.6× | 0.24 s |
| Multiply–accumulate unit on a multi-chip module | 57.7 s | 11.0 s | 4.8× | 1.64 s |
| Multiplexer | 6.79 s | 0.90 s | 7.5× | 0.22 s |

JoSIM ran the multiply–accumulate unit at 2.5 GHz here, everything else ran at 2.7 GHz. The factor of this row is for
equal clocks.

A build with GCC (MinGW) on Windows uses this path on every processor.

### Circuits that the new engine does not take

Some circuits run with other methods. The section on the
[domain solver](#domain-solver) lists them. Examples, measured on the same core (the faster of two runs):

| Run | JoSIM 3.1.0 | Josaic | Faster |
|---|---:|---:|---:|
| 4-bit Kogge–Stone adder with one `noise` source | 2.53 s | 1.49 s | 1.7× |
| … with one controlled source | 2.52 s | 1.49 s | 1.7× |
| … without `.print`, so that every signal is recorded | 13.8 s | 6.15 s | 2.2× |

These times come from a build with GCC 16.2.1. The package takes the same time to within 3 %, and a quarter less in
the last row, because it writes numbers faster.

The block solver is faster if you build Josaic yourself with a recent GCC on Linux, because it then uses
the vectorized sine of the system's math library: the 4-bit adder with `-A` and `-b` took 0.24 s with GCC 16.2.1, and 0.56 s with the package. The packages
are built for older systems, which do not have it.

### Since version 0.0.4

Both versions were compiled with GCC 16.2.1 for this comparison. The packages gain more: that of 0.1.0 for Linux
x86-64 runs the circuits of the first table 5 to 13 times faster than that of 0.0.4.

| Circuit | Steps | 0.0.4 | 0.1.0 | Faster | Peak memory |
|---|---:|---:|---:|---:|---:|
| 2,657-junction testbench with thermal noise and 154 lines | 9,088,000 | 2,479 s | 153 s | 16.2× | 6,563 → 584 MB |
| 112-junction testbench with thermal noise | 2,640,000 | 26.0 s | 1.87 s | 13.9× | 218 → 32 MB |
| JTL string | 8,000 | 0.36 s | 0.06 s | 5.9× | |
| 32-bit AQFP adder, first 500 ps | 16,013 | 10.4 s | 2.46 s | 4.2× | 149 → 172 MB |
| Partial-product generator | 4,000 | 0.54 s | 0.15 s | 3.5× | |
| Multiply–accumulate unit | 24,000 | 4.58 s | 1.57 s | 2.9× | 67 → 90 MB |
| 4-bit Kogge–Stone adder | 4,000 | 0.24 s | 0.10 s | 2.3× | |
| 8-bit Kogge–Stone adder | 658,100 | 13.0 s | 5.93 s | 2.2× | 103 → 98 MB |
| Multiplexer | 23,450 | 0.44 s | 0.22 s | 2.0× | |

Eight copies of the first circuit side by side, one per core, take 3% longer than a
single one; with 0.0.4 it is 22%. Short runs gain less because parsing takes a growing share.
Square meshes of 576 to 10,000 junctions, which have no small separators, gained between
nothing and 1.7×.

## Domain solver

The domain solver is the new engine of version 0.1.0 and the default for phase-mode
circuits. Before the run starts it

1. reduces the network to the branches with a memory (junctions, capacitors,
   resistors and lines) and the inductors between them, in extended precision;
2. cuts it into small domains, with a tree of separators between them;
3. solves the linear equations of each domain in advance. The result is a pair of
   small dense matrices per domain: its phases as a function of the currents of
   its branches and of the phases at its boundary.

It compares four ways of dividing the circuit. The weights 0.8, 1.8, 3.2 and
4.5 control how much the partitioner penalizes large dense matrices. It estimates
the cost per step from the resulting groups, device rows, matrix sizes and
separator equations. When the estimated working set outgrows the cache,
the estimate also charges more for gathering contributions from different
groups. Selection is deterministic. A different partition can change rounding.

For repeated library trials each thread remembers the last successful first
choice. It can skip the other candidates when the connectivity, branch layout,
pattern of equal cells and inductor matrices match. Circuits with microscopic
tunnel junctions always use the full search.

A [simulation session](API.md#margin-scans-on-one-thread) also retains the cut and
the elimination order. If the pair matrices and branch coefficients match exactly,
a source sweep can reuse solved operators. A changed coefficient requires a new
numerical solution. The session checks the sparse row and column pattern against
the current stamps before reuse. The scalar solver can reuse symbolic KLU analysis
for a matching pattern and ordering. Each run initializes its own state and noise.
Keeping buffers and one plan per session trades memory for reduced setup time.
Long transients can spend nearly all their time in the step loop.

A step then evaluates the branches, multiplies, and solves the equations between
the domains, which are a few levels of small dense blocks. Nearly all of this runs
in packets of four doubles. Identical domains, such as the cells of a repeated
subcircuit, share their matrices and are processed four at a time. Such a shared matrix
holds every number once, and loading it copies it to all four lanes. A group of
domains whose phases repeat to within 10⁻¹² radians is skipped until something at
its boundary, or a source, moves again.

The work around the steps is kept small too:

- **Noise.** The random numbers are those of the other solvers, in the same order. Everything after that, the filters and
  the sums over the sources of a branch, runs in packets of four. The sums of a group are formed just before its step,
  while its data are in the cache.
- **Recorded values.** A phase inside a domain is a sum over the currents and boundary values of this domain. Only the
  sums for requested traces are formed, right after the step.
- **Reading the netlist.** In a netlist without parameters, the text of a model or a supply means the same in every
  copy of a subcircuit, so it is read once.

The domain solver covers junctions with a single-harmonic current–phase relation, [microscopic tunnel junctions](tunnel_junctions.md),
linear inductors with any mutual coupling, resistors, capacitors, lossless lines,
independent sources and all kinds of automatic noise: thermal, quantum, shot and 1/f. It needs a 64-bit ARM CPU, or an x86-64 CPU with AVX2 and FMA, a timestep of
at least 1 fs, and explicit traces. Builds with GCC on Windows do not contain it. Controlled or random sources, nonlinear
inductors, capacitors with `IC=`, gate-controlled and temperature-dependent
junctions, and `ICNOISE=` use the solvers described below.
So does a run in which more than 200 junctions are beyond their gap voltage at once. `-V 1` reports the number of domains, the share of them
that was awake, or the reason why the solver was not used. `-b`/`--blocks` turns it
off.

With `-A`/`--accuracy` the delays of lines need not be whole steps. For a delay of more than one step the wave that
arrives is interpolated between two steps, which takes hardly any time. A line shorter than a step connects its two
ends within the step. The solver replaces it by equivalent branches: the inductance of the line between its ends, and its
capacitance at each end, both with exactly the response of the interpolated line. Such lines no longer divide the circuit, so
steps take longer. On one core of a cloud server, compared with rounded delays and with the block solver:

| Circuit | Rounded | Exact (`-A`) | Exact on the block solver (`-A -b`) |
|---|---:|---:|---:|
| 4-bit Kogge–Stone adder, step 0.25 ps, all lines longer than a step | 0.11 s | 0.15 s | 0.21 s |
| 3,488 AQFP gates on one clock line of short segments, step 0.03125 ps, 500 ps | 1.6 s | 5.1 s | 13.5 s |

The second circuit is artificial, with the gates and the segment delays of the 32-bit AQFP adder.

With `-j N`/`--threads N`, N threads share the work of every step. This helps long
simulations of large circuits. The results are the same with any number of
threads. While several threads are not faster than one, as in small circuits or on a
busy computer, only one works. For sweeps, one process per core is better.

## Block solver

The block solver is the engine of the versions up to 0.0.4. With `-b`/`--blocks`, and for
circuits that the domain solver does not cover,
eligible deterministic phase-mode circuits use a direct reduced layout and
independent block execution. The CLI defaults to one worker (`--threads N`
requests additional workers). Device kernels assemble directly in
worker-local solver buffers. Each worker advances complete startup/transient
loops, with no per-timestep thread barrier. Any requested timestep reduction
restarts all blocks on the same finer grid. The CLI’s `-V 1` reports whether this
path was selected and the block/worker counts. See [runtime options](API.md#runtime-options)
for eligibility and single-worker controls.

Worker-local waveform descriptions/cursors and solver buffers add storage
proportional to circuit size. Full source waveforms are not precomputed or
retained unless requested as output traces. The estimate of the histories [below](#memory)
also applies here.

The nodal runtime removes eligible auxiliary equations, including linear
capacitor branch currents, currents in small mutually coupled inductor groups
when the coupled-inductor reduction is active (automatic by default and
forceable with `-c`), grounded zero-ohm resistor constraints, and lossless
transmission-line port currents. It also
eliminates low-degree node phases and reconstructs live
phases after the solve. At runtime, lossless-line waves and voltage-source
phase histories advance locally from solved node phases. On
reduced blocks junction voltages are derived from phase history; blocks that
solve the full system keep the solved junction-voltage state for
stock-matching accuracy. Those auxiliary variables are therefore not
reconstructed on ordinary reduced steps.
Normal runs compile affine maps only for requested variables; full-state
residual checks replay the recorded eliminations numerically. Deterministic
parallel capacitors with identical
terminals are merged before component construction when their labels are not
requested. On each worker, lines with the same delay store outgoing
waves together for each timestep in a bounded buffer. When traces are specified,
the CLI and library store the requested histories. Grounded input phases are
prescribed directly. A scaled sparse LDLᵀ
solver handles eligible symmetric systems. KLU remains available for unsupported
or numerically unsuitable blocks. See [runtime options](API.md#runtime-options).

The solver groups independent sparse rows into AVX2 lanes on supported x86
systems. For long, narrow nodal graphs, it finds small separators from the
matrix connectivity and eliminates the independent interiors before their shared
boundaries. The solver keeps the usual AMD order within each section and retries
with the ordinary ordering if the separator plan fails or cannot pack enough
rows. The separator search uses the largest connected component and leaves
small independent components behind it. Both scalar and SIMD solves combine RHS
projection and diagonal scaling
in solver order. Padded groups pack uneven independent rows, and compact
transform packets drive unrolled AVX2 projection and reconstruction. The
phase-mode runtime also batches junction, shunt, capacitor and voltage-source
updates; steady-state packets omit histories used only for final diagnostics
and flush them during the final steps. It reuses settled bias stamps and shares
phase histories with eligible shunts. Reconstructed outputs are certified by
checking the values that were produced rather than rescanning the complete RHS.
The numbers
in output files are formatted by the program itself, with the same characters as the C++ library
but several times faster; this does not depend on the compiler.

The default build links jemalloc when available. The CLI configures
a 50 ms dirty-page decay and zero muzzy decay, keeping allocation throughput
while returning freed pages promptly instead of retaining them. Configure with
`-DJOSAIC_USE_JEMALLOC=OFF` for the system allocator. Allocation behavior only
changes peak memory; numerical results are unchanged. Input parsing normalizes
whitespace without per-line regular-expression passes, scans `CUS(...)` paths
directly, parses bare numeric literals without the general parameter lookup or
RPN path, constructs components in place, and reserves exact capacity for the
expanded device lists, node/label maps, and compressed matrix storage. Nodal
and affine-expression plans use flat sorted sparse storage.

## Memory

The CLI and library keep only the internal samples that the output file needs,
so a larger print interval reduces the memory of the run as well as the size of
the file. All internal samples of the requested traces are kept by
the general simulation path when the circuit has transmission lines.

If `N` samples are kept, the double arrays need roughly

```math
M=8N(1+U+S)\ \text{bytes},\qquad N\le\lfloor TSTOP/h\rfloor,
```

where `U` is the number of retained matrix-unknown histories and `S` the number
of requested applied-current-source histories. The extra history is time.
A difference trace may require two histories; repeated requests may share one.
With no explicit trace selection, JoSIM retains all matrix unknowns.

For example, 5.1 million samples with one retained unknown need about 81.6 MB
for that unknown and time. Solver state, waveform data and output conversion
need additional memory.

Choose the run duration and requested traces with this storage in mind. A
timestep restart halves the step and increases the sample count. Use `-V 1`
to see the final internal step and number of samples. A smaller timestep should
be chosen to resolve the circuit dynamics, not compensated for by output
sampling alone.

JoSIM reserves storage for the kept samples in advance and avoids storing
unrequested histories. Allocation failures produce an error with the requested
size. An operating-system out-of-memory termination cannot be caught by JoSIM.

### Where the savings come from

- **Lines keep only their delay.** Stock JoSIM stores the voltages and currents at both ends of every
  line for the whole run. Josaic keeps the waves that are still travelling. In the AQFP
  adder with 7,517 lines this is nearly all of the difference.
- **Only printed samples are kept**, as described above.
- **Small component records.** The state of coloured noise and the noise functions of junctions
  and resistors, which few circuits use, are stored separately. The record of a component is 680 bytes
  instead of 1,272. Names of subcircuit nodes are not copied into it.
- **What is no longer needed is released early.** The parsed netlist goes before the matrix is
  built, the generic component records once the solver has its own, the solver before
  the output is formatted, and each history after the last trace that uses it. If a
  timestep has to be halved, the CLI reads the netlist again. The library expands
  the parsed circuit again with the current parameter values.
- **jemalloc** returns freed memory to the system after 50 ms. The build option
  `-DJOSAIC_USE_JEMALLOC=OFF` selects the system allocator; results do not change.

None of this changes the arithmetic or the output. The new engine stores small dense
matrices, so small circuits need somewhat more memory than with the previous one.

### Nonlinear inductors

Nonlinear inductors require additional sparse solves and numerical
factorizations during Newton correction. The cost depends on current excursion,
timestep and matrix sparsity. Source samples and full waveform histories are
not duplicated for each iteration. Constant-L circuits keep the single-solve
path, including when `ALPHA=0` is written explicitly.

## Reproducing a comparison

Run both binaries on the same netlist with the same requested transient and
print settings, and pin each run to the same core. For example, the public
[4-bit Kogge–Stone adder](https://github.com/ZoomingGuy2/Josaic/blob/master/test/ex_ksa4bit.cir) can be run as follows using
absolute paths to the binaries:

```sh
taskset -c 0 "$ORIGINAL_JOSIM" -m -V 1 -o original.csv test/ex_ksa4bit.cir
taskset -c 0 "$JOSAIC" -m -V 1 -o josaic.csv test/ex_ksa4bit.cir
```

Compare matching trace columns at matching timestamps. The
[measurement script](https://github.com/ZoomingGuy2/Josaic/blob/master/benchmarks/memory/README.md)
does all of this, and records the peak memory and the clock of each run.

Use the same seed for stochastic runs supported by both executables. Record
the effective step and output row count when they are available, since release
differences in either can affect runtime and CSV agreement.
