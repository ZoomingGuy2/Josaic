# Syntax Guide

This page lists everything that a netlist can contain. For an example that is explained line by line, see
[First simulation](first_simulation.md).

## Basic Syntax

- **One thing per line.** The first letter says what it is: a letter begins a component, a period (`.`) a command.
- **No title.** The first line is read like every other line.
- **Comments** begin with `*` or `#` and have a line of their own. Text at the end of a line is no comment.
- **Long lines** go on in the next line if that begins with `+`.
- **Capital and small letters** mean the same, except in the names of files.
- **Spaces or tabs** separate the parts of a line. An expression must not contain any, unless it is in braces: `2*RX` or `{2 * RX}`. Named values
  such as `TEMP=4.2` are written without spaces.

A component line has a name, two nodes and a value: `R1 a 0 5`. The name begins with the letter of its kind (`R`, `L`, `C`, `B` and so on), and every name
is used once. Nodes can have any name or number; `0` and `GND` are ground. The period and the vertical bar (`|`) are reserved for
[subcircuits](#subcircuits), so do not use them in names.

Only the exact names `0` and `GND` indicate ground. `GNDREF`, `AGND` and other
names containing those letters are ordinary nodes. Declared subcircuit pins are
bound to their instance connections before physical nodes are classified. A pin
named `GND` can therefore connect to a non-ground node; undeclared ground
references inside the subcircuit still refer to global ground.

Instead of a number you can write a name or an expression, such as `2*RX`. [Parameters](#parameters) explains this.

Words that have no effect, such as `* RX` in `R1 1 0 2 * RX`, are listed in a warning.

Numbers can have an exponent (`2.5e-12`) or a suffix:

| Suffix | Meaning | Engineering Notation Equivalent |
| ------ | ------- | ------------------------------- |
| F      | Femto   | 1E-15                           |
| P      | Pico    | 1E-12                           |
| N      | Nano    | 1E-9                            |
| U      | Micro   | 1E-6                            |
| M      | Milli   | 1E-3                            |
| K      | Kilo    | 1E3                             |
| MEG    | Mega    | 1E6                             |
| X      | Mega    | 1E6                             |
| G      | Giga    | 1E9                             |
| T      | Tera    | 1E12                            |

Units are not needed, because the kind of component implies them, and they can mislead: `5F` is 5 femtofarad, and `4K` is 4000.
Letters after a suffix are ignored, so `2mV` is the same as `2m`.

## Basic Components

Parts in square brackets are optional.

### Resistor

**R**Label&emsp; $N^{+}$ &emsp; $N^{-}$ &emsp;**VALUE**&emsp;[temp=<**TEMP**>]&emsp;[neb=<**FREQ**>]&emsp;[spread=<**SPREAD**>]

The value of a resistor is in Ohms. The word `NFREE` after it, a mark of some layout tools,
is ignored.

`temp=` is the temperature of the [noise](#automatic-noise) of this resistor in kelvin, in place of the global `.temp`. Write
the number without a unit: **K** means a factor of 1000, so 4K would be 4000 kelvin.

`neb=` is the bandwidth of this noise in Hz, in place of the global `.neb`.

### Inductor

**L**Label&emsp; $N^{+}$ &emsp; $N^{-}$ &emsp;**VALUE**&emsp;[**ALPHA=** $a$ ]&emsp;[spread=<**SPREAD**>]

The value of an inductor is in Henry. The word `FCHECK` after it, a mark of some layout tools,
is ignored.

Without `ALPHA`, L is constant. `ALPHA=a` selects differential inductance
`Ld(I)=L0*(1+a*I^2)`, with VALUE supplying L0. L0 must be finite and positive;
a must be finite and non-negative, in A^-2. Both accept scoped parameter
expressions evaluated once. `ALPHA=0` gives the constant-L model. See the
[nonlinear-inductor guide](model_limits.md#nonlinear-inductance) for the flux law,
mutual coupling and examples.

### Capacitor

**C**Label&emsp; $N^{+}$ &emsp; $N^{-}$ &emsp;**VALUE**&emsp;[**IC=** $V_0$ ]&emsp;[spread=<**SPREAD**>]

The value of a capacitor is in Farad.

`IC=` specifies the signed terminal voltage at t=0, in volts. It accepts
parameter expressions and requires `.TRAN ... DST` and positive capacitance.
The initial-voltage path supports RLC/junction circuits, unenergized lines, phase sources and linear controlled sources. See the
[initial-state guide](model_limits.md#capacitor-voltage) for constraints and examples.

### Josephson Junction (JJ)

**B**Label&emsp; $N^{+}$ &emsp; $N^{-}$ &emsp;*<PhaseNode\>*&emsp;**MODEL**&emsp;[spread=<**SPREAD**>]&emsp;[area=<**AREA**\>]&emsp;[ic=<**IC**>]&emsp;[temp=<**TEMP**>]&emsp;[neb=<**FREQ**>]&emsp;[gc=*node*]&emsp;[icnoise=*source*]

A Josephson junction has two electrical terminals. An optional third field is
normally an unused WRspice phase-node placeholder. A model explicitly specifying
`GWIDTH` can instead use it as a gate, or use the explicit `GC=node` field. See
the [gate-controlled junction guide](gate_junctions.md) for unambiguous syntax
and the physical gate-voltage convention.

The Josephson junction requires specification of a model name which can be defined anywhere in the program using the control **.MODEL**.

| Parameter | Meaning |
| --- | --- |
| `area=` | Size, relative to the model: critical current and capacitance are multiplied by it, the resistances divided. The default is 1 |
| `ic=` | The critical current in amperes, instead of `area=`. The rest is scaled in the same way |
| `temp=`, `neb=` | Noise of this junction, as for a resistor |
| `spread=` | [Random deviation](#spread) of this junction. It has to stand before `area=` or `ic=` |
| `gc=` | Node of a [gate](gate_junctions.md) |
| `icnoise=` | [Fluctuations of the critical current](noise_sources.md#critical-current-fluctuations) from a source of your own |

Any other word is taken for the name of the model, so a misspelt parameter gives the message `The specified model is not defined`.

#### Model

This model control has the following syntax

**.MODEL**&emsp;*ModelName*&emsp;*ModelType*([**MODEL PARAMETERS**])

ModelType is **jj** for junctions, or **ptl** for [transmission lines with losses](lossy_lines.md). The default of **jj** is the RCSJ model with the tunable parameters below. `LEVEL=3` selects the [microscopic tunnel junction model](tunnel_junctions.md), which reads some of them differently and has two of its own, `SMF` and `NTERMS`.

| Parameter       | Range                 | Default         | Description                                                  |
| --------------- | --------------------- | --------------- | ------------------------------------------------------------ |
| LEVEL           | 1, 3                  | 1               | 1: RCSJ model, 3: [microscopic tunnel junction model](tunnel_junctions.md) |
| RTYPE           | 0, 1, 2               | 1               | Quasiparticle current: 0 constant RN, 1 three straight lines, 2 [smooth gap](model_limits.md#smooth-gap) |
| VG or VGAP      | $-\infty$, $\infty$   | 2.8E-3          | Junction gap voltage                                         |
| IC or ICRIT     | $-\infty$, $\infty$   | 1E-3            | Junction critical current                                    |
| RN              | 0, $\infty$           | 5               | Junction normal resistance                                   |
| BETA_C          | $0 \lt \beta_c \lt \infty$ | unset           | Dimensionless nominal damping; calculates RN for `RTYPE=0`    |
| R0              | 0, $\infty$           | 30              | Junction subgap resistance                                   |
| C or CAP        | $0 \le C \lt \infty$   | 2.5E-12         | Junction capacitance                                         |
| T               | $0 \le T \lt T_C$      | 4.2             | Temperature-dependent CPR temperature in K                    |
| TC              | 0, $\infty$           | 9.1             | Critical temperature of superconducting material             |
| DELV            | 0, $\infty$           | 0.1E-3          | Transitional voltage from subgap to normal                   |
| D               | 0.0, 1                | 0.0             | Point of contact transparency affecting current phase relationship |
| ICFCT or ICFACT | 0, 1                  | $\frac{\pi}{4}$ | Ratio of critical current to quasiparticle step height       |
| PHI             | 0, $2\pi$             | 0               | Allows phi-junction capability such as the $\pi$-junction.   |
| CPR             | { $-\infty$, $\infty$ } | {1}             | Sets the Current Phase Relationship harmonic amplitudes.     |
| GWIDTH          | $0 \lt GWIDTH \lt \infty$ | 0.1E-3          | Gate voltage for complete suppression; enable with `GC=node` or explicit third-field gate syntax |
| KF              | $0 \le KF \lt \infty$   | $2\cdot10^{-12}\cdot100\thinspace \mu\mathrm{A}/I_c$ | [1/f noise](noise_sources.md#1f-noise) of the critical current: $S_{I_c}/I_c^2$ at 1 Hz and 4.2 K, in 1/Hz, for AREA=1. Used with `.option noise=1/f` |

The `.model` line belongs to its containing subcircuit. Separate subcircuits can
use the same model name. Lookup checks the current instance, its containing
instances, then globals. A missing model is an error; it does not select a
default model.

For `RTYPE=0`, `BETA_C=` calculates the constant resistance RN from the
Stewart–McCumber parameter, Ic and C. Ic and C must be positive. Do not also
specify RN or enable temperature-dependent model parameters `T`, `TC` or `D`.
See the [damping guide](model_limits.md#beta-c) for the equation and example.

All values must be finite. RN/R0/DELV/ICFCT/TC are strictly positive; D is in
[0,1]. Temperature-dependent models require positive Ic; ordinary sinusoidal
models retain signed/zero Ic support. D=1 uses its finite positive-temperature
limit, while the zero-temperature cusp is singular. See
[model domains](model_limits.md#model-domains) for the checked boundaries.

The **AREA** and **IC** parameters act as modifiers to the model parameters. **AREA** is a critical current multiplier, where if **IC** is specified it replaces the **AREA** value by $AREA=\frac{IC_{jj}}{IC_{model}}$. 

By setting the **PHI** parameter of the model, the phase value is persistantly subtracted from the phase ($\phi$) in the $\sin(\phi)$ part of the JJ current. This allows elements such as the $\pi$-junction to be modeled. 

The **CPR** parameter alters each individual harmonic of the junction supercurrent. It can either be a singular value or an array of *n* values encapsulated with curly braces. i.e *CPR={0.9, 0.1}* to set the current phase relationship to the following $I = I_C(0.9\sin(\phi) + 0.1\sin(2\phi))$. 

### Transmission Line

**T**Label&emsp; $N_{1}^{+}$ &emsp; $N_{1}^{-}$ &emsp; $N_{2}^{+}$ &emsp; $N_{2}^{-}$ &emsp;[**MODEL**]&emsp;**TD=VALUE**&emsp;**Z0=VALUE**&emsp;[temp=<**TEMP**>]&emsp;[neb=<**FREQ**>]

**TD** is the time delay in seconds.

**Z0** is the impedance in Ohms.

Both are required and must be above zero.

**MODEL** is the name of a `.model` of type `ptl`, which gives the line [losses](lossy_lines.md): `.model nbline ptl(tand=1.2m, vg=2.8m)`.
Without it the line is ideal. `temp=` and `neb=` are the noise of these losses, as for a resistor.

The delay of an ideal line is rounded to a whole number of timesteps, at least one. A warning appears if that
makes some lines more than 10% too long or too short and the errors of these lines add up to more than
0.1 ps and more than one timestep. A smaller timestep helps, or the option `-A`, which uses
the exact delays. See [how much this matters](accuracy.md#transmission-lines).

### Mutual Inductance

**K**Label&emsp; $L_{1}$ &emsp; $L_{2}$ &emsp;**VALUE**

The value is the coupling factor *k*, from -1 to 1, and the mutual inductance is $M=k\sqrt{L_1L_2}$. A negative value turns the direction around.
An inductor inside a copy of a subcircuit is `L1|X1` here, with a bar and not with a dot.

The fast solver needs some leakage: at 1 or -1, to within 5·10⁻¹⁰, the slower solver of `-b` takes over.

## Sources

### Independent Sources

The current of a current source flows from the first node through the source to the second. So `I1 0 a 100u` feeds node `a`.

#### Voltage Source

**V**Label&emsp; $N^{+}$ &emsp; $N^{-}$ &emsp;**SOURCETYPE**

#### Current Source

**I**Label&emsp; $N^{+}$ &emsp; $N^{-}$ &emsp;**SOURCETYPE**

#### Phase Source

**P**Label&emsp; $N^{+}$ &emsp; $N^{-}$ &emsp;**SOURCETYPE**

### Dependent Sources

#### Current controlled current source

**F**Label&emsp; $N^{+}$ &emsp; $N^{-}$ &emsp; $N^{+}$ Control&emsp; $N^{-}$ Control&emsp;**CURRENT GAIN**

#### Current controlled voltage source

**H**Label&emsp; $N^{+}$ &emsp; $N^{-}$ &emsp; $N^{+}$ Control&emsp; $N^{-}$ Control&emsp;**TRANSRESISTANCE IN OHMS**

#### Voltage controlled current source

**G**Label&emsp; $N^{+}$ &emsp; $N^{-}$ &emsp; $N^{+}$ Control&emsp; $N^{-}$ Control&emsp;**TRANSCONDUCTANCE IN MHOS**

#### Voltage controlled voltage source

**E**Label&emsp; $N^{+}$ &emsp; $N^{-}$ &emsp; $N^{+}$ Control&emsp; $N^{-}$ Control&emsp;**VOLTAGE GAIN**

### Source Types

#### Piece Wise Linear (PWL)

**pwl(0**&emsp;**0**&emsp; $T_{1}$ &emsp; $A_{1}$ &emsp;...&emsp; $T_{n}$ &emsp; $A_{n}$ **)**

This source linearly interpolates amplitude values for every time point in the simulation between the specified amplitudes.

Times must be finite and nonnegative, and must not decrease; amplitudes must be
finite. The same time twice is a jump, from that time on the later amplitude
holds: `pwl(0 0 10p 0 10p 1m)`. The first amplitude can be nonzero. If the first time is positive,
Josaic prepends time zero with that same amplitude and reports a warning.
Negative first times are rejected. The final amplitude is held after the last
point. PWL returns zero before time zero during startup; PWS holds its first
amplitude before the first point.

#### Pulse

**pulse(** $A_{1}$ &emsp; $A_{2}$ &emsp;[ $T_{D}$ &emsp;[ $T_{R}$ &emsp;[ $T_{F}$ &emsp;[*PW*&emsp;[*PER*]]]]] **)**

This source generates a pulse between two amplitudes ($A_{1}$ and $A_{2}$), starts after $T_{D}$ and has a rise and fall time ($T_{R}$ & $T_{F}$), which default to the transient simulation step size.

*PW* and *PER* refer to the pulse width and the period respectively. These values default to the transient simulation stop time when not specified.

Amplitudes must be finite. Delay, rise time, fall time and width must be finite
and nonnegative; the period must be finite and strictly positive. Zero rise/fall
times give instantaneous edges. Zero width gives a triangular pulse when the
edges are nonzero. At each period boundary, the waveform restarts from its rise.
At most seven arguments are accepted. Resolve pulse edges and the period with
the internal timestep; a finite sampled value does not establish adequate sampling.

#### Sinusoidal

**sin(** $A_{O}$ &emsp; $A$ &emsp;[ $f$ &emsp;[ $T_{D}$ &emsp;[ $\theta$ &emsp;[ $\phi$ &emsp;[ $N_{C}$ ]]]]] **)**

A source that generates a (optionally damped) sinusoidal signal with DC offset $A_{O}$ and amplitude $A$ at frequency $f$ (Hz). If omitted, $f$ defaults to $\frac{1}{T_{STOP}}$.

$T_{D}$ is a start delay: for $t \lt T_{D}$ the output is held at $A_{O}$.

$\theta$ is an exponential damping factor (units $s^{-1}$). When $\theta=0$, no damping is applied.

$\phi$ is supplied in degrees and converted internally by
$\phi=\phi_{\deg}\pi/180$.

If $N_{C}$ is provided and $N_{C} \gt 0$, the sinusoid runs for that many cycles and then stops, returning to the offset $A_{O}$ for all subsequent times.

The function generates a data point for each step in the transient simulation based on the following piecewise definition (let $\tau=t-T_{D}$):

```math
f(t)=
\begin{cases}
A_{O}, & t < T_{D}\\[4pt]
A_{O} + A\,e^{-\theta \tau}\,\sin\!\big(2\pi f\,\tau + \phi\big), &
T_{D} \le t < T_{D}+\dfrac{N_{C}}{f}\quad(\text{when }N_{C}>0)\\[10pt]
A_{O}, & t \ge T_{D}+\dfrac{N_{C}}{f}\quad(\text{when }N_{C}>0)\\[6pt]
A_{O} + A\,e^{-\theta \tau}\,\sin\!\big(2\pi f\,\tau + \phi\big), &
t \ge T_{D}\quad(\text{when }N_{C}\le 0\ \text{or omitted})
\end{cases}
```

Notes:

- If $N_{C}$ is omitted (or $\le 0$), the sinusoid continues for the full simulation duration.
- If $N_{C} \gt 0$, $f$ must be positive to define the stop time.
- `SIN` and `SINE` are aliases. Positive fractional cycle counts specify the
  corresponding fraction of a period. At the stop time output returns to the
  offset, including when a nonzero phase makes that return discontinuous.
- For `SINE(0 315u 4g 20p 0 0 4)`, the stop is 1020 ps.

#### Custom Waveform

**cus(** *wavefile*&emsp; $T_S$ &emsp;[*SF*&emsp;*IM*&emsp; $T_D$ &emsp;*PER*] **)**

The file contains one line of finite, space-separated amplitude samples. Relative
paths use the input netlist's directory, or the current directory for a bare
filename or standard input. Samples are multiplied by *SF* (default 1).

Sample $k$ occurs at $T_D+kT_S$. $T_S$ must be finite and positive; it is not
stretched when the simulation uses a coarser step. Choose a simulation step small
enough to resolve the input waveform. Before $T_D$ (default 0), the output is zero.

*IM* selects a hold (0), linear interpolation (1, default), or a natural cubic
spline (2, requiring at least three samples). Linear and cubic methods pass
through the stored samples. The last sample is held for one final interval.
For $N$ samples the duration is $NT_S$: at its end the waveform returns to zero,
or repeats from its first sample when *PER*=1. Repetition is measured from $T_D$;
it does not enforce derivative continuity at a period boundary. *PER* must be 0
(default) or 1, and $T_D$ must be finite and non-negative.

#### DC

*dc*&emsp; $A$

A constant source. The word `dc` can be left out: `I1 0 a 100u`.
The source is already on when the [start-up](#start-up) begins. To switch a bias current on softly, use `pwl(0 0 5p 100u)`.

Lines for other SPICE programs often contain more than one definition. In `DC 0 SIN(0 1m 5G)` the waveform counts,
and `AC 1` after a value or a waveform has no effect.

#### Noise

**noise(** $A$ &emsp; $T_{D}$ &emsp; $T_{STEP}$ **)**

The source is zero before $T_D$. $A$ is a one-sided amplitude spectral density
in A/sqrt(Hz) or V/sqrt(Hz). $T_{STEP}$ is the Gaussian update interval, limited
to at least the internal simulation timestep. If omitted, it is $1/(3NEB)$
before that floor. The independent values at update points are

$f(t) = A\frac{GRAND()}{\sqrt{2T_{STEP}}}$

$GRAND()$ is a unit-variance Gaussian sample. Values between update points are
linearly interpolated, giving time-averaged variance $A^2/(3T_{STEP})$ and a
smooth spectral rolloff. Grid-point variance differs. See the
[noise guide](noise_sources.md) for sampling and bandwidth conventions.

The same page describes two more sources, `PNOISE(...)` for [noise with a power law](noise_sources.md#power-law-noise) such as 1/f, and
`FNOISE(...)` for [flux noise](noise_sources.md#flux-noise).

#### Exponential

**exp(** $A_{1}$ &emsp; $A_{2}$ &emsp; $T_{D1}$ &emsp; $\tau_{1}$ &emsp; $T_{D2}$ &emsp; $\tau_{2}$ **)**


| Parameter  | Default           |
| ---------- | ----------------- |
| $T_{D1}$   | 0.0               |
| $T_{D2}$   | $T_{STEP}$        |
| $\tau_{1}$ | $T_{STEP}$ |
| $\tau_{2}$ | $T_{STEP}$        |

The omitted delay/constant defaults above are independent. In particular, TD2
remains TSTEP when TD1 is supplied. Specify both delays and positive time
constants explicitly when preparing a delayed rise/fall waveform.

Returns different values for the 3 different time segments.

For $t \lt T_{D1}$:

$f(t)=A_{1}$ 

For $T_{D1}\le t \lt T_{D2}$:

$f(t) = A_{1}+(A_{2}-A_{1})(1-e^{-\frac{t - T_{D1}}{\tau_{1}}})$

For $T_{D2} \le t$:

$f(t) = A_{1}+(A_{2}-A_{1})(1-e^{-\frac{t - T_{D1}}{\tau_{1}}})+(A_{1}-A_{2})(1-e^{-\frac{t - T_{D2}}{\tau_{2}}})$

#### Piecewise Sinusoidal (PWS)

**pws(** $T_{0}$ &emsp; $V_{0}$ &emsp; $T_{1}$ &emsp; $V_{1}$ &emsp;...&emsp; $T_{N}$ &emsp; $V_{N}$ **)**

A source that generates a smooth, sinusoidally-interpolated waveform through a series of user-defined time/value points, similar to **pwl(...)** but using a sinusoidal spline between each adjacent pair of points instead of linear interpolation.

Each point is specified as a time/value pair $(T_i, V_i)$. Time values must not decrease. The same time twice is a jump to the later value.

- For $t \lt T_0$, the output is held at $V_0$.
- For $t \ge T_N$, the output is held at $V_N$.
- For $T_i \le t \lt T_{i+1}$, the output transitions smoothly from $V_i$ to $V_{i+1}$ using a half-cosine (sinusoidal easing) segment.

Let $u=\dfrac{t-T_i}{T_{i+1}-T_i}$ for the segment $i$, where $0 \le u \lt 1$. The output is:

```math
f(t)=V_i + (V_{i+1}-V_i)\,\frac{1-\cos(\pi u)}{2},
\qquad T_i \le t < T_{i+1}
```

This interpolation is continuous and has zero slope at each specified point, producing smooth joins at breakpoints.

Notes:

- The final value is held constant after the last timestep $T_N$.
- Duplicate or non-increasing time values are invalid and may result in errors.


## Control Commands

Commands begin with a period. These exist:

| Command | Purpose |
| --- | --- |
| [`.tran`](#transient-analysis) | Timestep and length of the simulation. Every netlist needs it |
| [`.print`, `.plot`, `.save`](#output), [`.file`](#file) | What to record, and where to |
| [`.model`](#model) | A kind of junction |
| [`.param`](#parameters) | A name for a value |
| [`.subckt` … `.ends`](#subcircuits), [`.include`](#include) | Parts that are used several times, and other files |
| [`.temp`, `.neb`, `.option noise=`](#automatic-noise) | Noise |
| [`.spread`](#spread), [`.option seed=`](#reproducibility) | Random deviations, and the seed of all random numbers |
| [`.iv`](#iv-curve) | I-V curve of a junction model |
| [`.control` … `.endc`](#control-block) | Commands without the period |
| `.end` | The end of the netlist. What follows is ignored |

Any other command is an error.

### Transient Analysis

**.tran**&emsp; $T_{STEP}$ &emsp; $T_{STOP}$ &emsp;[ $P_{START}$ &emsp;[ $P_{STEP}$ &emsp;[ $P_{WINDOW}$ ]]]&emsp;[DST]

For example, `.tran 0.05p 1n 100p 1p` calculates 1 ns in steps of 0.05 ps and prints a value every 1 ps, starting at 100 ps.

For effective step $h$, Josaic computes $N=\lfloor T_{STOP}/h\rfloor$ samples at
$t_k=kh$, $k=0,\ldots,N-1$. The stop time itself is not an extra sample. Step
and stop time must be finite and positive, with at least one supported sample.

$P_{START}$ selects the first output sample on or after that time. It must not
exceed the last computed sample. $P_{STEP}$ is the print interval. If it is
smaller than the requested simulation step, the CLI reduces the initial step
to match it. Keep both settings fixed when comparing numerical or noise runs.

If $P_{WINDOW}$ is specified and not 0, a Hanning FIR filter with a window width of $P_{WINDOW}$ seconds is applied to the output data before decimating as a post-processing step. This can be used to low-pass filter the output to prevent aliasing when decimating with $P_{STEP}$, e. g. to create an IV curve of the whole circuit.

Print targets are $P_{START}+nP_{STEP}$, selecting the first available internal
sample at or after each target. A few floating-point ulps at an exact grid tie
are treated as equal. Integer step ratios therefore retain a uniform print
grid without accumulated rounding jitter. A fractional ratio generally selects
nonuniform internal samples; use the recorded timestamps for such data.
Verbose mode (`-V 1` or higher) reports the effective internal timestep and
computed sample count after any full-run timestep reduction.

The FIR window must be finite and non-negative; widths longer than the run are
clamped to its duration. An output window containing no computed samples is
an error, including when $P_{START} \lt T_{STOP}$ but lies after the last grid point.

#### Start-up

Josaic does not calculate an operating point. Every run begins with all voltages, currents and phases at zero, some time before $t=0$, so that the circuit can settle
until the output begins. The start-up has 1000 timesteps, or fewer if the timestep is larger than 0.1 ps: 320 steps at 0.25 ps, 80 at 0.5 ps and 20 at 1 ps.
At a step of 0.05 ps this is 50 ps.

In this time constant sources are on, `pwl` sources are zero, and `pws`, `pulse` and `sin` have their first value. If your circuit needs longer to
settle, for example because of a large inductor in a bias line, begin the output later with $P_{START}$.

`DST` at the end of the line switches the start-up off: the run then begins at $t=0$ with everything at zero. The word `UIC` of other programs is accepted and has no
effect.

### Subcircuits

A subcircuit is a part that can be used several times. Names inside it belong to it alone, so they can be the same as elsewhere.

Subcircuits have the following wrapping control syntax

**.subckt**&emsp;*SubcktName*&emsp;*IO Nodes*

...

**.ends**

The *SubcktName* specifies the name of the subcircuit and *IO Nodes* specify the which nodes within the subcircuit connects to outside.

A subcircuit can be used in the main netlist or another subcircuit (nesting) using the following syntax

**X**Label&emsp;*SubcktName*&emsp;*IO Nodes*&emsp;(JSIM mode)

**X**Label&emsp;*IO Nodes*&emsp;*SubcktName*&emsp;(WRspice (normal SPICE) mode)

Named parameters can be supplied on each instance, with optional defaults in
its `.subckt` header. `PARAMS:` is optional. Spaces around `=` and expressions
in braces are accepted.

```cir
.param BASE=10
X1 CELL A 0 RES={BASE*2}
X2 B 0 CELL RES=5
I1 0 A 1
I2 0 B 1
.subckt CELL IN RET PARAMS: RES=10 SCALE=2
.param TOTAL=RES*SCALE
R1 IN RET TOTAL
.ends
```

The two resistances are 40 ohm and 10 ohm. An instance override is evaluated in
the caller's environment before binding the child; `RES={RES*2}` uses the
caller's `RES`. Other assignments on the same instance are not visible while
its override expressions are evaluated. The child's defaults and local `.param`
expressions then resolve using the bound values. Lookup proceeds from that
instance through its containing instances to global parameters. Local names
shadow inherited names; each instance remains independent. Undefined names and
parameter dependency cycles fail with a parsing diagnostic.

An override can introduce a local name without a header default, as in
`X1 CELL A 0 RES=10` with `R1 IN RET RES` in `CELL`. Prefer explicit defaults
when a reusable circuit has a useful default value. Numeric local definitions
are evaluated when instantiated or requested by a model IV command. Structural
subcircuit cycles and unknown child types are rejected even in unused definitions.

Legacy **component-label** overrides also remain available: `X1 CELL A 0 R1=5`
replaces the value of resistor `R1`. A nested label uses inside-to-outside order,
such as `R1|XCH=5`. This applies to R/L/C/K values, E/F/G/H gains, T delay, and
an existing B `AREA=` or `IC=` assignment. An explicitly declared parameter of
the same name takes precedence over this legacy shortcut. Duplicate assignments
on one header or instance are errors; a later separate `.param` declaration
replaces an earlier expression with a warning.

Local JJ models are evaluated separately for each instance. Model lookup checks
that instance, then containing instances, then globals. A local model always
shadows a global model of the same name. Parameter values are never substituted
into node names, filenames or model identifiers.

### Automatic noise

Every resistor and every junction can get noise of its own. The [noise guide](noise_sources.md) explains
the kinds of noise, which of them a circuit needs, and how to choose bandwidth and timestep.

**.temp**&emsp;*Temperature in Kelvin*

Switches thermal noise on. Write the number without a unit.

**.option noise=***Kind*[,*Kind*...]

Adds other kinds of noise: `quantum`, `shot` and `1/f` (or `flicker`), or `all` for all three. `thermal` is
always included. This has no effect without a temperature.

**.neb**&emsp;*Bandwidth in Hertz*

The default bandwidth is 1 THz, and 5 THz with quantum noise.

`TEMP=` and `NEB=` of a resistor or junction override these values. `TEMP=0` switches off all noise of that
component. The temperature must be finite and not negative, the bandwidth finite and positive.

### Spread

`.spread` gives the parts of a circuit random deviations, as in a real process. Each part gets one value at the beginning of the run and keeps it. The values
have a normal distribution around the nominal one, and **the number is three standard deviations**: `.spread 0.12` means a standard deviation of 4%. About
3 values in 1000 are further away than 12%.

**.spread**&emsp;*Number*&emsp;*[L=number]*&emsp;*[B=number]*&emsp;*[C=number]*&emsp;*[R=number]*

`L=`, `B=`, `C=` and `R=` are separate numbers for inductors, junctions, capacitors and resistors. `spread=` on a component counts more than these, and these count more
than the first number. For example, all junctions vary by 2% and all inductors by 5% (standard deviations), and nothing else varies, with

```text
.spread B=0.06 L=0.15
```

For a junction, the critical current varies, and with it the capacitance and the resistances. The deviation applies to `area=` or `ic=`, or to the default
area of 1 if the line has neither. A number of exactly 1 means no deviation.

Version 1.0.0 is stricter: there a junction needs `area=` or `ic=` to have a deviation at all, and `spread=` has to stand before them.

The guide [Margins and yield](guide_margins.md) uses this to count working chips.

### Reproducibility

Noise and random deviations come from one seed. The same seed gives the same run again, exactly:

```text
.option seed=42
```

The seed is a whole number. Without this line, or with `seed=auto`, every run draws other numbers. `-V 1` shows the seed that a run has used, as `RNG seed`.

### IV Curve

This command calculates the I-V curve of a junction model. The guide about [I-V curves](guide_iv_squid.md) has an example.

**.iv**&emsp;*modelname*&emsp;*max_current*&emsp;*filepath*&emsp;[STEP=*current*]&emsp;[GTJJ=*voltage*]&emsp;[TSTEP=*time*]&emsp;[TSTOP=*time*]&emsp;[TSTART=*time*]

The file gets two columns, the mean voltage `V` and the current `I`. The current goes from 0 to *max_current* and back, and then the same with the other sign. The file is written to the
folder of the netlist. The netlist also needs a circuit and a `.tran` line.

Subcircuit models can be output using `.` or `|` between the model name and
subcircuit **definition name**, for example `.iv JM.CELL 350u iv.csv STEP=175u`.
This evaluates the definition's default parameters with global fallback. It
uses no particular instance's overrides or caller environment; missing required
defaults are errors. This command draws a model IV curve, rather than sweeping
an arbitrary connected circuit.

`STEP` (alias `ISTEP`) is the positive current increment, default 2.5 µA.
`GTJJ` supplies a physical gate voltage. `TSTEP` selects the initial internal
step (default 0.05 ps), `TSTOP` the duration (default 500 ps), and `TSTART` the
averaging start (default half the selected duration). Timing values use seconds
and engineering suffixes. Require `TSTEP > 0` and `TSTOP > TSTART >= 50 ps`,
with at least two actual averaging samples. Every point starts with fresh device
histories and its specified 0/10/50 ps bias ramp. The mean uses unfiltered internal
samples from `TSTART`; retries may reduce the step. `-V 1` reports the effective
grid. These finite transients require model-specific settling and convergence
checks; see [model IV versus circuit sweeps](sweeps.md#circuit-iv-versus-model-iv).

### Output

**.print**, **.plot** and **.save** all do the same: they say what is recorded. One line can have several requests:

```text
.print V(1) V(a,b) P(B1) I(L3) V(B1.X2)
```

| Request | What you get |
| --- | --- |
| `V(a)`, `V(a,b)` | Voltage of node `a`, or between the nodes `a` and `b` |
| `P(a)`, `P(a,b)` | Phase of a node, or the difference of two phases, in radians |
| `V(B1)`, `P(B1)` | Voltage across or phase of a component |
| `I(L3)` or `C(L3)` | Current through a component |

- **No spaces inside a request:** `V(a,b)` and not `V(a, b)`.
- If a component and a node have the same name, `V(…)` and `P(…)` mean the component.
- Without any of these lines, every signal is recorded, on [a slower engine](not_supported.md#what-runs-on-a-slower-engine).

Netlists for other programs often have other spellings, which work too: `DEVV B1`, `DEVI B1` and `PHASE B1` (or `DEVP B1`) for a component, `NODEV a b` and `NODEP a b` for nodes, `@B1[v]`, `@B1[c]` and
`@B1[p]`, and `B1#branch` for a current. The word `tran` after `.print` is ignored.

**Inside a subcircuit,** add a period or a vertical bar and the name of the copy. 

i.e. **.print** v(14.X01) p(B01.X02)

For nested subcircuits the path goes from the inside to the outside, as in `V(B1.X3.X1)`. 

Declared pin aliases are supported as well as internal nodes and components.
For example, `V(IN.X1)` addresses pin `IN` of instance `X1`, and
`V(IN.X2.X1)` addresses its nested instance `X2`. Ground pins produce a zero
trace when connected to ground. `V(0,N)` is the negative of `V(N)`.

Unknown devices, nodes, aliases and malformed output requests are errors.
Requested traces are never silently discarded. `C(R1)` is an alias for
`I(R1)`. Device differences such as `V(R1,R3)`, `P(B1,B2)` and `I(R1,R3)`
subtract the two physical traces after applying the same output sampling/filter.
General arithmetic expressions over output vectors remain unsupported.

If you do not know a name, `-V 3` shows the whole circuit with all subcircuits expanded. 

### File

Multi-file output can be achieved by separating output commands with the following command:

**.file**&emsp;*filepath*

This indicates that every output request that follows this command needs to be stored in the file specified by *filepath*. 

I.e. 

```
.file output1.csv
.print p(B1) p(B2) p(B3)
.file output2.dat
.plot i(L01) i(L02) i(L03)
.file output3
.save v(1) v(2) v(3)
```

This will create 3 output files. The first will be a CSV file containing only the phase outputs. The second file will be a space separated file containing only the currents. Lastly, the third file will be in a SPICE RAW format and contain only the voltages.

The use of this command does not affect the command line option request to output a file. The command line output option, if requested, will output an additional file which contains all of the output requests (phase, current and voltage).

### Parameters

A parameter gives a value a name:

**.param** &emsp;*VarName*=*Expression*

One line can have several, such as `.param IB=175u SCALE=1.1`. The name can stand wherever a value can, also in expressions: `IB*SCALE`. Parameters can use other
parameters, in any order. A name that is not defined is an error.

Numeric literals support decimal/scientific notation (`1E-3`, `1e-3`, `1.E-3`)
and case-insensitive SPICE engineering suffixes. `M` or `m` means milli;
`MEG` means mega. The remaining suffixes are `T`, `G`, `K`, `U`, `N`, `P` and
`F`. ASCII unit labels may follow a suffix, such as `2mV`.

Expressions support `+`, `-`, `*`, `/`, `^`, matching `()`, `[]` or `{}`,
unary signs, and the functions and constants below. Exponentiation is right
associative and precedes a leading unary sign: `2^3^2` is 512, `-2^2` is -4,
and `2^-3` is 0.125. Function calls bind before a following power. `LOG` is the
natural logarithm and `LOG10` is base ten. Evaluated expressions must produce
finite real values; missing operands, invalid function arguments and mismatched
brackets produce parsing errors.

| Names | Meaning |
|---|---|
| `SIN` `COS` `TAN` `ASIN` `ACOS` `ATAN` | Trigonometric functions, with angles in radians |
| `SINH` `COSH` `TANH` `ASINH` `ACOSH` `ATANH` | Hyperbolic functions |
| `EXP` `LOG` `LOG10` `SQRT` `CBRT` | Exponential function, logarithms, square root and cube root |
| `PI` | 3.14159… |
| `PHI_ZERO` | Magnetic flux quantum, 2.0678 × 10⁻¹⁵ Wb |
| `SIGMA` | The flux quantum divided by 2π, 3.2911 × 10⁻¹⁶ Wb |
| `EV`, `HBAR`, `BOLTZMANN` | Elementary charge, reduced Planck constant and Boltzmann constant, in SI units |
| `C`, `MU0`, `EPS0` | Speed of light, magnetic and electric constant, in SI units |

For example, `.param LQ=PHI_ZERO/(2*PI*IC0)` is the inductance for which 2π·L·I<sub>c</sub>/Φ<sub>0</sub> is 1. A parameter of your
own with one of these names takes its place.

Parameter expressions resolve local names first and then global names for every
operand. Undefined names and dependency cycles fail with a diagnostic. Component
and source parsers that accept parameter expressions use the same evaluator;
an expression on a component line must not contain spaces: `R1 a 0 2 * RX` is a resistor of 2 ohm.

### Control Block

Between `.control` and `.endc` the commands are written without their period. This only exists so that netlists of other programs can be read more
easily: the commands are those of this page, and `run` and other commands of a script language are errors.

### Include

**.include** *file*

Reads another file at this place, for example with models or subcircuits. The path counts from the folder of the file that contains this line.

### Standard Input

With `-i` Josaic reads the netlist from its standard input, up to the line `.end` or the end of the input. Scripts can use this to start a simulation without a file.

## Constants

These names stand for constants, in every expression:

| Constant  | Symbol                                       | Value                   |
| --------- | -------------------------------------------- | ----------------------- |
| PI        | $\pi$                                        | 3.141592653589793238463 |
| PHI_ZERO  | $\Phi_{0}$                                   | 2.067833831170082E-15   |
| BOLTZMANN | $k_{B}$                                      | 1.38064852E-23          |
| EV        | $e$                                          | 1.6021766208E-19        |
| HBAR      | $\bar{h}$                                    | 1.0545718001391127E-34  |
| C         | $c$                                          | 299792458               |
| MU0       | $\mu_{0}$                                    | 12.566370614E-7         |
| EPS0      | $\epsilon_{0}$                               | 8.854187817E-12         |
| SIGMA     | $\sigma$ (short for $\frac{\Phi_{0}}{2\pi}$) | 3.291059757E-16         |

## Further reading

- I. Salameh, E. G. Friedman and S. Kvatinsky, "Superconductive Logic Using 2ϕ—Josephson Junctions With Half Flux Quantum Pulses," in *IEEE Transactions on Circuits and Systems II: Express Briefs*, vol. 69, no. 5, pp. 2533-2537, May 2022, doi: 10.1109/TCSII.2022.3162723.
-S. V. Bakurskiy et al., "Current-phase relations in SIsFS junctions in the vicinity of $0-\pi$ Transition", *Phys. Rev. B Condens. Matter*, vol. 95, pp. 94522-94528, Mar. 2017.
