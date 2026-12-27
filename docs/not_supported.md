# What it cannot do

Josaic does one thing: it calculates how a circuit behaves over time. This page lists what it does not do, what to use instead, and which netlists
run on a slower engine.

## Other kinds of analysis

| Missing | Instead |
|---|---|
| Direct current, operating point (`.dc`, `.op`) | Switch the sources on and wait until the circuit has settled; for curves, see [I-V curves](guide_iv_squid.md) |
| Small signals over frequency (`.ac`), noise spectra (`.noise`) | A run with a sine or a pulse and a Fourier transform of the output; for noise, a run with [noise](noise_sources.md) |
| Measurements (`.measure`), sweeps, scripts in the netlist | [A few lines of Python](guide_python.md), or the [sweep helper](sweeps.md) |
| Calculations with signals in `.print`, apart from differences such as `V(1,2)` | Do them with the table |
| Continuing a finished run, or saving its state | Nothing. Choose the time long enough |
| A window with plots, a schematic editor | Any plotting program; the [plotting scripts](python_utilities.md) |

## Components

- **Semiconductors.** There are no diodes and no transistors.
- **Lines with losses.** A transmission line has a delay and an impedance and nothing else.
- **Temperature dependence.** The parameters `T`, `TC` and `D` of a junction model change its critical current. Everything else stays as you give it, and nothing
  heats up during the run.
- **Some junction physics.** By default the current through a junction follows its present voltage and phase. The frequency-dependent tunnel currents of the
  microscopic theory need [`LEVEL=3`](tunnel_junctions.md) in the model. The phase [cannot tunnel through a barrier](noise_sources.md#what-is-not-modelled).
- **Inductance from a layout.** The inductors have the values that you write; extract them with another program.

## Netlist language

- **No title line.** The first line is read like all others.
- **No comments at the end of a line.** A comment has a line of its own that begins with `*` or `#`.
- **No spaces inside a request or an expression:** `V(1,2)` and not `V(1, 2)`; `2*RX` or, in braces, `{2 * RX}`, and not `2 * RX`.
- `.options`, `.ic`, `.global`, `.lib` and other commands of SPICE that are not on the page [Netlist syntax](syntax.md) are errors.

## What runs on a slower engine

Every netlist runs, but these cannot use the fast engine:

| Reason | What `-V 1` says | What to do |
|---|---|---|
| No `.print`, `.plot` or `.save`, so every signal is recorded | `records every unknown` | Print what you need |
| Voltage mode, `-a 0` | nothing | Leave the option out |
| `-A` with a delay that is not a whole number of timesteps | `line delay between steps` | [Choose a timestep that divides the delays](guide_lines.md#what-to-do) |
| More than 200 junctions above their gap voltage at the same time | `too many junctions beyond their gap at once` | Often a sign of a wrong bias |
| Controlled sources (`E`, `F`, `G`, `H`) | `controlled sources` | |
| Sources with random values, such as `NOISE(…)` | `random source` | For the noise of resistors and junctions use `.temp`, which is fast |
| Junctions with a gate, with `T`, `TC` or `D` in the default model, with several harmonics in `CPR`, or with `ICNOISE=` | `general junction model` | |
| Inductors that are coupled with a factor of exactly 1 or -1 | `perfectly coupled inductors` | A factor such as 0.9999 |
| Inductors with `ALPHA=`, capacitors with `IC=` | `nonlinear inductor`, `initial voltage of a capacitor` | |
| A processor without AVX2 | `needs a CPU with AVX2 and FMA` | |

These runs give the same results. [Runtime and memory](performance.md) describes the engines.

## Limits of the model

[Initial states and model parameters](model_limits.md) lists the allowed values, and [Noise](noise_sources.md#what-is-not-modelled) what the noise leaves out.
