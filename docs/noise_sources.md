# Noise

Every resistor and every junction makes noise, and so do the losses of a [transmission line](lossy_lines.md#noise). Josaic adds it by itself: `.temp` switches thermal noise on,
and `.option noise=` adds quantum noise, shot noise and the 1/f noise of the critical currents.

```spice
* Thermal noise of all resistors and junctions at 4.2 K, up to 5 THz
.temp 4.2
.neb 5T
* The other kinds of noise, and a seed that repeats this run exactly
.option noise=quantum,shot,1/f seed=7
```

- `.temp` is the temperature in kelvin. Without it there is no noise.
- `.option noise=` takes one or more of `quantum`, `shot` and `1/f` (or `flicker`), or `all`. Thermal noise is always included.
- `.neb` is the [bandwidth](#bandwidth-and-timestep) in Hz. The default is 1 THz, and 5 THz with quantum noise.
- With the same `seed=` a run repeats the same noise. Without it every run draws other noise.
- `TEMP=` and `NEB=` after a resistor or junction replace the global values there. `TEMP=0` switches all
  noise of this component off.
- I-V curves made with `.iv` are calculated without noise.

All of this runs on the fast [domain solver](performance.md#domain-solver). For anything else, such as the noise of
a supply, place [a source of your own](#noise-sources-in-the-netlist).

## Which noise do you need?

| Noise | Current noise density | Matters |
|---|---|---|
| Thermal | $4kT/R$ | always |
| Quantum | $(2hf/R)\coth(hf/2kT)$ instead of $4kT/R$ | at high frequencies and low temperatures. At 4.2 K it is 11% more than thermal noise at 0.1 THz, twice as much at 0.34 THz and 5.7 times as much at 1 THz |
| Shot | $2eI\coth(eV/2kT)$ instead of $4kTI/V$ | in junctions without a shunt while they carry a voltage. At 4.2 K it is twice the thermal noise at 1.4 mV |
| 1/f | $K_F I_c^2/f$ in the critical current | for signals below about 1 kHz, for example in SQUIDs |

Densities are given for positive frequencies only.

How much this changes depends mostly on the shunts. This is the timing jitter of SFQ pulses after 20 junctions of 100 µA
at 4.2 K, from the [test below](#jitter):

| Line of junctions | Thermal | With quantum noise | With quantum and shot noise |
|---|---:|---:|---:|
| shunted (JTL) | 147 fs | 158 fs | 158 fs |
| unshunted | 59 fs | 94 fs | 97 fs |

Shunted junctions are slow enough that thermal noise gives nearly the whole jitter. Without shunts most of the noise is at the
plasma frequency of the junctions, about 0.5 THz here, where quantum noise is three times as strong as
thermal noise. In digital circuits 1/f noise does not matter: it changes critical currents by less than 0.001%.

## Bandwidth and timestep

The noise is a series of random numbers, one per interval $\Delta$, with straight lines between them.
The interval is $\Delta=1/(3\thinspace \mathrm{NEB})$, but at least one timestep. This gives the density of the table above times
$\mathrm{sinc}^4(f\Delta)$, with $\mathrm{sinc}(z)=\sin(\pi z)/(\pi z)$. At a fifth of the bandwidth 97% of the
noise power is left, at half of it 83%, and at the bandwidth itself 47%. The total is the same as with a sharp
limit at NEB.

So the bandwidth has to be several times larger than the frequencies to which the circuit reacts, and the timestep must be short
enough to follow them. The table shows how far the jitter after 20 junctions is off, with a statistical error of 1%:

| Timestep | `.neb` | JTL, thermal | JTL, quantum | Unshunted, thermal | Unshunted, quantum |
|---:|---:|---:|---:|---:|---:|
| 0.25 ps | 1T | 0 % | −1 % | −31 % | −42 % |
| 0.1 ps | 1T | 0 % | −1 % | −22 % | −34 % |
| 0.05 ps | 1T | 0 % | −1 % | −13 % | −18 % |
| 0.05 ps | 5T | 0 % | −1 % | −5 % | −9 % |
| 0.025 ps | 5T | 0 % | −1 % | −1 % | −3 % |

- **Shunted junctions** (RSFQ): the defaults are fine, also with quantum noise.
- **Unshunted junctions:** use `.neb 5T` and a timestep of 0.025 ps.
- **To be sure,** halve the timestep and double the bandwidth. The result should stay the same within its statistical error.
- **When you combine several runs,** make sure that they had the same timestep. If a junction moves too far in one step,
  Josaic starts again with half the timestep. With a coarse timestep and noise this happens in some runs and not in
  others, depending on the seed, and shifts all pulses of a run: at 0.25 ps by 0.7 ps after 20 unshunted
  junctions. `-V 1` shows the timestep of a run as `Effective timestep`.

Josaic warns if junctions lose a noticeable part of their noise, and suggests better values:

```text
W: Noise comes out too weak in 24 of 32 junctions. They have little damping, so nearly all of their noise is at their own frequency.
B7, at about 531 GHz, gets about 7% of its noise power with these settings. Better: .neb 5T and a timestep of 0.025 ps (first value of .tran).
```

If you print fewer points than the simulation calculates, faster noise folds into the lower frequencies of the printed trace. For
a spectrum print every step, or [filter the output](syntax.md#transient-analysis).

## How each kind of noise is calculated

Each resistor and each junction gets a random current source of its own, in parallel. `I(R1)` and `I(B1)` show the current
of the component without this source.

### Thermal noise

The density is $4kTG$ ([Johnson](https://doi.org/10.1103/PhysRev.32.97), [Nyquist](https://doi.org/10.1103/PhysRev.32.110)). For a
resistor, $G=1/R$. For a junction, $G$ is the slope of its resistive current at the present voltage: with
`RTYPE=0` always $1/R_N$, and with `RTYPE=1`

```math
G=\begin{cases}
1/R_0,& |V|<V_G-\Delta V/2,\\
I_c/(\mathrm{ICFCT}\,\Delta V),& V_G-\Delta V/2\le |V|<V_G+\Delta V/2,\\
1/R_N,& |V|\ge V_G+\Delta V/2.
\end{cases}
```

This treats the junction as if it were in equilibrium at every voltage. Shot noise replaces that assumption.

### Quantum noise

At high frequencies a resistance is noisier than $4kT/R$, because of its zero-point fluctuations:

```math
S_I(f)=\frac{2hf}{R}\coth\frac{hf}{2kT}
```

This is $4kT/R$ at low frequencies and $2hf/R$ at high ones. It was measured in shunted
junctions by [Koch, Van Harlingen and Clarke](https://doi.org/10.1103/PhysRevB.26.74). A digital filter gives the random numbers
of each resistor and junction this spectrum. It has four stages, or ten at low temperatures and short intervals,
and follows the formula within 0.04% down to about 10 mK. The interval $\Delta$ is a whole number of timesteps here, so `.neb` is the least bandwidth.

The noise is still an ordinary random current. That is the right picture for jitter, for the grey zone of comparators and for the
linewidth of oscillating junctions, but [not for quantum tunnelling of the phase](#what-is-not-modelled).

### Shot noise

The current through a tunnel barrier consists of single electrons. At a voltage $V$ this gives

```math
S_I(0)=2eI\coth\frac{eV}{2kT},
```

which is $4kT/R$ without a voltage and $2eI$ at high voltages. It applies to junctions with `RTYPE=1` or `RTYPE=2`, whose
resistance is that of the barrier; $I$ is the resistive current at the present voltage. The resistance of a
junction with `RTYPE=0` stands for a shunt, which is a normal metal and has no shot noise.

With quantum noise, both belong together. In a tunnel junction with the resistance $R=V/I$
([Dahm and others](https://doi.org/10.1103/PhysRevLett.22.1416), [Rogovin and Scalapino](https://doi.org/10.1016/0003-4916(74)90430-8))

```math
S_I(f)=\frac{1}{R}\left[(eV+hf)\coth\frac{eV+hf}{2kT}+(eV-hf)\coth\frac{eV-hf}{2kT}\right].
```

Josaic gets this spectrum from two independent currents with the quantum noise of $R$:

```math
i(t)=i_1(t)\cos\frac{\varphi}{2}+i_2(t)\sin\frac{\varphi}{2}
```

At a constant voltage the phase $\varphi$ grows by $2eV/\hbar$ per second. The two factors then shift every frequency by
$\pm eV/h$, and the sum has exactly the spectrum above.

Junctions with [`LEVEL=3`](tunnel_junctions.md#noise) use the same two currents, with the spectra that belong to their own current,
gap and temperature.

### 1/f noise

The critical current fluctuates slowly, because single electrons are trapped in the barrier and released again:

```math
S_{I_c}(f)=K_F\,\frac{T}{4.2\ \mathrm{K}}\,\frac{I_c^2}{f}
```

`KF` is a parameter of the junction model: the value at 1 Hz, 4.2 K and `AREA=1`. It falls in proportion to the
area. Without it, Josaic uses $2\cdot10^{-12}$ for a junction of 100 µA, 1 µm² at 10 kA/cm², as
[measured in Nb/AlOx/Nb junctions](https://arxiv.org/abs/0809.3272), and correspondingly more for smaller ones. An
[earlier survey](https://arxiv.org/abs/cond-mat/0404307) of several technologies found values up to 70 times higher, so use the value of
your own process if you know it. The fluctuations cover 1 Hz to 5 GHz. In a run shorter than a second the slowest
ones look like a constant deviation of each critical current.

`ICNOISE=` on a junction [replaces this noise](#critical-current-fluctuations) with one of your own.

## How accurate is it?

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/noise-dark.png">
  <img class="figure" src="img/noise.png" alt="Noise of a resistor, of an unshunted junction, voltage of shunted junctions near their critical current, and jitter of SFQ pulses">
</picture>

The lines are exact formulas. For the jitter there is no formula, so there they come from a [short Python solver](#jitter) that is
part of this repository. The panel at the bottom left shows how thermal noise helps a shunted junction over its energy barrier: at
4.2 K the voltage sets in about 3% below the critical current for 50 µA, and about 1% below it for 200 µA.

You can repeat both tests below with your own installation. They need Python, and the second one NumPy.

### Formulas

[`noise.py`](https://github.com/ZoomingGuy2/Josaic/blob/master/benchmarks/accuracy/noise.py) simulates small circuits whose noise is known
exactly. It takes less than a minute:

```sh
python3 noise.py josaic
```

| | Formula | Expected | Josaic | Deviation | Statistical error |
|---|---|---:|---:|---:|---:|
| Thermal noise of 10 ohm at 4.2 K, 0.1 THz | 4kT/R | 23.2 pA²/Hz | 23.5 pA²/Hz | +1.3 % | 1.0 % |
| Thermal noise of 10 ohm at 4.2 K, 1 THz | 4kT/R | 23.2 pA²/Hz | 22.6 pA²/Hz | -2.4 % | 1.0 % |
| Quantum noise of 10 ohm at 4.2 K, 0.1 THz | (2hf/R)·coth(hf/2kT) | 25.7 pA²/Hz | 25.9 pA²/Hz | +1.0 % | 1.0 % |
| Quantum noise of 10 ohm at 4.2 K, 1 THz | (2hf/R)·coth(hf/2kT) | 133 pA²/Hz | 134 pA²/Hz | +0.9 % | 1.0 % |
| Quantum noise of 10 ohm at 0.1 K, 0.1 THz | (2hf/R)·coth(hf/2kT) | 13.3 pA²/Hz | 13.3 pA²/Hz | +0.5 % | 1.0 % |
| Shot noise of a junction at 1 mV, 0.1 THz | 2eI·coth(eV/2kT) | 2.27 pA²/Hz | 2.30 pA²/Hz | +1.3 % | 1.0 % |
| Shot noise of a junction at 3.5 mV, 0.1 THz | 2eI·coth(eV/2kT) | 70.1 pA²/Hz | 71.0 pA²/Hz | +1.3 % | 1.0 % |
| Quantum and shot noise of a junction at 3.5 mV, 0.1 THz | the same for V + hf/e and V - hf/e, averaged | 70.1 pA²/Hz | 70.2 pA²/Hz | +0.1 % | 1.0 % |
| Quantum and shot noise of a junction at 3.5 mV, 1 THz | the same for V + hf/e and V - hf/e, averaged | 85.5 pA²/Hz | 85.0 pA²/Hz | -0.6 % | 1.0 % |
| Mean square voltage of 10 ohm and 1 pF | kT/C | 58.0 µV² | 58.5 µV² | +0.9 % | 0.3 % |
| Voltage of a 50 µA junction at its critical current | Ambegaokar–Halperin | 60.5 µV | 61.1 µV | +0.9 % | 0.4 % |
| Linewidth of a junction at 542 GHz, thermal noise | Likharev–Semenov | 375 MHz | 384 MHz | +2.5 % | 1.0 % |
| Linewidth of a junction at 545 GHz, quantum noise | Koch–Van Harlingen–Clarke | 518 MHz | 529 MHz | +2.1 % | 0.9 % |
| 1/f noise of a critical current of 100 µA, 100 MHz | KF·Ic²/f | 0.000200 pA²/Hz | 0.000196 pA²/Hz | -1.8 % | 1.9 % |

The first nine rows and the last one check the noise itself. The others check what it does in a circuit: the energy
of a capacitor, the voltage that appears when it carries a junction over its barrier
([Ambegaokar and Halperin](https://doi.org/10.1103/PhysRevLett.22.1364)), and the linewidth of a running junction, in which the noise around
its own frequency mixes down ([Koch, Van Harlingen and Clarke](https://doi.org/10.1103/PhysRevB.26.74)).

Most of the deviations in a single run are statistical. Averages over ten runs (`--seed 1` to `--seed 10`) show what remains:

- at most 0.5% in nine of the 14 rows;
- −2% for thermal noise and −1.6% for quantum and shot noise at 1 THz, because `.neb 5T` weakens fast noise a little;
- +1% for the 50 µA junction, and +2% and +3% for the two linewidths, because of the timestep of 0.05 ps.

With `--step 0.0125 --neb 20T` all of them are about 1% or less.

### Jitter

[`jitter.py`](https://github.com/ZoomingGuy2/Josaic/blob/master/benchmarks/accuracy/jitter.py) sends pulses through two lines of junctions.
It also solves the same lines with a separate solver of its own, about 40 lines of Python in the same file, and compares the jitter.
That solver was written only for this check. It shares no code with Josaic and has another integration method and other random numbers:

```sh
python3 jitter.py josaic
```

| Line | Noise | Junctions passed | Python solver | Josaic | Difference | Statistical error |
|---|---|---:|---:|---:|---:|---:|
| JTL | thermal | 5 | 75.1 fs | 74.4 fs | -0.9 % | 0.7 % |
| JTL | thermal | 10 | 104.8 fs | 104.2 fs | -0.6 % | 0.7 % |
| JTL | thermal | 20 | 147.0 fs | 147.1 fs | +0.1 % | 0.7 % |
| JTL | quantum | 5 | 82.7 fs | 82.7 fs | +0.1 % | 0.7 % |
| JTL | quantum | 10 | 113.5 fs | 113.1 fs | -0.3 % | 0.7 % |
| JTL | quantum | 20 | 157.9 fs | 157.9 fs | +0.0 % | 0.7 % |
| unshunted | thermal | 5 | 31.1 fs | 30.9 fs | -0.8 % | 0.7 % |
| unshunted | thermal | 10 | 42.8 fs | 42.4 fs | -1.0 % | 0.7 % |
| unshunted | thermal | 20 | 60.1 fs | 59.3 fs | -1.2 % | 0.7 % |
| unshunted | quantum | 5 | 44.4 fs | 43.9 fs | -1.1 % | 0.7 % |
| unshunted | quantum | 10 | 65.9 fs | 64.6 fs | -2.0 % | 0.7 % |
| unshunted | quantum | 20 | 97.1 fs | 94.2 fs | -3.0 % | 0.7 % |
| unshunted | quantum,shot | 5 | 44.9 fs | 45.0 fs | +0.3 % | 0.7 % |
| unshunted | quantum,shot | 10 | 67.3 fs | 66.8 fs | -0.7 % | 0.7 % |
| unshunted | quantum,shot | 20 | 99.2 fs | 96.9 fs | -2.3 % | 0.7 % |

This is the result with 20,000 pulses (`--pulses 20000`). Without this option the script sends 4,000, which takes less than a minute on
four cores and leaves a statistical error of 1.6%. The small differences in the unshunted line come from the finite timesteps of
both programs. With finer steps they nearly vanish: with quantum noise, Josaic gives 95.9 fs after 20 junctions at 0.0125 ps
and `.neb 20T`, and the Python solver 96.7 fs at half its timestep.

### In every build

The tests of the project compare the spectra of all kinds of noise with the formulas above, at 0.3, 4.2 and 77 K, and
all solvers with each other: with the same seed they give the same noise.

## What is not modelled

- **Quantum tunnelling of the phase.** The tunnel currents through a junction are simulated. Its phase, however, is an ordinary
  number here: noise can push it over an energy barrier, but it cannot tunnel through one. Quantum noise is a random
  current as well. That is right for jitter and for switching that happens often. It is not right for very rare events in
  unshunted junctions, such as one error in 10¹² cycles. Real zero-point motion has no energy to give away, but the random
  current does push the phase over the barrier, so the rate comes out too high. With thermal noise alone it comes out too
  low. Below $hf_p/2\pi k$, where $f_p$ is the plasma frequency, the phase of a real junction mostly tunnels through the
  barrier instead of going over it: that is 2.5 K for 330 GHz (100 µA, 70 fF).
- **Heating.** Every component has the temperature you give it. A shunt that carries a lot of power is warmer than
  4.2 K; give it its own `TEMP=`.
- **Details of the tunnel current.** The resistance of a junction follows its momentary voltage. In reality it also depends on the
  frequency, which [`LEVEL=3`](tunnel_junctions.md#noise) with `noise=quantum,shot` includes, and leaky barriers pass electrons in groups, which makes more shot noise below the gap.
- **1/f noise of flux and of resistors.** Use the [sources](#flux-noise) below.

## Noise sources in the netlist

The following sources make noise wherever you place them. They do not need `.temp`.
For worked circuits and measured setting choices, see
[floating flux lines and SQUID noise](squid_noise.md).

### White noise

```spice
I1 out 0 NOISE(1p 0 1p)
```

`NOISE(ASD TD TSTEP)` takes an amplitude spectral density in A/sqrt(Hz) for a
current source, or V/sqrt(Hz) for a voltage source. `TD` defaults to zero.
`TSTEP` sets the noise update interval, denoted by $\Delta$. If omitted, it
is derived from `.NEB` as `1/(3*NEB)`. The interval is limited to at least the
internal simulation timestep $h$. The default `.NEB` is 1 THz; `.NEB` must
be finite and positive. An explicit `TSTEP` overrides `.NEB` for that source.

Independent Gaussian values at the update points have variance
`ASD^2/(2*TSTEP)`. Values between updates are linearly interpolated. After the
initial ramp, the time-averaged one-sided spectrum and total variance are

```math
S(f)=ASD^2\operatorname{sinc}^4(f\Delta),\qquad
\overline{\operatorname{var}(x)}=\frac{ASD^2}{3\Delta},\qquad
\operatorname{sinc}(z)=\frac{\sin(\pi z)}{\pi z}.
```

Thus the effective bandwidth is $1/(3\Delta)$, with smooth rolloff rather
than a rectangular cutoff. When the timestep floor applies, it becomes
$\min(NEB,1/(3h))$.

Samples exactly at the update points have variance `ASD^2/(2*TSTEP)`;
oversampling approaches the smaller time-averaged variance above. For $K$
uniformly spaced samples per interval, starting at an update point, the expected
sample variance is $ASD^2(2/3+1/(3K^2))/(2\Delta)$. Setting $h=\Delta$
therefore does not establish noise accuracy. Resolve circuit dynamics and the
interpolated waveform, discard startup, and check timestep refinement. Output
sampling and FIR filtering are separate settings: downsampling can alias power
outside the output Nyquist band. Keep the seed, bandwidth and sampling choices
in the measurement record.

`I(source)` output uses the samples actually applied by the simulator. Printing
does not re-evaluate a noise generator at past times. Source differences and
output FIR filtering use the same captured history. Histories are retained
only when requested, at about 8 bytes per internal sample per source, plus
vector metadata. Output decimation does not reduce that retained internal data.

### Power-law noise

```spice
I1 out 0 PNOISE(1p 1 0 1u 1 64)
```

`PNOISE(A1 ALPHA TD TSTEP TCORR N)` approximates the one-sided power spectral
density `A1^2/f^ALPHA`, with frequency expressed in Hz. `A1` specifies the
**ideal interior power law's** amplitude at 1 Hz, in the source's units per
sqrt(Hz). The implementation sums independent Ornstein–Uhlenbeck (OU) processes
with logarithmically spaced relaxation times. Finite-band rolloff means the
actual PSD at 1 Hz need not equal `A1^2` when 1 Hz is near or outside the band.

- `ALPHA` is between 0 and 2; 1 gives a 1/f approximation.
- `TD` defaults to zero; output before the delay is zero.
- `TSTEP` defaults to the simulation timestep and cannot be smaller than it.
- `TCORR` defaults to the simulation stop time; zero selects that default.
- `N` defaults to 48 and must be an integer from 4 to 512. Increase it when
  spanning many decades; the minimum count is not an accuracy guarantee.

The nominal band is `1/TCORR` to `1/(2*TSTEP)`. It must have positive width.
Its edges have smooth rolloffs, with power outside the nominal band. The total
variance therefore differs from the integral of an ideal power law cut off
sharply at those edges.

The OU weights follow the power-law integral, including endpoint approximations
for the omitted fast/slow tails. Exponents 0 and 2 use the corresponding fast
and slow single-pole limits. Exact sampled-OU gain is compensated before linear
interpolation. This avoids normalizing to the wrong part of a rolling band
edge.

Use frequencies comfortably inside the band and verify refinement for the
measurement of interest. With 48 processes over 2–8 decades, analytic comparisons give less than 2.5%
interior PSD error between `10/TCORR` and `1/(20*TSTEP)` for the tested exponents. A four-process bank can
have about 50% interior error over eight decades. Narrow bands may have no
well-separated interior at all. Choose enough processes for the frequency range and check the resulting spectrum.

Changing `TSTEP` changes the upper turnover frequency and total variance;
changing `TCORR` changes the low-frequency plateau. Moving the entire band by a
factor `c`, at fixed `A1`, scales variance by `c^(1-ALPHA)`. In particular,
1/f variance is unchanged. Linear interpolation, simulation sampling and output
aliasing still matter near the upper edge.

### Flux noise

```spice
PFLUX loop 0 FNOISE(1u 1 0.25 0 1u 1 64)
```

`FNOISE(A1 ALPHA PHIDC TD TSTEP TCORR N)` uses the same process bank. `A1` is in
flux quanta per sqrt(Hz); `PHIDC` is a constant flux bias in flux quanta. The
returned phase is `2*pi*(PHIDC + noise)` radians. The DC bias remains present
before `TD`. Use this source with a circuit representation that relates phase
to the applied loop flux; it does not introduce a separate magnetic-field solver.

### Critical-current fluctuations

```spice
B1 out 0 junction ICNOISE=PNOISE(1u 1 0 1u 1 64)
```

`ICNOISE=` supplies a dimensionless fractional fluctuation, `delta(t)`, to the
Josephson current. The effective critical current is
`Ic * gate_factor * (1 + delta(t))`. Capacitance and shunt resistance are
unchanged. Fluctuations below -0.99 are clipped, retaining at least 1% of the
nominal critical current before gate suppression. Use small fluctuations when
the Gaussian model is intended to represent perturbations about a measured Ic.

The standalone function name `ICNOISE(...)` has the same arguments and waveform
as `PNOISE(...)`. The circuit attribute above also accepts that function name.
