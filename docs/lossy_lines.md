# Lines with losses

**A model of type `ptl` gives a transmission line the losses of real superconducting wiring.** The metal follows the theory of Mattis and
Bardeen, and the insulator has a loss tangent. Pulses get lower and wider on the way, their fast parts most of all.

```text
.model nbline ptl(tand=1.2m, vg=2.8m, t=4.2, lambda=90n, thick=200n, height=200n)
T1 a 0 b 0 nbline Z0=5 TD=100p
```

Lines without a model stay ideal and give the same results as before.

## Do you need it?

Often not. This is an SFQ pulse between the driver and the receiver of [xor_cells.cir](examples/xor_cells.cir), on 5 Ω lines with the values above, at
10 ps per mm. The last columns say how far the bias current of the receiver can go down until the pulse gets lost:

| Length | Peak at the receiver, ideal line | With losses | Later by | Bias margin, ideal | With losses |
| --- | --- | --- | --- | --- | --- |
| 1 mm | 1.05 mV | 1.02 mV | 0.05 ps | −39% | −39% |
| 3 mm | 1.05 mV | 0.93 mV | 0.1 ps | −39% | −39% |
| 10 mm | 1.05 mV | 0.75 mV | 0.3 ps | −38% | −38% |
| 20 mm | 1.05 mV | 0.59 mV | 0.6 ps | −38% | −30% |
| 30 mm | 1.05 mV | 0.47 mV | 1.0 ps | −38% | −20% |
| 40 mm | 1.05 mV | 0.36 mV | 1.4 ps | −38% | −13% |

On a chip, lines of a few millimetres lose little. Between chips and across a module it can decide whether a receiver works, also because noise and
the spread of the fabrication take their share of the same margin.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/guide_losses-dark.png">
  <img class="figure" src="img/guide_losses.png" alt="The pulse at the receiver after 10 mm without losses, and after 10 mm and 30 mm with losses: 1.05, 0.75 and 0.47 mV">
</picture>

## A complete example

[lossy_line.cir](examples/lossy_line.cir) sends the same pulse through both kinds of line, 10 mm long:

```text
--8<-- "lossy_line.cir"
```

The pulse leaves the receiver after 162.67 ps without losses and after 163.01 ps with them.

## Parameters

| Parameter | Default | Range | Meaning |
| --- | --- | --- | --- |
| TAND | 0.0012 | 0 to 0.1 | loss tangent of the insulator |
| VG or VGAP | 2.8 mV | 0.1 to 20 mV | gap voltage of the metal, 2Δ/e, at the temperature T |
| T | 4.2 | 0 or more | temperature of the metal in K. It has to be below about e·VG/3.2k, 10 K for niobium |
| LAMBDA | 90 nm | 5 nm to 5 µm | penetration depth, at the temperature T |
| THICK | 200 nm | 5 nm to 100 µm | thickness of the metal, the same for the line and its ground plane |
| HEIGHT | 200 nm | 1 nm to 1 cm | thickness of the insulator between them |
| KIN | from LAMBDA, THICK, HEIGHT | 0 to 0.999 | share of the inductance that lies inside the metal. It replaces HEIGHT |

`TD` and `Z0` of the line stay what they are in an ideal line. `TD` is the delay of the slow parts of a pulse, below about 100 GHz.

For another temperature change VG and LAMBDA too, near the critical temperature above all: T alone sets only the number of broken pairs.

**Where the values come from.** They are typical for niobium with silicon dioxide between its layers:

- Resonators of a niobium process with eight layers have a loss tangent of 0.0012 at 4.2 K, and a surface resistance of 13 to 20 µΩ at 10 GHz[^garcia].
  The model has 17 µΩ there.
- Niobium with silicon monoxide has a loss tangent of 0.0013 from 100 to 500 GHz[^vayonakis].
- Silicon dioxide deposited in other ways had 0.003 (sputtered) and 0.007 (PECVD) at 150 GHz[^shan]. If yours was measured, use that value.
- A penetration depth of 90 nm is common for deposited niobium films[^talanov].

**Lines that are not wide and flat.** Without KIN, the model takes the line for two wide plates: the share is 2λ'/(HEIGHT + 2λ') with
λ' = λ·coth(THICK/λ), 48% with the defaults. For a stripline, a narrow line or one far from its ground plane give KIN yourself. If you know the
speed v on the line and the permittivity ε<sub>r</sub> of the insulator all around it,

```math
\mathrm{KIN}=1-\varepsilon_r\,(v/c)^2
```

because only the part inside the metal makes the line slower than light in the insulator. With 97 µm/ps and ε<sub>r</sub> = 4.2 it is 0.56.

## What the model does

A wave that needs the time TD on an ideal line is changed by

```math
H(f)=\exp\!\big(-j2\pi f\,T_D\,q(f)\big),\qquad
q=\sqrt{\Big(1-K+K\,\frac{Z_s(f)}{j2\pi f L_s}\Big)\,\varepsilon(f)}
```

with K = KIN, the surface impedance Z<sub>s</sub> of the metal and L<sub>s</sub>, its inductance at low frequencies.

- **The metal.** Z<sub>s</sub> = (jωμ₀/k)·coth(k·THICK) with k² = jωμ₀σ, and σ is the complex conductivity of Mattis and Bardeen[^mb] for the
  temperature T. Kautz used the same theory for pulses on superconducting striplines in 1978[^kautz]. Below the gap frequency, 677 GHz for 2.8 mV, only electrons that heat has freed absorb energy, and the
  loss grows a little faster than the frequency. Above it each photon breaks pairs, and the wave is gone after less than a millimetre.
- **The insulator.** ε(f) has the same loss tangent at all frequencies, and the small change of its permittivity that causality demands with it[^kjartansson]:
  0.08% for each factor of ten.

With the default values and 10 ps per mm:

| Frequency | 10 GHz | 100 GHz | 300 GHz | 500 GHz | 650 GHz | 700 GHz | 800 GHz |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Loss in dB per mm | 0.007 | 0.14 | 0.44 | 0.78 | 1.3 | 5.4 | 31 |
| of which the insulator | 0.003 | 0.03 | 0.10 | 0.17 | 0.2 | 0.2 | 0.2 |

A thicker insulator helps: with 1 µm instead of 200 nm the loss is about half as large. So does a wider pulse, because the losses grow with the frequency.

**Losses and Z0.** The impedance of the line stays Z0 at all frequencies. The true one changes a little with frequency; in tests with matched and
unmatched ends this moved the pulses by less than 0.3% of their peak.

**In the time domain** the line is a delay and a filter: a sum of exponentials, fitted to H(f) for each length of line. Each arriving wave passes through it, so the
equations of the circuit stay those of an ideal line. The fit can never supply energy, passes a constant current without any loss, and contains the exact delay, with
or without `-A`.

## Noise

What absorbs also emits. With `.temp` each end of the line sends out the noise of its losses, 4kT·Z0·(1−|H|²), and at the same temperature everywhere a
line does not change the noise at its ends. `TEMP=` and `NEB=` on the line work [as for a resistor](noise_sources.md), and `TEMP=0` switches its noise off.
`.option noise=quantum` applies to it too. `T` of the model is another thing: it only sets the losses. The noise at the two ends is independent, which is right for long lines;
of a line that is short against the wavelength, the common part is missing.

## How accurate is it?

| Compared with | Result |
| --- | --- |
| A separate calculation of the conductivity by numerical integration | the same to 0.002% |
| The Fourier integral for a pulse after 5, 66 and 200 ps of line | within 0.1% of the peak |
| Fit of H(f) up to 700 GHz, lines up to 260 ps | within 0.01, also at the timestep of 0.05 ps |
| Noise of a line in equilibrium with its ends | 1% too much power (statistics of the test included) |
| Calculated curves of a stripline of 4.5 µm[^leroux] | speed within 1.7%, loss below the gap 12 to 16% lower, the same steep rise at the gap |
| Measured pulses on niobium lines[^gallagher] | the ringing behind the pulse is there, but too weak, see below |

Gallagher et al. measured pulses of 1 ps that were 1.4 ps wide after 3 mm, with ringing behind them. Those lines lay side by side on an open substrate.
Such lines also radiate and have dispersion that has nothing to do with the metal, and the model has neither: it finds only 1.07 ps.
For lines over or between ground planes, as in digital circuits, these effects are small.

Talanov et al.[^talanov] measured how far pulses travel on 20 Ω lines with 200 nm of insulator: single SFQ pulses 7 mm and double ones 28 mm, if the margin of the
AC bias has to stay above 3 dB. That is a property of their driver and receiver too, not of the line alone, so it does not compare directly with the table at the top.
Their field simulation of a 1 mV pulse on lines of 0.25 to 1.6 µm has half of the peak left after 64 mm. The theory of this page, with their materials and a cross-section
calculated for lines that narrow, has half left after 23 to 31 mm if their 1.88 ps is the full width at half maximum, as they write, and after 76 to 101 mm if it is the τ of
their formula exp(−t²/2τ²), which is 4.4 ps wide. Neither agrees; a width of 3.1 to 3.9 ps would.

## Run time

A line with losses costs more than an ideal one, but lines are a small part of most circuits. Relative times from one thread of a shared
computer:

| Circuit | Ideal lines | With losses |
| --- | --- | --- |
| Chip with 5,672 junctions and ten lines of 3 mm | 1 | 1.03 |
| 400 lines between drivers and receivers, 5 junctions per line, 5 different lengths | 1 | 2.4 |
| The same with 400 different lengths | 1 | 3.7 |

The fit takes a few milliseconds for each new length, once per run. That is most of the difference between the last two rows. Lines with losses run on the default engine and with `-r`. `-b` does not
take them and uses the slower general path.

## Limits

- A line shorter than 2.5 timesteps is calculated without its losses, and [a warning](messages.md#lines-too-short-for-losses) says so.
- A few very long lines with unusual values, such as 600 ps far below 4 K, cannot be fitted well enough. Then Josaic stops and asks for two lines in series.
- Not in the model: the resistance of vias and bends, coupling between lines, radiation, roughness, layers of different metals, and losses that depend on the
  power, as those of insulators do at low temperature and low power.
- KIN is constant. In very narrow lines the current moves between the edges and the middle when the frequency changes.
- JoSIM does not know this model type. For it, leave out the `.model` line; the name on the T line does no harm there.

[^mb]: D. C. Mattis, J. Bardeen, "Theory of the anomalous skin effect in normal and superconducting metals", Phys. Rev. 111, 412 (1958).
[^kautz]: R. L. Kautz, "Picosecond pulses on superconducting striplines", J. Appl. Phys. 49, 308 (1978). [Abstract](https://www.scilit.com/publications/291a404fd553fc9c8b58d32e20782ac4).
[^kjartansson]: E. Kjartansson, "Constant Q wave propagation and attenuation", J. Geophys. Res. 84, 4737 (1979).
[^garcia]: C. A. Garcia et al., "Disentangling superconductor and dielectric microwave losses in sub-micron Nb/TEOS-SiO<sub>2</sub> interconnects using a multi-mode microstrip resonator", Phys. Rev. Applied 21, 024056 (2024). [arXiv:2303.10685](https://arxiv.org/abs/2303.10685).
[^vayonakis]: A. Vayonakis, A. Goldin, H. Leduc, C. Luo, J. Zmuidzinas, "Precision measurements of the properties of thin-film superconducting microstrip lines at 100-500 GHz", ISSTT (2003). [Paper](https://www.nrao.edu/meetings/isstt/papers/2003/2003513515.pdf).
[^shan]: W. Shan, S. Ezaki, "Two-level system loss: significant not only at millikelvin" (2024). [arXiv:2407.08157](https://arxiv.org/abs/2407.08157).
[^talanov]: V. V. Talanov et al., "Propagation of picosecond pulses on superconducting transmission line interconnects" (2021). [arXiv:2104.07371](https://arxiv.org/abs/2104.07371).
[^leroux]: P. le Roux, K. Jackman, J. A. Delport, C. J. Fourie, "Modeling of superconducting passive transmission lines", IEEE Trans. Appl. Supercond. 29 (5) (2019). [doi:10.1109/TASC.2019.2902476](https://doi.org/10.1109/TASC.2019.2902476).
[^gallagher]: W. J. Gallagher, C.-C. Chi, I. N. Duling III, D. Grischkowsky, N. J. Halas, M. B. Ketchen, A. W. Kleinsasser, "Subpicosecond optoelectronic study of resistive and superconductive transmission lines", Appl. Phys. Lett. 50, 350 (1987).
