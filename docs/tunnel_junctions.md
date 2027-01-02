# Microscopic tunnel junctions

A junction model with `LEVEL=3` calculates its current from the microscopic theory of tunnelling between two
superconductors instead of from the RCSJ model. The supercurrent and the quasiparticle current then react to the
past of the phase, over a time of about ħ/eV<sub>g</sub> (0.24 ps for niobium), rather than to its present value only.

```text
.model jj1 jj(level=3, vg=2.8m, icrit=0.1m, cap=0.07p, rn=16, r0=160)
B1 1 0 jj1 area=2.5
```

Without `LEVEL=3` nothing changes: `LEVEL=1`, the RCSJ model, is the default.

## Parameters

| Parameter | Default | Meaning with `LEVEL=3` |
| --- | --- | --- |
| LEVEL | 1 | 3 selects this model |
| VG | 2.8 mV, or from TC | gap voltage of both electrodes together, at the temperature T |
| T | 4.2 | temperature of the electrodes in K. It sets the thermal currents, not VG and IC |
| IC or ICRIT | 1 mA | critical current, at the temperature T |
| RN | that of the theory for IC, VG and T | normal resistance. A larger IC·RN product than the theory gives is possible, a smaller one is usual |
| R0 | none | subgap resistance of the whole junction, read off at 80% of VG |
| CAP | 2.5 pF | capacitance without what the tunnel current itself adds, see below |
| SMF | 0.008 | width of the gap edge, as a share of VG, 0.0001 to 0.1 |
| NTERMS | 8 | number of exponentials, 5 to 16 |
| KF | | 1/f noise, as with `LEVEL=1` |

`AREA=`, `IC=`, `TEMP=` and `NEB=` of the junction work as usual. `CPR`, `D`, `PHI`, `BETA_C`, `GWIDTH`, `RTYPE=0`,
`RTYPE=2`, `GC=` and `ICNOISE=` do not apply to this model and are errors.

**R0 is the total.** The electrodes leak by themselves: at 4.2 K, a junction with VG = 2.8 mV and RN = 16 Ω has about
540 Ω at 80% of the gap. A measured R0 contains that. So only the rest, 1/R0 − 1/540 Ω here, is added as a linear
resistance, and nothing if the electrodes leak more than R0 allows. WRspice reads its `r0` and `vm` in this way too.
Without R0 only the electrodes leak, which is less than real junctions do.

## What to expect against the RCSJ model

- **Pulses are slower.** The quasiparticle current has a part that acts like an additional capacitance of about
  3πħ/(32ΔR<sub>N</sub>)·(1 − cos φ/3) with 2Δ = eV<sub>g</sub>. For a junction of 0.1 mA with 16 Ω and 70 fF that is 9 fF.
  In a transmission line of junctions with shunts, each stage takes about 5% longer.
- If CAP was found from the plasma frequency of a junction, it may already contain this part.
- The leakage below the gap depends on the voltage, and on the phase. The sign of that cos φ part has been debated
  since the first experiments, so the thermal part of the model is its least certain one.
- With a very large gap and a low temperature, the model turns into the RCSJ model.

## Equations

With θ = φ/2, the tunnel current of Werthamer[^werthamer] in the form of Odintsov, Semenov and Zorin[^osz] is

```math
I(t)=\frac{V}{R_N}+\int_0^\infty\!\Big\{I_p\,j_p(u)\big[\sin\theta(t)\cos\theta(t-u)+\cos\theta(t)\sin\theta(t-u)\big]
+I_q\,j_q(u)\big[\sin\theta(t)\cos\theta(t-u)-\cos\theta(t)\sin\theta(t-u)\big]\Big\}\,du
```

where u counts in units of ħ/eV<sub>g</sub>, I<sub>p</sub> = I<sub>c</sub>/Re j<sub>p</sub>(ω=0) and I<sub>q</sub> = V<sub>g</sub>/R<sub>N</sub>.
The Fourier transforms of the two kernels are the BCS amplitudes for equal gaps. At ω = 0 the pair amplitude is
(π/4)·tanh(eV<sub>g</sub>/4kT), the critical current of Ambegaokar and Baratoff.

At the gap the amplitudes are infinite. Real junctions are not. As proposed by Zorin et al.[^zorin], the singular part is
replaced by one with a finite width, `SMF`. This also keeps the memory of the junction finite.

Both kernels are fitted by the same exponentials, some with complex exponents and three with real ones. That is the
idea of Odintsov et al., which Gulevich et al.[^gulevich] developed into the open-source library MiTMoJCo. Josaic has its own
implementation: the amplitudes and the fit are calculated at the start of a run for the T, VG, SMF and NTERMS of
each model, which takes some hundredths of a second. The integral then becomes one running sum of cosines and one of sines per
exponential. Within a step cos θ and sin θ are interpolated by parabolas, and the present phase is the predicted one, as for the
supercurrent of the RCSJ model. The conductance matrix stays constant, also above the gap, so the fast
domain solver covers this model.

## Noise

`.temp`, `.neb`, `.option noise=` and `TEMP=` [work as for every junction](noise_sources.md). `.temp` is the temperature of the noise and `T`
in the model that of the electrodes, so give both the same value.

**`noise=quantum,shot` is the complete theory.** Ambegaokar, Eckern and Schön[^aes][^esa] derived the noise of a tunnel junction
from the same microscopic theory as its current:

```math
i(t)=i_1(t)\cos\frac{\varphi(t)}{2}+i_2(t)\sin\frac{\varphi(t)}{2},\qquad
S_{1,2}(f)=2hf\,G_\pm(f)\coth\frac{hf}{2kT}
```

with two independent currents and

```math
G_\pm(f)=G_\mathrm{extra}+\frac{1}{R_N}\,\frac{\mathrm{Im}\,j_q(x)\pm\kappa\,\mathrm{Im}\,j_p(x)}{x},\qquad x=\frac{hf}{eV_g}
```

- **What is included:** the quasiparticle current (j<sub>q</sub>) and the noise that belongs to the pair and interference currents (j<sub>p</sub>). κ is
  the IC·RN product as a share of the theoretical one, at most 1 here, because the noise power cannot be negative.
- **It follows the present phase**, not an averaged voltage. At a constant voltage the two factors shift every frequency by ±eV/h, which gives

    ```math
    S(f)=e\left[I(V+\tfrac{hf}{e})\coth\frac{eV+hf}{2kT}+I(V-\tfrac{hf}{e})\coth\frac{eV-hf}{2kT}\right]
    ```

    with the quasiparticle current I(V) of this model. That is 4kT/R at zero voltage and low frequency, 2eI at high voltages, and right in between, also when
    V + hf/e lies beyond the gap and V does not. For a constant resistance it is the formula that `RTYPE=1` uses.
- **Leakage counts once.** G<sub>extra</sub> is what R0 adds to the leakage of the electrodes. It is treated as tunnelling and so has shot noise, as R0 has
  with `RTYPE=1`.
- **Approximation:** a digital filter of five second-order stages per current gives the noise this spectrum. It is within 1.5% for the model at the top of
  this page. With no leakage at all, near T = 0, it can be up to 8% off.

The other choices are simpler:

| `.option noise=` | Noise of the junction |
| --- | --- |
| none, only `.temp` | 4kTG, G = conductance below the gap at the plasma frequency, at any voltage |
| `quantum` | (2hf)·G·coth(hf/2kT) with the same G |
| `shot` | 2eI·coth(eV/2kT) with the current I(V) at the present voltage and no dependence on frequency. Below the voltage that corresponds to the plasma frequency, I/V is taken there |
| `quantum,shot` | the complete theory above |

Simulated spectra against the theory, for the model at the top of this page at 4.2 K with 0.025 ps steps, from 0 to 4.5 mV and 0.1 to 1.6 THz:

| Setting | Largest deviation |
| --- | --- |
| `.neb 5T`, known loss of the [bandwidth](noise_sources.md#bandwidth-and-timestep) included in the theory | 1.0% |
| `.neb 5T`, against the plain formula, up to 0.5 THz | −4% |
| the same, at 1.6 THz | −5% at 1 mV, −7.5% at 2.9 mV, −11% at 4.5 mV |
| `.neb 20T`, 0.0125 ps steps, at 2.6 and 4.5 mV, bandwidth included | 0.8% |

The factor sinc⁴ for the printed frequency is divided out in all rows. The rest of the loss with `.neb 5T` comes from the noise at f ± eV/h, which at 4.5 mV is noise
around 1.1 THz even for a slow signal. To reduce it, raise `.neb`.

There is no comparison with WRspice, whose manual lists the `noise` parameter of its tunnel junction model as unused.

## Accuracy

`regression::tunnel_theory`, `regression::tunnel_noise` and `regression::tunnel_solvers` check most of this with every build.

| Quantity | Compared with | Difference |
| --- | --- | --- |
| BCS amplitudes at T = 0 | elliptic integrals | < 10⁻⁹ |
| 8 exponentials at 4.2 K, up to twice the gap | the smoothed amplitudes | at most 0.0015 (12 exponentials: 0.0005) |
| Current at constant voltage, 0.025 ps steps | theory | < 0.15% of Ic |
| the same with steps of 0.1 ps | theory | < 0.8% of Ic |
| Current during a 0.45 ps voltage pulse, 0.05 ps steps | direct integration over the past | 0.12% of Ic (rms) |
| Domain solver | reference path (`-r`) | < 10⁻⁹ of the peak in typical circuits |

Delay per stage of a line of 30 shunted junctions (0.3 mA, 4 pH, biased at 75%), at 0.0125 ps, against WRspice 4.3.25:

| Model | WRspice | Josaic |
| --- | --- | --- |
| RCSJ, `RTYPE=1` | 1.6124 ps | 1.6123 ps |
| Tunnel junction, no added leakage | 1.6552 ps | 1.6554 ps |
| Tunnel junction, R0 = 160 Ω | 1.6908 ps | 1.6938 ps |

The last pair differs because WRspice estimates the leakage of the electrodes in another way, 458 Ω instead of 536 Ω.

### Parameters for WRspice

The same names do not mean the same. To describe a Josaic model to the tunnel junction model of WRspice (`level=3` there too),

- choose `tc` so that WRspice reports the wanted gap (`vg` cannot be set); 2.8 mV at 4.2 K takes `tc=9.4415`,
- set `tnom` and `deftemp` to T,
- set `icfct` to IC·RN/VG divided by (π/4)·tanh(eV<sub>g</sub>/4kT). For the model at the top of this page that is 0.7587.

## Run time

In four circuits of 2,000 to 5,700 junctions, runs with this model take [1.5 to 3.0 times as long](performance.md#junction-models) as with `RTYPE=1`.

The current of this model takes about four times the arithmetic of a sine. In the line above, extended to 300 junctions with
four pulses running along it, a run takes 0.085 s instead of 0.019 s. Circuits with more inductors, resistors and
lines per junction lose less. More exponentials cost more, and other numbers than 8 use a slower general loop.
Domains with a tunnel junction count as resting once their phases repeat to within 10⁻⁸ radians per step
(`tunnelRestTolerance` in the C++ API) instead of 10⁻¹², because the memory fades slowly.

Noise costs about as much on top as it does for the RCSJ model, except for `quantum,shot`, which needs more filters: runs with it take
[1.7 to 2.6 times as long](performance.md#junction-models) as with `RTYPE=1` and the same noise.

## Limits

- Both electrodes have the same gap.
- The noise treats the added leakage as tunnelling, and with thermal or quantum noise alone it is that of the leakage at the
  plasma frequency, see [Noise](#noise).
- Heating, sub-harmonic structures below the gap and the proximity effect are not part of the theory.
- With few exponentials and unusual T or SMF a fit can supply energy at some voltage. Such a model is refused, with
  the advice to raise NTERMS or SMF.

[^werthamer]: N. R. Werthamer, "Nonlinear self-coupling of Josephson radiation in superconducting tunnel junctions", Phys. Rev. 147, 255 (1966).
[^osz]: A. A. Odintsov, V. K. Semenov, A. B. Zorin, "Specific problems of numerical analysis of the Josephson junction circuits", IEEE Trans. Magn. 23, 763 (1987).
[^zorin]: A. B. Zorin, I. O. Kulik, K. K. Likharev, J. R. Schrieffer, "The sign of the interference current component in superconducting tunnel junctions", Sov. J. Low Temp. Phys. 5, 537 (1979).
[^aes]: V. Ambegaokar, U. Eckern, G. Schön, "Quantum dynamics of tunneling between superconductors", Phys. Rev. Lett. 48, 1745 (1982).
[^esa]: U. Eckern, G. Schön, V. Ambegaokar, "Quantum dynamics of a superconducting tunnel junction", Phys. Rev. B 30, 6419 (1984).
[^gulevich]: D. R. Gulevich, V. P. Koshelets, F. V. Kusmartsev, "Josephson flux-flow oscillator: The microscopic tunneling approach", Phys. Rev. B 96, 024515 (2017).
