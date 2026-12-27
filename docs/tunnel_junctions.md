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

$$I(t)=\frac{V}{R_N}+\int_0^\infty\!\Big\{I_p\,j_p(u)\big[\sin\theta(t)\cos\theta(t-u)+\cos\theta(t)\sin\theta(t-u)\big]
+I_q\,j_q(u)\big[\sin\theta(t)\cos\theta(t-u)-\cos\theta(t)\sin\theta(t-u)\big]\Big\}\,du$$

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

## Accuracy

`regression::tunnel_theory` and `regression::tunnel_solvers` check most of this with every build.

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

The current of this model takes about four times the arithmetic of a sine. In the line above, extended to 300 junctions with
four pulses running along it, a run takes 0.057 s instead of 0.018 s. Circuits with more inductors, resistors and
lines per junction lose less. More exponentials cost more, and other numbers than 8 use a slower general loop.
Domains with a tunnel junction count as resting once their phases repeat to within 10⁻⁸ radians per step
(`tunnelRestTolerance` in the C++ API) instead of 10⁻¹², because the memory fades slowly.

## Limits

- Both electrodes have the same gap.
- Shot noise (`.option noise=shot`) leaves these junctions out. Their thermal and quantum noise are those of the
  leakage at the plasma frequency.
- Heating, sub-harmonic structures below the gap and the proximity effect are not part of the theory.
- With few exponentials and unusual T or SMF a fit can supply energy at some voltage. Such a model is refused, with
  the advice to raise NTERMS or SMF.

[^werthamer]: N. R. Werthamer, "Nonlinear self-coupling of Josephson radiation in superconducting tunnel junctions", Phys. Rev. 147, 255 (1966).
[^osz]: A. A. Odintsov, V. K. Semenov, A. B. Zorin, "Specific problems of numerical analysis of the Josephson junction circuits", IEEE Trans. Magn. 23, 763 (1987).
[^zorin]: A. B. Zorin, I. O. Kulik, K. K. Likharev, J. R. Schrieffer, "The sign of the interference current component in superconducting tunnel junctions", Sov. J. Low Temp. Phys. 5, 537 (1979).
[^gulevich]: D. R. Gulevich, V. P. Koshelets, F. V. Kusmartsev, "Josephson flux-flow oscillator: The microscopic tunneling approach", Phys. Rev. B 96, 024515 (2017).
