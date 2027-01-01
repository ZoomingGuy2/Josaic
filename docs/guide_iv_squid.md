# I-V curves and SQUIDs

Josaic simulates in time only; there is no command for direct current. An I-V curve is therefore a mean voltage over time. This guide
shows three ways to get one: the built-in command for a single junction, a slow ramp, and one run per point for any circuit.

## A single junction

[junction_iv.cir](examples/junction_iv.cir) does it in two ways at once, for a junction of 100 µA without a shunt:

```text
--8<-- "junction_iv.cir"
```

```sh
josaic -m -o ramp.csv junction_iv.cir
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/guide_junction_iv-dark.png">
  <img class="figure" src="img/guide_junction_iv.png" alt="Current against voltage: both ways agree, with a jump at 100 µA to 2.8 mV and a return at about 5 µA">
</picture>

**The command `.iv`** takes the name of a junction model, the largest current and the name of the output file. For each current it makes a run of its
own with a fresh junction, and averages the voltage. The currents go from 0 up to the largest, back, and then the same with the
other sign. The file `junction_iv.csv` appears next to the netlist, with the voltage first:

```text
V,I
1.019843e-14,5.000000e-06
1.434344e-13,1.000000e-05
...
2.816041e-03,1.050000e-04
```

It knows only the model: no shunt, no inductor, no noise. The netlist still needs a circuit and a `.tran` line, as every netlist does.

**The ramp** is a normal simulation in which the current rises to 200 µA in 5 ns and falls again. It works with any circuit. The numbers `10p 20p` at
the end of the `.tran` line print a value every 10 ps, averaged over a window of 20 ps, so that the fast oscillation of the junction disappears from
the table. If the ramp is too fast, corners get round and jumps come late; make it twice as slow and compare.

On the way up the junction switches at its critical current of 100 µA and jumps to 2.82 mV. On the way down it stays at the gap voltage and returns
to zero voltage only between 10 and 5 µA, because nothing damps it.

## A SQUID

Two shunted junctions in a loop, and a control line that couples magnetic flux into it:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/circuit_squid-dark.svg">
  <img class="figure circuit" src="img/circuit_squid.svg" alt="Circuit of the SQUID with two junctions, their shunts, the loop inductors and the control line">
</picture>

[squid.cir](examples/squid.cir):

```text
--8<-- "squid.cir"
```

**Flux.** `K1 LC L1 0.2` couples the control line to one arm of the loop. The mutual inductance is M = k·√(L₁·L₂) = 0.2·√(20 pH · 5 pH) = 2 pH, so
Φ₀/M = 1.034 mA put one flux quantum into the loop.

**Mean voltage.** The voltage of a running SQUID is a row of pulses. Its mean value follows from the phase, exactly and without a filter:
each turn of 2π is one flux quantum, so V = (Φ₀/2π)·Δφ/Δt. That is why the netlist prints `P(top)` only, and only
every 5 ps. The first nanosecond is left out, because the SQUID has to settle.

[squid_curves.py](examples/squid_curves.py) runs the netlist once for each point, several at a time:

```python
--8<-- "squid_curves.py"
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/guide_squid-dark.png">
  <img class="figure" src="img/guide_squid.png" alt="Left: I-V curves without flux and with half a flux quantum. Right: voltage against flux at 220 µA">
</picture>

- **Critical current.** Without flux the SQUID carries 200 µA without a voltage, both junctions together. With half a flux quantum it is only 100 µA.
- **V-Φ curve.** At a bias of 220 µA the voltage swings between 238 and 341 µV, with a period of one flux quantum.
- **The curves cross** at about 256 µA, because the loop inductance and the capacitance of the junctions form a resonator. Without
  the capacitance they do not cross. Such details appear by themselves, because the whole circuit is simulated.

Part of the output:

```text
flux/Phi0  V at 220 uA
   0.0000   237.6 uV
   0.2500   308.6 uV
   0.5000   340.5 uV
   0.7500   308.6 uV
   1.0000   237.7 uV
```

## Which way for what?

| You want | Use |
|---|---|
| The curve of a junction model | `.iv` |
| A curve with hysteresis, as in a measurement | A slow ramp in one run, because the circuit has to remember where it comes from |
| A curve of a circuit without hysteresis, or against flux or another value | One run per point, in parallel |
| The same with noise | One long run per point; the noise decides how long |

[Noise](noise_sources.md) rounds the corners of these curves, and [Flux noise and SQUIDs](squid_noise.md) has a worked example.
