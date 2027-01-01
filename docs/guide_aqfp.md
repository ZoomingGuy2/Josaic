# AQFP buffers

An adiabatic quantum-flux parametron (AQFP) stores a bit as the direction of a current, and an alternating clock current switches it on and off.
This example is a chain of four buffers at 5 GHz with a clock of four phases.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/circuit_aqfp-dark.svg">
  <img class="figure circuit" src="img/circuit_aqfp.svg" alt="Circuit of one buffer: two junctions, their loop, the clock line, the inductor LQ and the coupled output">
</picture>

## The netlist

[aqfp.cir](examples/aqfp.cir):

```text
--8<-- "aqfp.cir"
```

- **The buffer.** The clock current in `LX` couples to both arms of the loop with opposite signs, `K1` and `K2`. It turns the one valley in
  the potential of the circuit into two. The small current at the input decides into which of them the circuit goes.
- **The state** is the current in `LQ`: positive for a 1, negative for a 0. A transformer, `KOUT`, passes it on to the next buffer.
- **The clock.** `SIN(AMP AMP 5g 0 0 -90)` is an offset, an amplitude, a frequency, a delay, a damping and a phase in degrees. So the current goes from 0 to
  1.5 mA and back. Each phase follows the one before by 90°, which is 50 ps.
- **Data.** ±5 µA at the input of the first buffer, one bit for each clock period of 200 ps.

## The result

```sh
josaic -o aqfp.csv aqfp.cir
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/guide_aqfp-dark.png">
  <img class="figure" src="img/guide_aqfp.png" alt="Clock currents, input data and the current in LQ of each buffer; the bits 1 0 1 1 0 move from buffer to buffer">
</picture>

While the clock of a buffer is on, its current is about ±90 to 100 µA, although only 5 µA came in. The bits 1 0 1 1 0 appear in each buffer 50 ps later
than in the one before.

[aqfp_bits.py](examples/aqfp_bits.py) reads the bits at the time when the clock current of each buffer is largest:

```python
--8<-- "aqfp_bits.py"
```

```text
data     1 0 1 1 0
buffer 1 1 0 1 1 0
buffer 2 1 0 1 1 0
buffer 3 1 0 1 1 0
buffer 4 1 0 1 1 0
```

From here on it goes as with any other gate: compare with the right bits, change a value, and you have [margins](guide_margins.md). The chain works for
clock amplitudes `AMP` between 0.65 and 0.9 mA, for example, and fails at 0.6 and at 1 mA.

## What is special about AQFP

- **Bits that hang on a hair.** The input current only has to choose a side. If it is almost zero, anything can make the choice: the
  bit before, the timestep, or a rounding error. With data of ±0.2 µA instead of ±5 µA this chain gives only ones. When a result depends on the
  timestep or on the solver (`-r`), look for such a gate; [Accuracy](accuracy.md#circuits-that-decide-by-a-hair) shows how. On a chip,
  [noise](guide_noise.md) makes this choice.
- **No shunts.** The junctions have little damping, and the fast swings after each decision are real. For simulations with noise they need
  [a smaller timestep and a larger bandwidth](noise_sources.md#bandwidth-and-timestep) than RSFQ circuits.
- **Long clock lines.** In large circuits the clock runs through thousands of short transmission lines, whose delays are rounded to whole
  timesteps. That adds up; see [Transmission lines](guide_lines.md).
- **Energy.** Below the gap voltage the heat in a junction is V²/R₀, with the resistance `r0` of its model. Print the voltages of the junctions, for
  example `V(B1.X1)`, and add this up over one clock period. The result is only as good as the value of `r0`.
