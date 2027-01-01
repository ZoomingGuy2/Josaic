# A logic cell and its truth table

An RSFQ gate stores the pulses at its inputs until the clock pulse comes; then it sends a pulse out, or none. This guide tests a
clocked exclusive-or gate (XOR) with all four pairs of inputs, first by eye and then with a short script. The script is also what
you need for [margins and yield](guide_margins.md).

| File | Content |
|---|---|
| [xor_cells.cir](examples/xor_cells.cir) | The gate, a DC/SFQ converter, a driver and a receiver for transmission lines |
| [xor.cir](examples/xor.cir) | The test: clock, data and what to print |
| [truth_table.py](examples/truth_table.py) | Checks the result. Needs [sfqtools.py](examples/sfqtools.py) in the same folder |

## The cells

The gate and the circuits around it come from
[`test/ex_mitll_xor_wr.cir`](https://github.com/ZoomingGuy2/Josaic/blob/master/test/ex_mitll_xor_wr.cir) by Lieze Schindler. Here the
values are rounded, and equal parts have become subcircuits.

??? note "xor_cells.cir (170 lines)"
    ```text
    --8<-- "xor_cells.cir"
    ```

Three things in it are worth copying:

- **Subcircuits with parameters.** `.subckt jgnd a SIZE=1 LG=0.2p` describes a shunted junction to ground, and the shunt is
  calculated from the size: `RS a s 6.86/SIZE`. A line such as `XJ1 1 jgnd SIZE=2` then gives a junction of 200 µA with the right shunt.
- **Named values.** All values of the gate stand in `.param` lines at its beginning, so you find them, and so does a script.
- **Factors for the margins.** Every bias current is multiplied by `BIAS`, every critical current by `JC` and every inductor
  by `IND`. All three are 1. To see what the gate does with 10% less bias, change a single number.

## The test

```text
--8<-- "xor.cir"
```

As on a chip, each signal goes through a DC/SFQ converter, a driver and a transmission line before it reaches the gate. Each rising edge of
the current at the input of a converter makes one SFQ pulse. `.include` reads the cells from the other file.

The last number of `.tran 0.05p 400p 0 0.2p` is the interval of the output. Josaic calculates every 0.05 ps and prints every fourth
value, which makes the table four times smaller.

## The result

```sh
josaic -o xor.csv xor.cir
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/guide_xor-dark.png">
  <img class="figure" src="img/guide_xor.png" alt="Voltages of clock, inputs and output over time, with the bits written above and below">
</picture>

The clock divides the time into periods (grey lines). A pulse at an input within a period is a 1, no pulse is a 0. The answer comes
after the clock pulse that ends the period: a pulse if exactly one of the inputs had one. The small waves in between are reflections on the lines.

## Let a script check it

```sh
python3 truth_table.py
```

```text
clock       a  b  output
 114.3 ps   0  0  0
 164.2 ps   0  1  1
 214.2 ps   1  0  1
 264.2 ps   1  1  0
 314.2 ps   0  0  0
 364.2 ps   0  0  0
correct
```

```python
--8<-- "truth_table.py"
```

The script finds the pulses as [steps of the phase](ex_usage.md#count-and-measure-pulses), so it needs `P(…)` of the four nodes in the
`.print` line. Then it counts, for each clock pulse, the input pulses before it and the output pulses after it.

!!! tip "Compare with the complete answer"
    The list `RIGHT` contains every clock pulse that has to come. A check such as "is every output pulse right?" would also be
    satisfied by a circuit in which nothing switches at all.

## With your own gate

Change three things: the cell, the pulses at its inputs, and `RIGHT`. If a gate fails, look at the phases of its junctions,
for example with `.print P(B1.XA1.XGATE)`: the path goes from the inside to the outside. A step of 2π in the wrong junction shows where the pulse went.
