# SFQ pulses in a JTL

A Josephson transmission line (JTL) passes an SFQ pulse on from junction to junction. This example shows how to build a
line from equal parts, how to make an input pulse, and how to find pulses and delays in the output.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/circuit_jtl-dark.svg">
  <img class="figure circuit" src="img/circuit_jtl.svg" alt="One section of the line: junction, shunt, bias current and an inductor on each side">
</picture>

## The netlist

[jtl.cir](examples/jtl.cir):

```text
--8<-- "jtl.cir"
```

**Subcircuits.** The lines between `.subckt jtl in out` and `.ends` describe one section with two terminals, `in` and `out`. A line like
`X2 n1 n2 jtl` places a copy between the nodes `n1` and `n2`. Names inside a copy belong to it alone. To print something inside,
write the name of the part, a dot and the name of the copy: `V(B1.X1)` is the voltage of junction `B1` in the copy `X1`.

**The input pulse.** A voltage source makes an SFQ pulse if its area is one flux quantum, Φ₀ = 2.0678 mV·ps. Here it is a triangle of 5 ps
and 827.13 µV: 5 ps · 827.13 µV / 2 = 2.0678 mV·ps. Its shape matters little, because the first junctions
form their own pulse from it. On a chip, a DC/SFQ converter does this job; the [guide about a logic cell](guide_logic_cell.md)
has one.

## What a pulse looks like

```sh
josaic -o jtl.csv jtl.cir
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/guide_jtl-dark.png">
  <img class="figure" src="img/guide_jtl.png" alt="Voltage and phase of junctions 1, 3, 5 and 7: voltage pulses of about 0.83 mV and steps of 2π, one after the other">
</picture>

**In the voltage** it is a peak, here 0.83 mV high. Height and width depend on the junctions and their shunts, but the area is
always one flux quantum. The small waves after it are the junction swinging back to rest; they are not pulses.

**In the phase** it is a step of 2π that stays. Before it, the phase is 0.775 rad, because the bias is 70% of the critical current:
arcsin 0.7 = 0.775. After it, the phase is 7.059 rad.

## Count and measure pulses

Use the phase, `P(…)`, for this, and not the voltage:

- **Count:** the number of pulses is the change of the phase divided by 2π.
- **Arrival time:** the time at which the phase passes π, the middle of the step. For the next pulse it is 3π, and so on.

Nothing has to be guessed, such as a threshold for the voltage, and small waves do no harm. The function `pulses` in
[sfqtools.py](examples/sfqtools.py) does it; [the guide about Python](guide_python.md) explains this file. With it, a few lines
give the arrival times ([jtl_delay.py](examples/jtl_delay.py)):

```python
--8<-- "jtl_delay.py"
```

```text
B1|X1 53.58 ps
B1|X3 57.28 ps
B1|X5 61.13 ps
B1|X7 64.96 ps
```

From junction 5 to 7 the pulse needs 3.8 ps, so each junction delays it by 1.9 ps.

The names in the output have a vertical bar, `B1|X1`, where you wrote a dot. Both mean the same.

## Next

- [A logic cell and its truth table](guide_logic_cell.md)
- [Jitter](guide_noise.md) of the same line at 4.2 K
- More circuits are in the folder [`test`](https://github.com/ZoomingGuy2/Josaic/tree/master/test) of the repository; the
  names of complete circuits begin with `ex_`.
