# Transmission lines

**The delay of a line is rounded to whole timesteps, at least one, unless you add `-A`.** For one long line this hardly matters. For many
short ones in a row it can shift everything behind them. This guide shows how to use lines, when the rounding matters, and what to do.

## A pulse on a passive transmission line

[ptl.cir](examples/ptl.cir) sends an SFQ pulse through a line of 5 Ω and 8.3 ps, with a driver and a receiver from
[xor_cells.cir](examples/xor_cells.cir):

```text
--8<-- "ptl.cir"
```

`T1 b 0 c 0 Z0=5 TD=TLINE` is a line without losses. Its first two nodes are one end, the other two are the other end; the second node of each pair is the ground
conductor. `Z0` is the impedance and `TD` the delay. For lines of a centimetre or more, [losses](lossy_lines.md) are worth a look. A line that is not matched reflects a part of the pulse, and the simulation shows it.

## Rounding

At a timestep of 0.2 ps, the delay of 8.3 ps becomes 8.4 ps, and the pulse leaves the receiver 0.1 ps late: at 71.10 ps instead of 70.98 ps. At 0.1 or
0.05 ps the delay is a whole number of steps, and nothing is rounded.

It is different when a layout tool cuts a line into many pieces. [clock_line.cir](examples/clock_line.cir) has 40 pieces of 0.13 ps in a row, 5.2 ps in total:

```text
--8<-- "clock_line.cir"
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/guide_lines-dark.png">
  <img class="figure" src="img/guide_lines.png" alt="Delay of the whole line against the timestep: with rounding between 4 and 10 ps, with -A always 5.2 ps">
</picture>

At a timestep of 0.1 ps each piece takes 0.1 ps, and the whole line 4 ps. At 0.25 ps each piece takes a full step, and the line 10 ps. A smaller step
is not always better either: 0.05 ps makes 0.15 ps of each piece. Josaic warns you:

```text
W: Delays are rounded to whole timesteps of 0.1 ps. That makes 40 of 40 transmission lines more than 10% too long or too short, by 1.2 ps in total.
For example, T1|X1|X1 takes 0.1 ps instead of 0.13 ps. Along lines in series such errors add up.
A timestep of 0.01 ps (first value of .tran) keeps every line within 1%. So does the option -A, which uses the exact delays at any timestep.
```

## What to do

| | How | Price |
|---|---|---|
| **A timestep that divides the delays** | Here 0.13, 0.065 or 0.01 ps | More steps |
| **`-A`** | `josaic -A -o result.csv clock_line.cir` | Any timestep is right. Steps take longer if lines are shorter than one, up to about three times |
| **Rounder delays** | If you choose them yourself, use multiples of your timestep | None |

Three more things to know:

- With `-A`, the delay is exact, but a coarse step still draws a coarse pulse. [Check the timestep](guide_timestep.md) also with `-A`.
- A line shorter than half a timestep makes Josaic use a smaller timestep for the whole run. `-V 1` shows it as `Effective timestep`.
- The warning appears if the errors add up to more than 0.1 ps and more than one timestep. A single line that is off by half a step gives none.

The page [Accuracy](accuracy.md#transmission-lines) has the numbers for a circuit with 7,517 lines.
