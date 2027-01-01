# Is the timestep small enough?

**Start with 0.05 ps. Then halve the step once and look whether the result that you care about changes.** If it does not, the first step was
small enough.

The timestep is the first number after `.tran`. It is fixed for the whole run, and you choose it: Josaic does not adjust it to a wanted accuracy. A step that is too
large does not look wrong. The pulses are all there, but they arrive a little early or late.

## How the error behaves

Half the step makes a quarter of the error and takes twice the time. This is how far the pulse at the end of a [JTL](ex_usage.md) and at the output of an
[exclusive-or gate](guide_logic_cell.md) is off:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/guide_convergence-dark.png">
  <img class="figure" src="img/guide_convergence.png" alt="Error of the arrival time against the timestep, on logarithmic scales: from 0.02 fs at 0.00625 ps to about 14 to 26 fs at 0.2 ps">
</picture>

At 0.05 ps both are off by less than 5 fs. In the six test circuits on the page [Accuracy](accuracy.md), which are much larger, a step of 0.05 ps kept all pulses within 41 fs.

## Check your own circuit

The script [`timestep.py`](https://github.com/ZoomingGuy2/Josaic/blob/master/benchmarks/accuracy/timestep.py) does it for any netlist. It is a single file that needs
only Python. It runs the netlist at its own timestep and at smaller ones, and compares them with the smallest:

```sh
python3 timestep.py josaic xor.cir
```

| Timestep | Largest error | Largest pulse shift |
|---:|---:|---:|
| 0.05 ps | 29.1 µV, 24.5 mrad | 17.6 fs |
| 0.025 ps | 7.68 µV, 6.76 mrad | 5.47 fs |
| 0.0125 ps | 1.95 µV, 1.76 mrad | 1.39 fs |
| 0.00625 ps | 486 nV, 440 µrad | 0.343 fs |

This looks at all pulses in the output, so its numbers are larger than those in the picture, which are for a single one.

**What is good enough?** Compare the shift with the times that matter in your circuit. Setup and hold times are a few picoseconds, and the
[jitter](guide_noise.md) from noise is some 100 fs after 20 junctions. An error of 5 fs disappears in both.

## Four traps

- **Transmission lines.** Their delays are rounded to whole timesteps, so a smaller step is not always a better one. Take a step that divides the delays,
  or add `-A`. See [Transmission lines](guide_lines.md).
- **Noise.** Switch it off for this check. With another step the noise is another one too, and the runs differ by the jitter. How to check a run with noise is in
  [another guide](guide_noise.md#checks).
- **Gates that decide by a hair.** An AQFP gate with almost no input, or two pulses that arrive at the same time, can turn out one way at one step and the other way at
  the next. This is not an error of the timestep: the circuit itself is undecided there. See [Accuracy](accuracy.md#circuits-that-decide-by-a-hair).
- **The interval of the output is not the timestep.** `.tran 0.05p 1n 0 1p` calculates every 0.05 ps and prints every 1 ps. The result
  is as accurate as with every step printed.

## When Josaic changes the step

It takes a smaller step than you asked for in three cases, and `-V 1` shows it as `Effective timestep`:

- A junction turns by more than a fifth of a turn within one step. Then the whole run starts again with half the step.
- A transmission line is shorter than half a step.
- The interval of the output, the fourth number of `.tran`, is smaller than the step.

This keeps nonsense away, but it does not make the result accurate. If you ask for a step of 1 ps in a circuit with SFQ pulses, you typically get 0.25 ps.
