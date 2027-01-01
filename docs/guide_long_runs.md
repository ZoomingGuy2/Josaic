# Long simulations

For statistics, slow signals or a spectrum a run can take millions of timesteps. Then two things matter: print only what you need, and split the
work into several runs if you can.

## Print little

The size of the table, and with it the memory of the run, grows with the number of **printed** values, not with the number of timesteps. Two settings
keep it small:

```text
.tran 0.05p 400n 1n 1p
.print P(out)
```

- **The third and fourth number of `.tran`** are the start and the interval of the output: here nothing before 1 ns, then a value every 1 ps, although every
  0.05 ps is calculated. The accuracy of the calculation stays the same.
- **Only a few signals.** Usually one phase is enough. It tells you the number and the times of all pulses, and
  [the mean voltage](guide_iv_squid.md#a-squid).

A value takes about 13 characters in a CSV file. The [ring oscillator below](#example-a-ring-oscillator) with one phase needs 10 MB on disk and
45 MB of memory for 400 ns printed every 1 ps, and 208 MB on disk and 400 MB of memory if every step is printed.

- **Do not leave out the `.print` line.** Then every signal of the circuit is recorded, on a slower engine.
- **The fifth number of `.tran`**, a window for averaging, keeps every step in memory until the end.
- **A coarse interval is fine for pulses**, because their times are [interpolated](guide_noise.md#checks). For a spectrum it is not: faster signals and noise then
  appear at lower frequencies. Print more often there, or use the averaging window.

## Mind the seven digits

Every number in the output has seven digits. In a long run this is not always enough:

| Value | Last digit |
|---|---|
| Time from 100 ns to 1 µs | 0.1 ps |
| Time from 1 µs on | 1 ps |
| Phase after 1,000 pulses (6,283 rad) | 0.001 rad |
| Phase after 10,000 pulses (62,832 rad) | 0.01 rad |

With an interval of 1 ps or more the times are right up to 10 µs. With a finer one, neighbouring lines can show the same time; then count the lines
instead, because their interval is constant. RAW files have [one digit less](output_files.md).

For the difference between two phases print it directly, `P(a,b)`. It stays small, so all its digits count.

## Several short runs instead of a long one

Without [`-j`](cli.md#calculation), one simulation uses one processor core. For statistics, 20 runs with 20 seeds are as good as one run that is 20 times longer, and with 20 cores they finish 20 times
earlier. [Running it from Python](guide_python.md) shows how. A single long run is needed only when the slow behaviour itself is the question; if the circuit is large, `-j` then shares the work among several cores.

- **The table is written at the end of the run.** If you stop the program before, there is no output, and a run cannot be continued later. Another reason for shorter runs.
- **How long will it take?** Try a hundredth of the time. The time of a run is proportional to the number of steps, apart from the start.
- **`-m`** switches the progress bar off, for log files and scripts.
- **`-V 1`** shows whether the fast engine works and with which timestep. [What slows it down](not_supported.md#what-runs-on-a-slower-engine) is on another page.

## Example: a ring oscillator

Twenty junctions in a closed ring, with one flux quantum that runs round and round at 4.2 K. [ring.cir](examples/ring.cir) simulates 100 ns, which are two million steps:

```text
--8<-- "ring.cir"
```

A phase source closes the ring. Its step by 2π puts exactly one flux quantum into it, and as a source without resistance it changes nothing else.

[ring_period.py](examples/ring_period.py) takes the times of all passages from the phase of one node:

```python
--8<-- "ring_period.py"
```

```text
2596 turns, period 38.34 ps
jitter after   1 turns: 0.18 ps, from 2596 pieces
jitter after  10 turns: 0.57 ps, from 259 pieces
jitter after 100 turns: 1.82 ps, from 25 pieces
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/guide_ring-dark.png">
  <img class="figure" src="img/guide_ring.png" alt="How early or late the pulse is during 100 ns, in six runs with different seeds: random walks of up to 15 ps">
</picture>

The oscillator has no memory of its right time. Each turn adds its own deviation of 0.18 ps, so the pulse wanders further and further away, as the square root
of the number of turns. The six lines are six runs with different seeds.
