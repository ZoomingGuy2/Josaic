# Jitter and errors from noise

Two lines in the netlist switch the thermal noise of all resistors and junctions on:

```text
.temp 4.2
.option seed=1
```

The seed chooses the random numbers: the same seed gives exactly the same run, another seed another one. A single run with noise says little. For a
number such as a jitter or an error rate you need many pulses, and that means many runs with different seeds.

**Settings.** For shunted junctions, as in RSFQ, nothing else is needed. For junctions without shunts add `.neb 5T` and use a timestep of
0.025 ps. The page [Noise](noise_sources.md) explains why, and which circuits also need quantum noise, shot noise or 1/f noise. These three kinds
came with version 1.1.0.

## Jitter of SFQ pulses

[jtl_jitter.cir](examples/jtl_jitter.cir) is the [JTL](ex_usage.md) with 20 junctions and a pulse every 50 ps:

```text
--8<-- "jtl_jitter.cir"
```

[jtl_jitter.py](examples/jtl_jitter.py) runs it 50 times with 50 seeds and compares when the pulses arrive. That makes 1,950 pulses:

```python
--8<-- "jtl_jitter.py"
```

```text
node     pulses   mean delay   jitter
P(N5)     1950      9.31 ps     82 fs
P(N10)    1950     18.89 ps    122 fs
P(N15)    1950     28.48 ps    151 fs
P(N20)    1950     38.23 ps    178 fs
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/guide_jitter-dark.png">
  <img class="figure" src="img/guide_jitter.png" alt="Left: distribution of the arrival times after 20 junctions. Right: jitter against the number of junctions, close to a square root">
</picture>

The jitter is the standard deviation of the arrival time. Each junction adds a random deviation of its own, so the jitter grows about as the square root
of the number of junctions.

**How sure is it?** The relative error of a standard deviation from N pulses is about 1/√(2N): 1.6% for 1,950 pulses.

## The grey zone of a comparator

A comparator decides at each clock pulse whether a current is above or below a threshold. Near the threshold noise decides, and the answer is
sometimes 1 and sometimes 0. This range is the grey zone.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/circuit_comparator-dark.svg">
  <img class="figure circuit" src="img/circuit_comparator.svg" alt="Circuit of the comparator: clock pulses arrive at two junctions in series, and the input current flows in between">
</picture>

[comparator.cir](examples/comparator.cir):

```text
--8<-- "comparator.cir"
```

[grey_zone.py](examples/grey_zone.py) counts how often the output is 1 for 21 input currents, with 1,010 decisions each:

```python
--8<-- "grey_zone.py"
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/guide_grey_zone-dark.png">
  <img class="figure" src="img/guide_grey_zone.png" alt="Share of ones against the input current: an S curve with a grey zone of 8.8 µA">
</picture>

```text
  -2 uA   288 of 1010   28.5%
  -1 uA   408 of 1010   40.4%
   0 uA   514 of 1010   50.9%
   1 uA   608 of 1010   60.2%
   2 uA   738 of 1010   73.1%
threshold -0.12 uA, sigma 3.53 uA, grey zone 8.85 uA
```

The shares follow the curve of a normal distribution with a standard deviation σ of 3.5 µA. The grey zone is usually given as the width of the tangent at 50%, which is √(2π)·σ.

## Rare errors

An error rate of 10⁻¹² cannot be counted: it would take more than 10¹² clock periods. Measure σ in the range where errors are frequent, as above, and
extrapolate. At a distance of 7σ from the threshold, here 25 µA, a normal distribution is wrong once in 10¹² decisions.

This assumes that the noise is still normally distributed far away from its middle. For junctions without shunts it
[does not hold for very rare events](noise_sources.md#what-is-not-modelled).

## Checks

- **Halve the timestep and double `.neb`.** Jitter or σ should stay the same within their statistical errors. In both examples of this page they do.
- **The same seed with another timestep is another noise.** Do not compare single pulses, only statistics.
- **Read the warnings.** Josaic tells you when [the settings lose noise](messages.md#noise).
- **Print little.** Two or three phases are enough to find pulses, and a coarse interval is no problem, because the time of a pulse is
  interpolated between the points. In the JTL above an interval of 0.1 ps changes the arrival times by less than 1 fs, and 0.5 ps by
  about 10 fs. [Long simulations](guide_long_runs.md) has more about that.
