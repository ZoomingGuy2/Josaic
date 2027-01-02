# Margins and yield

**Margin:** how far can a value move before the circuit fails? **Yield:** how many chips work if all values are a little off at the same time?
Both need many runs of the same circuit with a check of the result. This guide uses the exclusive-or gate and the
[check of its truth table](guide_logic_cell.md#let-a-script-check-it) from the previous guide.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/guide_margins-dark.png">
  <img class="figure" src="img/guide_margins.png" alt="Left: range of each parameter in which the gate works. Right: share of working chips against the spread of all parts">
</picture>

## Margins

[margins.py](examples/margins.py) moves one value at a time and looks for the last whole percent at which the gate still works:

```python
--8<-- "margins.py"
```

```text
BIAS   -12%  +25%
JC     -19%  +15%
IND    -25%  +60%
IIN    -28%  +29%
ISTO   -60%  +60%
IMID   -42%  +39%
ICLK   -20%  +60%
IRES   -40%  +53%
IOUT   -60%  +60%
```

A 60 means 60% or more, because the script stops there. The gate tolerates 12% less and 25% more of all its bias currents, and the
weakest of the single currents are `ICLK` and `IIN`.

**How it works.** `read` gives the text of the netlist, `change` puts another number behind a name in a `.param` line, `run` simulates and returns the
columns of the output, and `parallel` keeps all processor cores busy. They are in [sfqtools.py](examples/sfqtools.py), and
[Running it from Python](guide_python.md) explains them. The search halves the range each time, so a margin takes six runs instead of 60.

!!! warning "A range can have holes"
    Halving assumes that a circuit which works at 20% also works at 10%. That is usual but not certain. Before you rely on a margin,
    check a few points inside, or simply all of them. In this gate there is no hole, but one island: with `IIN` it fails from −29% on
    and works again at exactly −32%.

## Yield

On a chip all values are off at once. Josaic has a command for this: `.spread 0.12` gives every junction, inductor, resistor and capacitor
a random deviation. The number is **three** standard deviations, so 0.12 means a standard deviation of 4%.
[monte_carlo.py](examples/monte_carlo.py) adds this line and counts how many of 200 chips work:

```python
--8<-- "monte_carlo.py"
```

```text
standard deviation   2%: 200 of 200 chips work
standard deviation   4%: 200 of 200 chips work
standard deviation   6%: 194 of 200 chips work
standard deviation   8%: 179 of 200 chips work
standard deviation  10%: 151 of 200 chips work
```

- **The seed is the chip.** With the same `seed=` the values are the same, so you can look at one failed chip again.
- **Local or chip-wide.** `.spread` gives each part its own deviation. A process also shifts all critical currents or all inductors of a chip together;
  for that, draw a common factor for `JC` and `IND` in Python and set it with `change`.
- **What varies:** the critical current of a junction, and with it its capacitance and resistances; the values of inductors, resistors and
  capacitors. Bias currents do not vary. `.spread 0.12 L=0.06` uses another number for inductors.
- **With version 1.0.0, write `area=` or `ic=` on every junction.** There, one that has neither gets no deviation.
  [Netlist syntax](syntax.md#spread) has all details.
- **How sure is it?** 194 of 200 is 97%, with a standard error of 1.2%. To find a failure in a thousand chips you need several thousand runs.

## Making it faster

- Print only what the check needs, at a coarse interval (the fourth number of `.tran`). Reading a long table in Python takes about as long as the simulation of a small gate.
- Run as many simulations at a time as you have cores; `parallel` does that.
- Choose the timestep with one run first: [is it small enough?](guide_timestep.md)
- For many thousands of runs, use the [C++ library](API.md#margin-scans-on-one-thread). It reads the netlist only once and keeps the results in memory. One run of this gate
  takes 3.4 ms with it, and 6.4 ms if the program starts each time.

For sweeps without a script of your own, there is a [helper program](sweeps.md).
