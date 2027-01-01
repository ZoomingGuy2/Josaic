# First simulation

One Josephson junction that makes one SFQ pulse: the netlist, the run, the table and the picture. You need the program from
the page [Install](install.md); if it is not in your search path, write its full path instead of `josaic`.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/circuit_first_pulse-dark.svg">
  <img class="figure circuit" src="img/circuit_first_pulse.svg" alt="Circuit: a trigger and a bias current source, the junction B1 and its shunt R1 between node 1 and ground">
</picture>

## 1. The netlist

Save this as `first_pulse.cir`, or download [the file](examples/first_pulse.cir):

```text
--8<-- "first_pulse.cir"
```

Every line is one thing, and the order of the lines does not matter:

| Line | What it says |
|---|---|
| `* One Josephson …` | A comment. It needs a line of its own that begins with `*` or `#` |
| `.model nb jj(…)` | A kind of junction with the name `nb`: critical current 100 µA, capacitance 70 fF, gap voltage 2.8 mV, resistance 160 Ω below the gap and 16 Ω above it |
| `B1 1 0 nb` | A junction between node 1 and node 0, of the kind `nb`. The first letter of a name says what a component is: `B` is a junction |
| `R1 1 0 6.8` | A resistor of 6.8 Ω in parallel: the shunt |
| `IBIAS 0 1 PWL(…)` | A current source from ground into node 1. `PWL` lists pairs of time and value, with straight lines between them: 0 at the start, 70 µA from 5 ps on |
| `ITRIG 0 1 PWL(…)` | The trigger: a second current source, zero except between 30 and 34 ps |
| `.tran 0.05p 60p` | Simulate 60 ps in steps of 0.05 ps |
| `.print V(1) P(B1) I(ITRIG)` | What you want to see: the voltage of node 1, the phase of the junction and the current of the trigger |
| `.end` | The end |

Node 0 is always ground; all other nodes get any name or number you like. Values have the usual suffixes `f` `p` `n` `u` `m` `k`,
`meg` and `g`. Capital and small letters mean the same, so `M` is milli and not mega.

!!! warning "No title line"
    In some other programs the first line of a netlist is a title. Here it is read like every other line, so a title has
    to be a comment.

## 2. Run it

Open a terminal in the folder with the file:

```sh
josaic -o result.csv first_pulse.cir
```

`-o` is the output file. The program shows its version and a few progress bars; `-m` switches the bars off. If something is
wrong with the netlist, it says so in a message that begins with `E:`, and writes no table.
[Messages and warnings](messages.md) explains these.

## 3. The table

`result.csv` has a column for each thing you asked for, and a line for every timestep:

```text
time,"V(1)","P(B1)","I(ITRIG)"
0.000000e+00,0.000000e+00,0.000000e+00,0.000000e+00
5.000000e-14,3.106543e-07,3.146446e-05,0.000000e+00
...
3.390000e-11,1.006499e-03,5.092410e+00,5.000000e-06
3.395000e-11,1.012333e-03,5.245526e+00,2.500000e-06
3.400000e-11,1.010647e-03,5.398928e+00,0.000000e+00
...
```

Everything is in seconds, volts, amperes and radians. The largest voltage is 1.012 mV, at 33.95 ps.
[Output files](output_files.md) describes this and two other formats.

## 4. The picture

Any program that opens tables can plot this: a spreadsheet, MATLAB, Origin, gnuplot. With Python and matplotlib, save
[plot.py](examples/plot.py) next to your file and run

```sh
python3 plot.py result.csv
```

??? note "plot.py"
    ```python
    --8<-- "plot.py"
    ```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/guide_first_pulse-dark.png">
  <img class="figure" src="img/guide_first_pulse.png" alt="Trigger current, voltage and phase of the junction over time">
</picture>

- **Bias:** the current of 70 µA is 70% of the critical current, so the phase rests at arcsin 0.7 = 0.775 rad.
- **Trigger:** together with the bias it exceeds the critical current. The phase goes over the top, and the junction switches.
- **Pulse:** 1.01 mV high and 1.6 ps wide at half its height. Its area is 2.068 mV·ps, exactly one flux quantum.
- **After it:** the phase rests at 7.059 rad, which is 2π more than before. An SFQ pulse and a step of 2π in the
  phase are the same thing.

## 5. Change something

Edit the netlist, run it again and see what happens:

| Change | Result |
|---|---|
| `50u` instead of `70u` in the line `IBIAS` | No pulse. The same trigger is too weak now |
| `120u` instead of `70u` | More than the critical current: a pulse every 3.4 ps, without any trigger |
| `15` instead of `6.8` in the line `R1` | Too little damping: after the trigger the junction does not stop, and a pulse follows every 2.5 ps |

## Where to go from here

- [SFQ pulses in a JTL](ex_usage.md): eight junctions, subcircuits, and how to measure pulses and delays.
- [All guides and example files](examples.md): gates, margins, SQUIDs, AQFP, noise.
- [Netlist syntax](syntax.md): all components, sources and commands.
- [Is the timestep small enough?](guide_timestep.md): 0.05 ps is a good start for RSFQ circuits.
