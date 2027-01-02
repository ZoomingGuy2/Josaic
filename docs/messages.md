# Messages and warnings

A message that begins with `E:` is an error: the simulation stops, no table is written, and the exit code is 255. One that begins with `W:` is a warning: the run
goes on, but the result may not be what you want. The word behind it is the part of the program, such as `Input` or `Components`.

Messages show the netlist in capital letters, because capital and small letters mean the same.

## The program waits and does nothing

```text
W: Command Line Interface
No input file was specified.
Continuing by reading from standard input.
```

No netlist was given, so Josaic waits for one from the keyboard. Stop it with Ctrl+C. A frequent cause is `-o` right before the netlist: `-o` takes the next word as the name
of the output.

## Errors in the netlist

<div class="messages" markdown>

| Message | Usual cause |
|---|---|
| `Invalid component declaration detected.` `Infringing line: MY CIRCUIT` | A title. Put `*` in front of it. Otherwise a component with a missing node or value |
| `Unknown device type` | A line begins with a letter that stands for no component |
| `The control "OPTIONS" is not known.` | A command of another program. [These are known](syntax.md#control-commands); the one for options is `.option` |
| `Bad model definition found.` `… has no meaning with LEVEL=3` | The [microscopic tunnel junction model](tunnel_junctions.md#parameters) follows the gap from the theory and does not take this parameter |
| `The specified model is not defined.` `Missing model: ICS=200U` | The last word of a junction that is not a known parameter counts as the name of its model. Here `ics=` should be `ic=`. Otherwise the `.model` line is missing or in another subcircuit |
| `No junction model is specified` | The name of the model is missing |
| `Duplicate label R1 detected.` | Two components have the same name |
| `The following variables were not found/defined.` | A name in an expression without a `.param` line, or a spelling mistake |
| `Invalid or incomplete expression` | A mistake in an expression, such as a missing number |
| `Mismatched parenthesis in expression` | One parenthesis too many or too few |
| `Missing parameter declaration in: R1 1 0 {2*RX` | A brace that is not closed, or a `.param` line without `name=value` |
| `Model parameter has non-closing parenthesis.` | The `)` at the end of a `.model` line is missing |
| `There is no waveform called PULS.` | A spelling mistake. The message lists the waveforms that exist |
| `The values of PWL have to be in parentheses.` | They are missing, or not closed: `PWL(0 0 10p 1m)` |
| `Total arguments specified do not match the required for SIN.` `Total values specified do not match the timesteps specified.` | A waveform has too few or too many values. The message shows how it is written |
| `Invalid PWL/PWS parameters. Times must not decrease` | Two points are in the wrong order. Often one of the times lacks its unit |
| `CUS waveform file was not found.` | The name of the file counts from the folder of the netlist |
| `Invalid noise source parameters.` | `.temp` is negative, or `.neb` is not above zero |
| `The IO of line "X1" does not match the subcircuit IO.` | The copy of a subcircuit has more or fewer nodes than its definition |
| `The subcircuit in the following line was not found` | The definition is missing, or an `.include` |
| `Missing subcircuit io.` | A `.subckt` line names no nodes |
| `Recursive subcircuit dependency detected.` | A subcircuit contains itself, directly or through another one |
| `Cyclic include:` | A file includes itself, directly or through another one |
| `The coupling factor must lie between -1 and 1.` | An impossible value in a `K` line |
| `Invalid definition for transmission line found.` | `TD=` or `Z0=` is missing, not above zero, or has a space beside the `=` |
| `Missing inductor L1` | A `K` line names an inductor that does not exist. One inside a copy of a subcircuit is `L1|X1` here, with a bar and not with a dot |
| `Unknown device/node 100` | A `.print` line asks for something that does not exist. For a part inside a subcircuit write `V(B1.X1)`; `-V 3` shows all names |
| `Unknown plot type V(1,` | A space inside a request. Write `V(1,2)` |
| `Unknown plot type +`, `Invalid request for output found.` | A calculation with signals. Only differences are possible: `V(1,2)` |
| `No simulation type specified.` | There is no `.tran` line |
| `Invalid transient analysis specified.` | A step or a time that is not positive, or too many steps |
| `Missing main design in netlist.` | An `.ends` is missing, or there are only subcircuits, or only `.iv` |
| `Input file … cannot be found or opened.` | A spelling mistake in the name, or the terminal is in another folder |
| `Unknown output type .CIR.` | `-o` was followed by the netlist. Write the name of the output after it |
| `Cannot open the requested file for output.` | The folder of the output does not exist, or you are not allowed to write there |

</div>

## Matrix is singular

```text
E: Simulation
Matrix is singular. Matrix will have no solution.
Please check the components in the netlist.
```

The circuit has no unique solution. Look for

- **a part without a connection to ground**, often behind coupled inductors. Connect one of its nodes to ground, or through a large resistor
  ([example](squid_noise.md#a-floating-flux-line));
- **two voltage or phase sources in parallel**;
- **a wrong node name**: it splits the circuit into two parts.

## Words without effect

```text
W: Components
These words in the netlist have no effect:
R1: "* RX" (used: 2)
Expressions with spaces need braces, {2 * RX}. Attributes have no spaces, TEMP=4.2. Comments need a line of their own.
```

Something stands behind the value of a component that is not part of it, and the value that was used is in parentheses. Usually it is an expression with
spaces or a comment at the end of the line. If the value is right, the result is right too.

## Unknown model parameter

```text
W: Model
Unknown model parameter specified.
Model line: .MODEL NB JJ(RTYPE=1, CCT=1, ICON=10M, ...)
The parameter:  CCT
Continuing with default model parameters.
```

Only the named parameter is ignored; all others count. `cct` and `icon` come from WRspice netlists and can go. Any other name may be a spelling mistake, and then the
model uses its default. [These parameters exist](syntax.md#model).

## Rounded delays

```text
W: Delays are rounded to whole timesteps of 0.1 ps. That makes 40 of 40 transmission lines more than 10% too long or too short, by 1.2 ps in total.
For example, T1|X1|X1 takes 0.1 ps instead of 0.13 ps. Along lines in series such errors add up.
A timestep of 0.01 ps (first value of .tran) keeps every line within 1%. So does the option -A, which uses the exact delays at any timestep.
```

Take the timestep that it suggests, or add `-A`. The [guide about lines](guide_lines.md) explains both.

## Lines too short for losses

```text
W: Lines shorter than 2.5 timesteps have no losses. That leaves out those of 2 of 14 transmission lines.
The shortest one, T4, takes 0.15 ps, at a timestep of 0.1 ps. The losses of such a line are small, but they add up if many are in series.
```

These lines have a model with [losses](lossy_lines.md), but are calculated as ideal ones. Use a smaller timestep, or put short pieces in series together into one line.

## Noise

Since version 1.1.0, Josaic looks at the settings before a run with noise starts.

<div class="messages" markdown>

| Warning | What to do |
|---|---|
| `Noise comes out too weak in 24 of 32 junctions.` | These junctions have little damping, and the bandwidth or the timestep cuts off most of their noise. Use the values that the warning suggests |
| `The bandwidth of the noise is too small for 2 of 2 junctions.` | `.neb` is smaller than the frequencies to which the junctions react. Use the suggested value, unless the small bandwidth is on purpose |
| `The noise of R1 is that of a temperature of 4200 kelvin.` | `4.2K` means 4.2 · 1000. Write the temperature without a unit: `.temp 4.2` |
| `There is no noise, because .option noise= only chooses its kind` | Add `.temp 4.2` |

</div>

[Bandwidth and timestep](noise_sources.md#bandwidth-and-timestep) has the background.

## Other warnings

| Warning | Meaning |
|---|---|
| `Subcircuit … contains controls.` | Commands such as `.tran` or `.print` inside a subcircuit are ignored. `.param` and `.model` are allowed there |
| `Subcircuit … already exists.` and `Expression duplication` | A subcircuit or a parameter is defined twice. The last definition counts |
| `The first time of a PWL or PWS source is 1P instead of 0.` | Until then the source has its first value |
| `SIN amplitude is 0.0`, `NOISE amplitude is 0.0` | The source does nothing. This appears with `-V 1` only |

## Mistakes without a message

Some mistakes look like a correct netlist, so nobody warns you:

- **A title that looks like a component:** `RSFQ 1 0 2` is a resistor.
- **Units:** `5F` is 5 femtofarad, `1M` is one thousandth. A million is `1MEG`.
- **A timestep that is too large** gives a plausible but shifted result. [Check it once](guide_timestep.md).

**Version 1.0.0** also says nothing about these, which later versions report or do right:

- **A misspelt waveform,** such as `PULS(…)`, makes the program crash.
- **The last word of a constant source is its value.** `I1 0 1 DC 100u * about 70` is a current of 70 A.
- **Spaces in an expression:** `R1 1 0 2 * RX` is a resistor of 2 Ω. Write `2*RX`.
- **A coupling factor above 1** in a `K` line is accepted, although it is impossible.
- **Perfect coupling:** with a factor of exactly 1 or -1, results can be wrong. Use `-b`, or a factor such as 0.9999.
- **Junctions without a random deviation:** `.spread` works only for junctions that have `area=` or `ic=`.
