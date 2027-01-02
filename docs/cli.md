# Command line

```sh
josaic [options] netlist.cir
```

Usually this is all you need:

```sh
josaic -o result.csv circuit.cir
```

`josaic --help` prints a short list of the options. A long option can have its value after `=` or after a space.

## Input and output

| Option | What it does |
|---|---|
| `-o FILE`, `--output FILE` | Writes the results to this file. The ending chooses the [format](output_files.md): `.csv`, `.dat` or `.raw`. Without `-o`, and without `.file` in the netlist, the table appears in the terminal |
| `-i`, `--input` | Reads the netlist from the standard input, up to `.end`, for example `josaic -i -o result.csv < circuit.cir` |
| `-m`, `--minimal` | No progress bars, and no table in the terminal |
| `-V LEVEL`, `--verbose LEVEL` | Tells more about the run. Level 1, also without a number, shows the random seed, the size of the circuit, [the engine](#which-engine-ran) and the timestep that was used. Level 2 adds the parameters, level 3 the netlist with all subcircuits expanded |
| `-v`, `--version` | Shows the version and ends |
| `-h`, `--help` | Shows the options and ends |

`-o` takes the next word as its file. So `josaic -o circuit.cir` does not simulate `circuit.cir`; it says `Unknown output type .CIR`. An `-o` at the
very end of the line writes `output.csv`. The result can never replace the netlist or a file that it includes.

## Calculation

| Option | What it does |
|---|---|
| `-A`, `--accuracy` | Uses the exact delays of [transmission lines](guide_lines.md) instead of rounding them to whole timesteps |
| `-j N`, `--threads N` | N threads share the work of the simulation. The results are the same. This helps long simulations of large circuits; where several threads are not faster, only one works. The default is 1. For many runs, [several simulations at a time](guide_python.md) are better. In version 1.0.0 it works only together with `-b` |
| `-a 0`, `--analysis 0` | Without a `.print` line, records the voltages of the nodes instead of their phases. The calculation is the same with `-a 1`, the default |

## To check a result

| Option | What it does |
|---|---|
| `-r`, `--reference` | Uses JoSIM's own method, without any shortcut. It is the slowest and the best one to compare with if a result looks wrong |
| `-b`, `--blocks` | Uses the [previous engine](performance.md#block-solver) of Josaic, which is slower. Like `-r`, it is there to check a result |
| `-c`, `--coupled-reduction` | For the previous engine: always eliminates coupled inductors. Otherwise Josaic decides. The fast engine ignores this option |
| `-s [NAME]`, `--sanity [NAME]` | An experimental check of a netlist made of cells: does each node connect exactly two of them? With the name of a subcircuit it looks inside that one. Can be given several times |

## Which engine ran?

Josaic chooses the engine itself. With `-V 1` there is either a line that begins with `Domains`, for the fast engine:

```text
Domains / groups / separators: 41 / 14 / 0
```

or the reason why it could not be used, for example

```text
Domain solver not used: controlled sources
```

[What runs on a slower engine](not_supported.md#what-runs-on-a-slower-engine) explains these reasons.

## What `-V 1` shows

Before the run come the seed and the size of the circuit, after it how the circuit was solved:

```text
RNG seed: 1231756354676447811
...
Solver unknowns: 17 / 1499
...
Domains / groups / separators: 33 / 12 / 17
Groups awake: 42.9227%
Steps with a junction beyond its gap: 0
Threads: 1, together in 0% of the steps
Effective timestep (s): 5.000000000000000152E-14
Computed samples: 13999
```

| Line | Meaning |
|---|---|
| `RNG seed` | The seed of this run. With it in `.option seed=` the same noise and the same spread come again |
| `Solver unknowns` | How many unknowns the engine solves together in each step, and how many JoSIM's method has |
| `Domains / groups / separators` | How many pieces the [fast engine](performance.md#domain-solver) cut the circuit into, in how many groups of up to four equal ones it calculates them, and how many unknowns connect them |
| `Groups awake` | The share of the work that was done. The rest was skipped, because nothing moved there |
| `Steps with a junction beyond its gap` | In these steps a junction was above its gap voltage. They take longer |
| `Threads` | How many threads `-j` allowed, and in how many steps they really shared the work |
| `Effective timestep` | The timestep that was used, in seconds. It is smaller than that of the netlist if [Josaic had to lower it](numerics.md#timestep-and-startup) |
| `Computed samples` | The number of timesteps, including the time before 0 in which the circuit settles |

The lines in between, from `Eliminated driven inductors` to `SIMD junctions`, belong to the previous engine (`-b`) and are 0 or `no` with the fast one.

## Exit code

0 means that the simulation finished and the table was written. After an error it is 255, and the message is in the standard error output. Scripts should
check this number. [Messages and warnings](messages.md) explains the messages.

## Old options

`-p` (parallel) and `-x` (solver) of JoSIM do not exist any more and give an error.
