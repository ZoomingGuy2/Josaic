# Running it from Python

Josaic is a program that reads a netlist and writes a table. So a script needs only three steps: change the text of the netlist, start the program,
and read the table. There is no Python package to install.

The file [sfqtools.py](examples/sfqtools.py) does these steps for all guides here. It needs only Python 3.8 or newer. Copy it next to your
netlists; it is short, and you may change it as you like.

## The shortest script

```python
from sfqtools import pulses, read, run

result = run(read("jtl.cir"))
print(pulses(result["time"], result["P(B1|X7)"]))
```

`result` is a dictionary with a list of numbers for each column. The names are those in the first line of the table: capital
letters, and a bar instead of the dot. With NumPy, `numpy.array(result["P(B1|X7)"])` makes an array of a column.

If Python does not find the program, tell it where it is, before you start the script:

```sh
export JOSAIC=~/josaic/bin/josaic
```

On Windows it is `$env:JOSAIC = "$HOME\josaic\bin\josaic.exe"` in PowerShell.

## The functions

| Function | What it does |
|---|---|
| `read("file.cir")` | The text of the netlist, up to `.end` and with its included files. You can add lines to it: `text + ".temp 4.2\n"` |
| `value(text, "BIAS")` | What stands after `BIAS=` in a `.param` or `.option` line, as text |
| `change(text, BIAS=0.9, seed=3)` | The netlist with other values in these lines |
| `run(text, "-A")` | Simulates the netlist, with these options, and returns the table. An error in the netlist becomes a Python error with the message of Josaic |
| `parallel(function, items)` | `[function(item) for item in items]`, but as many at a time as the computer has cores |
| `pulses(time, phase)` | The times of the SFQ pulses: when the phase passes π, 3π, and so on |
| `mean_voltage(time, phase)` | The mean voltage, from the change of the phase |

Everything that a script should change needs a name in the netlist, in a line such as `.param BIAS=1`.

## A sweep

This is the whole recipe: a function that gets one value, simulates and returns one number, and `parallel` with the list of values.

```python
--8<-- "squid_curves.py"
```

It is explained in the guide about [I-V curves and SQUIDs](guide_iv_squid.md). Others use the same recipe for [margins and yield](guide_margins.md) and for
[jitter and the grey zone](guide_noise.md).

## Good to know

- **Processes.** `parallel` runs one simulation for each core. To leave some cores free, set the environment variable
  `JOSAIC_PROCESSES`, for example to 4.
- **Seeds.** With noise or `.spread`, give each run its own seed: `change(text, seed=k)`. Then you can repeat any single run later.
- **Files.** The netlist goes to the program through its standard input (`-i`), and the table through a temporary file that is deleted at once. Nothing is
  left in your folder, and runs at the same time cannot disturb each other. Included files are read by `read`; the names of
  [waveform files](syntax.md#custom-waveform) count from the folder in which you start the script.
- **In a script of your own,** check the exit code of the program: 0 means that the table was written. Messages about errors go to the standard error output.

For very many small simulations, the start of the program and the text of the table become noticeable. The [C++ library](API.md) avoids both.
