# Coming from JoSIM or WRspice

## From JoSIM

**Netlists, options and output files are those of JoSIM 3.1.** In your scripts only the name of the program changes: `josaic`
instead of `josim-cli`. Both programs can be installed side by side. If another program insists on the old name,
[give it a link](install.md#timex-and-other-tools).

At the same timestep you get the same waveforms; the page [Accuracy](accuracy.md) has the measurements. What is new:

- **A faster engine**, which is used automatically whenever it can be. A few things in a netlist
  [rule it out](not_supported.md#what-runs-on-a-slower-engine), above all a missing `.print` line.
- **`-j`** shares a long simulation of a large circuit among [several threads](cli.md#calculation).
- **Two more junction models:** a [smooth gap](model_limits.md#smooth-gap) and the [microscopic theory](tunnel_junctions.md) of the tunnel current.
- **[Transmission lines with losses](lossy_lines.md)**, those of niobium by default.
- **More kinds of noise:** quantum noise, shot noise and 1/f noise, with [one more line](noise_sources.md) in the netlist.
- **`-A`** uses the exact delays of transmission lines instead of rounding them to whole timesteps. The
  [guide about lines](guide_lines.md) shows when that matters.
- **`-b` and `-r`** calculate the same circuit in another way, so that you can check a result that looks wrong. `-b` uses the
  [previous engine](performance.md#block-solver) of Josaic, and `-r` follows JoSIM's own method. Both are slower. If they give the same result,
  the new engine is not the cause.
- **Warnings** about [rounded line delays](messages.md#rounded-delays) and about
  [noise settings](messages.md#noise) that spoil a result.
- **A [C++ library](API.md)** keeps a circuit in memory and runs it again and again with other values, for margin searches and optimizers of your own.
- **Pi junctions** (`PHI=PI`) in a superconducting loop find their [spontaneous current](numerics.md#timestep-and-startup) by themselves.
- **Mistakes in a netlist** that used to go unnoticed are reported, such as [words without effect](messages.md#words-without-effect) or an impossible
  coupling factor.

Threads on the new engine, the two junction models, the additional noise with its warnings, and the reports of mistakes in a netlist came with
version 1.1.0, transmission lines with losses and pi junctions that start by themselves with version 1.2.0, and the library in its present form with
version 1.2.2. [Updating](compatibility.md) lists what changed from one version to the next.

JoSIM can calculate with voltages (`-a 0`) or with phases (`-a 1`). Josaic always uses phases, and `-a` only chooses what is recorded when a netlist has
no `.print` line.

The old options `-p` and `-x` do not exist any more. If you come from JoSIM 3.0 or older, [Updating](compatibility.md) also has what
changed since then.

Now that a run takes less time, the best use of it is usually [a smaller timestep](guide_timestep.md).

## From WRspice

The netlist language is close to that of WRspice, but it is a small part of it: components, subcircuits, parameters, one transient analysis and output.
There is no `.measure`, no `.dc` or `.ac` and no script language; do such things with
[a few lines of Python](guide_python.md). These are the changes that a typical netlist needs:

| In WRspice | In Josaic |
|---|---|
| The first line is a title | There is no title. Put a `*` in front of it |
| Comments at the end of a line after `$` or `;` | A comment needs a line of its own that begins with `*` or `#` |
| `.tran 1p 1n`: the first number is the interval of the output, and the program chooses its timestep | The first number **is the timestep**, for example `.tran 0.05p 1n 0 1p`. The fourth number is the interval of the output |
| `B1 1 0 jj1 ics=200u` | `B1 1 0 jj1 ic=200u`. `ic=` is the critical current here, not an initial state |
| `I1 0 1 100u ac 1` | `I1 0 1 100u`. `ac 1` has no effect, but up to version 1.0.0 it made 1 A of this source |
| `lser=`, `lsh=`, `vshunt=` on a junction or in a model | Write these inductors and shunt resistors as components of their own |
| `temp_k=4.2` on a junction | `temp=4.2` |
| `rtype=` 0 to 4 | `rtype=` 0, 1 or 2, with the [same smooth curve](model_limits.md#smooth-gap) for 2. The parameters `cct` and `icon` are ignored with a warning, like all unknown ones |
| `level=3`, the tunnel junction model | `level=3` too, but [the parameters differ](tunnel_junctions.md#parameters-for-wrspice) |
| Values that the model line leaves out | The defaults differ. Write all of `vg`, `icrit`, `cap`, `r0`, `rn` and `delv` |
| `.options`, `.ic`, `.global`, `.measure`, `.control` with `run` | Not known: take them out. Commands such as `.print` may stay in `.control` … `.endc` |
| `uic` after `.tran` | Is ignored. The circuit starts from zero, with [some time to settle](syntax.md#start-up) before time 0 |

The phase node of a junction, a third node before the name of its model, may stay: it is ignored. Ask for the
phase with `P(B1)` instead.

!!! warning "A title can become a component"
    `Buffer cell` in the first line gives the error `Invalid component declaration detected`. But if a title looks like a component,
    you get no message: `RSFQ 1 0 2` is a resistor named `RSFQ` of 2 Ω.

How well both programs agree after that is on the page [Accuracy](accuracy.md).
