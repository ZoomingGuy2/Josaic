# Josaic

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/banner-dark.svg">
  <img class="banner" src="img/banner-light.svg" alt="Josaic: fast simulation of superconducting circuits" width="100%">
</picture>

**Josaic simulates superconducting circuits over time.** You describe a circuit of Josephson junctions, inductors, resistors,
capacitors and transmission lines in a text file, the netlist. You get the voltages, currents and phases that you ask for
as a table, which any plotting program can read. It has no windows and no menus: a netlist goes in, a table comes out.

```sh
josaic -o result.csv my_circuit.cir
```

It works for RSFQ, AQFP, PCL, SQUIDs and everything else that is made of these parts. Josaic is a fork of
[JoSIM](https://github.com/JoeyDelp/JoSIM) by Johannes Delport with a new engine:
[typically 20 to 90 times faster](performance.md), with the same netlists, the same options and the same waveforms.

## Where to start

<div class="grid cards" markdown>

- **You are new here**

    [Install it](install.md), then [simulate your first SFQ pulse](first_simulation.md).
    Both together take about ten minutes.

- **You know JoSIM or WRspice**

    JoSIM netlists run as they are, others need a few changes:
    [what is the same and what is not](from_josim.md).

- **You have a question about a circuit**

    [Does the gate work?](guide_logic_cell.md) ·
    [What are its margins?](guide_margins.md) ·
    [How much jitter?](guide_noise.md) ·
    [I-V curves and SQUIDs](guide_iv_squid.md) ·
    [all guides](examples.md)

- **You look something up**

    [Options](cli.md) ·
    [Netlist syntax](syntax.md) ·
    [Output files](output_files.md) ·
    [Messages and warnings](messages.md) ·
    [What it cannot do](not_supported.md)

- **You want to know how far to trust the numbers**

    [Is my timestep small enough?](guide_timestep.md) ·
    [Accuracy](accuracy.md) ·
    [Noise](noise_sources.md)

- **You write programs**

    [Run it from Python](guide_python.md) ·
    [C++ library](API.md) ·
    [Build it yourself](DEVELOPMENT.md)

</div>

## What comes out

This is an SFQ pulse that runs through a line of eight junctions. The netlist has about 30 lines, and
[this guide](ex_usage.md) explains it.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/guide_jtl-dark.png">
  <img class="figure" src="img/guide_jtl.png" alt="An SFQ pulse at every second junction of a line: voltage and phase">
</picture>

## Credits and licence

Josaic is developed by Arda Caliskan at the [SPORT Lab](https://sportlab.usc.edu), University of Southern California.

Johannes Delport wrote JoSIM, under IARPA contract SuperTools (via the U.S. Army Research Office grant
W911NF-17-1-0120). Josaic is a fork of it that is maintained separately, so please report problems with Josaic
[to this project](https://github.com/ZoomingGuy2/Josaic/issues).

If you publish results, please cite the JoSIM paper,
[JoSIM — Superconductor SPICE Simulator](https://ieeexplore.ieee.org/document/8633946/), and name the version of
Josaic that you used; `josaic --version` shows it.

Josaic is free software under the [MIT license](https://github.com/ZoomingGuy2/Josaic/blob/master/LICENSE): you may use,
change and sell it, also as a part of other programs, as long as every copy contains the licence and the copyright notice.
Some components have [their own licenses](https://github.com/ZoomingGuy2/Josaic/blob/master/THIRD_PARTY_NOTICES.md).
