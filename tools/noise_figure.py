#!/usr/bin/env python3
"""Draw docs/img/noise.png and noise-dark.png: the noise of Josaic as dots, formulas and the solver in jitter.py as lines.

Uses the two scripts in benchmarks/accuracy. Needs matplotlib (see requirements-qualification.txt).
"""

import argparse
import math
import pathlib
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks" / "accuracy"))
import figure_colors
import jitter
import noise

FREQUENCIES = np.arange(0.05, 1.5, 0.1)  # THz
VOLTAGES = np.arange(0, 2.7, 0.2)  # mV
CRITICAL, BIAS = (50e-6, 200e-6), np.arange(0.9, 1.105, 0.01)  # A, and in units of the critical current
PRODUCT = 0.5e-3  # critical current times shunt, in V
JITTER = [("JTL", "thermal"), ("JTL", "quantum"), ("unshunted", "thermal"), ("unshunted", "quantum")]
ALL = tuple(range(21))  # junctions to show, counted from the one where the time starts
SOME = (0, 1, 2, 3, 4, 5, 7, 10, 13, 16, 20)


def measure(job):
    binary, what, *rest = job
    with tempfile.TemporaryDirectory(prefix="josaic-noise-") as folder:
        bench = noise.Bench(binary, folder)
        if what == "resistor":
            return [value * 1e24 for value, _ in bench.resistor(10, 4.2, FREQUENCIES * 1e12, rest[0])]
        if what == "junction":  # slow noise, averaged over several frequencies
            model = ".model barrier jj(rtype=1, vg=2.8m, delv=0.1m, icrit=1e-12, r0=160, rn=16, cap=0)"
            _, results = bench.spectrum("junctions", model, "B{0} {0} 0 barrier", rest[1] * 1e-3, rest[0], np.arange(0.1, 0.9, 0.1) * 1e12)
            return np.mean([value for value, _ in results]) * 1e24
        critical, bias = rest
        return bench.rounded_voltage(critical, PRODUCT / critical, bias * critical)[0] / PRODUCT


def travel(job):
    which, binary, name, kinds, seed = job
    line = jitter.LINES[name]
    line = dict(line, show=[line["show"][0] + k for k in (ALL if which == "solver" else SOME)])
    step = 0.05e-12 if name == "JTL" else 0.025e-12
    if which == "solver":
        return jitter.independent(line, kinds, 100, seed)
    return jitter.josaic(binary, line, kinds, 100, seed, step, "5T")[0]


def measurements(binary, jobs, batches):
    """The points of the four panels."""
    with ProcessPoolExecutor(jobs) as pool:
        go = lambda *job: pool.submit(measure, (binary, *job))
        resistor = [go("resistor", quantum) for quantum in (False, True)]
        junction = [[go("junction", kinds, v) for v in VOLTAGES] for kinds in ("thermal", "shot")]
        curves = [[go("curve", critical, bias) for bias in BIAS] for critical in CRITICAL]
        pulses = [[[pool.submit(travel, (which, binary, name, kinds, seed)) for seed in range(1, batches + 1)]
                   for which in ("solver", "josaic")] for name, kinds in JITTER]
        return ([r.result() for r in resistor], [[v.result() for v in row] for row in junction],
                [[v.result() for v in row] for row in curves],
                [[jitter.spread([p.result() for p in part]) * 1e15 for part in both] for both in pulses])


def draw(resistor, junction, curves, spread, colors, output):
    figure_colors.use(colors)
    plt.rcParams["axes.titlesize"] = 10.5
    thermal, quantum_color, shot_color = colors.first, colors.second, colors.third
    figure, axes = plt.subplots(2, 2, figsize=(8, 6.4))
    for ax in axes.flat:
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.grid(axis="y", color=colors.grid, linewidth=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(length=0)
    dots = dict(linestyle="none", marker="o", markersize=5.6, markeredgewidth=0.9, zorder=3, clip_on=False)
    line = dict(linewidth=1.8, solid_capstyle="round", zorder=2)

    ax = axes[0, 0]
    ax.set_title("Resistor of 10 Ω", loc="left")
    f = np.linspace(0, 1.5, 200)
    for quantum, color, points in zip((False, True), (thermal, quantum_color), resistor):
        ax.plot(f, [noise.resistor(10, 4.2, x * 1e12, quantum) * 1e24 for x in f], color=color, **line)
        ax.plot(FREQUENCIES, points, color=color, **dots)
    ax.set(xlabel="Frequency (THz)", ylabel="Current noise (pA²/Hz)", xlim=(0, 1.5), ylim=(0, 210), xticks=(0, 0.5, 1, 1.5))

    ax = axes[0, 1]
    ax.set_title("Unshunted junction, 160 Ω below the gap", loc="left")
    v = np.linspace(0, 2.6, 200)
    for shot, color, points in zip((False, True), (thermal, shot_color), junction):
        excess = [noise.x_coth(noise.E * x * 1e-3 / (2 * noise.K * 4.2)) if shot else 1 for x in v]
        ax.plot(v, noise.resistor(160, 4.2, 0, False) * 1e24 * np.array(excess), color=color, **line)
        ax.plot(VOLTAGES, points, color=color, **dots)
    ax.set(xlabel="Voltage (mV)", ylabel="Current noise (pA²/Hz)", xlim=(0, 2.6), ylim=(0, 6), xticks=(0, 0.5, 1, 1.5, 2, 2.5))

    ax = axes[1, 0]
    ax.set_title("Shunted junctions near the critical current", loc="left")
    i = np.linspace(0.9, 1.1, 201)
    ax.plot(i, np.sqrt(np.maximum(i ** 2 - 1, 0)), color=colors.muted, linewidth=1.2, linestyle=(0, (5, 3)), zorder=1)
    for critical, points in zip(CRITICAL, curves):
        ax.plot(i, [noise.rounded_voltage(critical, PRODUCT / critical, x * critical, 4.2) / PRODUCT for x in i], color=thermal, **line)
        ax.plot(BIAS, points, color=thermal, **dots)
    for text, x, y, to in (("50 µA", 0.972, 0.13, (0.9925, 0.088)), ("200 µA", 1.024, 0.1, (1.0015, 0.085)),
                           ("without noise", 1.024, 0.045, (1.001, 0.045))):
        ax.annotate(text, to, (x, y), va="center", ha="right" if x < 1 else "left", fontsize=9,
                    arrowprops=dict(arrowstyle="-", color=colors.muted, linewidth=0.8, shrinkA=2, shrinkB=0))
    ax.set(xlabel="Current / critical current", ylabel="Voltage / (critical current × shunt)", xlim=(0.9, 1.1), ylim=(0, 0.5),
           xticks=(0.9, 0.95, 1, 1.05, 1.1), yticks=(0, 0.1, 0.2, 0.3, 0.4, 0.5))

    ax = axes[1, 1]
    ax.set_title("Jitter of SFQ pulses in a line of junctions", loc="left")
    for (_, kinds), (solver, josaic) in zip(JITTER, spread):
        color = quantum_color if kinds == "quantum" else thermal
        ax.plot(ALL[1:], solver, color=color, **line)
        ax.plot(SOME[1:], josaic, color=color, **dots)
    ax.text(10.5, 126, "shunted", ha="right", fontsize=9)
    ax.text(14.6, 63, "unshunted", fontsize=9)
    ax.set(xlabel="Junctions passed", ylabel="Jitter (fs)", xlim=(0, 20), ylim=(0, 170),
           xticks=range(0, 21, 5), yticks=(0, 50, 100, 150))

    kinds = [Line2D([], [], color=color, label=label, linewidth=6) for color, label in
             ((thermal, "Thermal noise at 4.2 K"), (quantum_color, "With quantum noise"), (shot_color, "With shot noise"))]
    marks = [Line2D([], [], color=colors.muted, label="Josaic", **dots),
             Line2D([], [], color=colors.muted, label="Exact formula; for the jitter, the short Python solver in jitter.py", **line)]
    for handles, height in ((kinds, 1.0), (marks, 0.962)):
        figure.add_artist(figure.legend(handles=handles, loc="upper left", ncols=3, frameon=False, handlelength=1.4,
                                        bbox_to_anchor=(0.005, height), columnspacing=1.6, handletextpad=0.6))
    figure.tight_layout(rect=(0, 0, 1, 0.92), h_pad=1.8, w_pad=2.0)
    figure.savefig(figure_colors.path(output, colors), dpi=200)
    plt.close(figure)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("binary", type=noise.program, help="josaic, or the path to it")
    parser.add_argument("--jobs", type=int, default=4, help="processes at a time (default: 4)")
    parser.add_argument("--batches", type=int, default=100, help="hundreds of pulses per line for the jitter (default: 100)")
    parser.add_argument("--output", type=pathlib.Path, default=ROOT / "docs" / "img" / "noise.png")
    args = parser.parse_args()
    points = measurements(args.binary, args.jobs, args.batches)
    for colors in (figure_colors.LIGHT, figure_colors.DARK):
        draw(*points, colors, args.output)


if __name__ == "__main__":
    main()
