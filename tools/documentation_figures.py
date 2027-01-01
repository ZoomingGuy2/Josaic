#!/usr/bin/env python3
"""Draw the pictures of the guides in docs/: the circuits, and the results of the examples in docs/examples.

Runs the examples with the given program, so the pictures always show what the pages say. Draws each one for light
and for dark pages. Needs matplotlib and NumPy.
"""

import argparse
import math
import os
import pathlib
import shutil
import sys
import tempfile
from statistics import mean, stdev

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle

import figure_colors

ROOT = pathlib.Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "docs" / "examples"
colors = figure_colors.LIGHT
LINE = dict(linewidth=1.5, solid_capstyle="round", solid_joinstyle="round")
DOTS = dict(linestyle="none", marker="o", markersize=5.6, markeredgewidth=0.9, zorder=3, clip_on=False)


# ---------------------------------------------------------------- circuits

class Sketch:
    """A circuit diagram. Coordinates are in units of 0.5 inch."""

    def __init__(self, width, height):
        self.figure = plt.figure(figsize=(width / 2, height / 2))
        self.ax = self.figure.add_axes([0, 0, 1, 1])
        self.ax.set(xlim=(0, width), ylim=(0, height), aspect="equal")
        self.ax.axis("off")

    def wire(self, *points):
        self.ax.plot(*zip(*points), color=colors.ink, linewidth=1.3, solid_capstyle="round", solid_joinstyle="round", zorder=1)

    def text(self, x, y, text, ha="left", va="center", color=None, size=10):
        self.ax.text(x, y, text, ha=ha, va=va, color=color or colors.ink, fontsize=size)

    def dot(self, x, y, name="", dx=0.14, dy=0.2, ha="left"):
        self.ax.add_patch(Circle((x, y), 0.07, color=colors.ink, zorder=3))
        self.text(x + dx, y + dy, name, color=colors.muted, ha=ha)

    def ground(self, x, y):
        for k, half in enumerate((0.28, 0.18, 0.08)):
            self.wire((x - half, y - 0.11 * k), (x + half, y - 0.11 * k))

    def _part(self, start, end, length, label, side):
        """The wires to a part in the middle between two points. Returns its place and direction."""
        (x0, y0), (x1, y1) = start, end
        distance = math.hypot(x1 - x0, y1 - y0)
        ux, uy = (x1 - x0) / distance, (y1 - y0) / distance
        cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
        self.wire(start, (cx - ux * length / 2, cy - uy * length / 2))
        self.wire((cx + ux * length / 2, cy + uy * length / 2), end)
        if abs(ux) > abs(uy):
            self.text(cx, cy + 0.42 * side, label, ha="center", va="bottom" if side > 0 else "top")
        else:
            self.text(cx + 0.42 * side, cy, label, ha="left" if side > 0 else "right")
        return cx, cy, ux, uy

    def inductor(self, start, end, label="", side=1, bumps=4):
        length = 0.28 * bumps
        cx, cy, ux, uy = self._part(start, end, length, label, side)
        t = np.linspace(0, bumps * math.pi, 40 * bumps)
        along = (t / math.pi / bumps - 0.5) * length
        out = 0.17 * np.abs(np.sin(t))
        self.ax.plot(cx + ux * along - uy * out, cy + uy * along + ux * out, color=colors.ink, linewidth=1.3, zorder=2)

    def resistor(self, start, end, label="", side=1):
        cx, cy, ux, _ = self._part(start, end, 0.8, label, side)
        width, height = (0.8, 0.3) if abs(ux) > 0.5 else (0.3, 0.8)
        self.ax.add_patch(Rectangle((cx - width / 2, cy - height / 2), width, height, fill=False, edgecolor=colors.ink, linewidth=1.3))

    def junction(self, start, end, label="", side=1):
        cx, cy, *_ = self._part(start, end, 0, label, side)
        for sign in (-1, 1):
            self.ax.plot([cx - 0.2, cx + 0.2], [cy - 0.2 * sign, cy + 0.2 * sign], color=colors.first, linewidth=2.2,
                         solid_capstyle="round", zorder=3)

    def current(self, start, end, label="", side=1):
        """A current source; the arrow points from start to end."""
        cx, cy, ux, uy = self._part(start, end, 0.76, label, side * 1.15)
        self.ax.add_patch(Circle((cx, cy), 0.38, fill=False, edgecolor=colors.ink, linewidth=1.3))
        self.ax.annotate("", (cx + 0.25 * ux, cy + 0.25 * uy), (cx - 0.25 * ux, cy - 0.25 * uy),
                         arrowprops=dict(arrowstyle="-|>", color=colors.ink, linewidth=1.2, shrinkA=0, shrinkB=0, mutation_scale=9))

    def voltage(self, start, end, label="", side=1):
        """A voltage source; + is at start."""
        cx, cy, ux, uy = self._part(start, end, 0.76, label, side * 1.15)
        self.ax.add_patch(Circle((cx, cy), 0.38, fill=False, edgecolor=colors.ink, linewidth=1.3))
        self.text(cx - 0.18 * ux, cy - 0.18 * uy, "+", ha="center", size=9)
        self.text(cx + 0.18 * ux, cy + 0.18 * uy, "–", ha="center", size=9)


def circuit_first_pulse():
    s = Sketch(12.4, 4.9)
    s.wire((1.4, 3.9), (10, 3.9))
    s.current((1.4, 0.7), (1.4, 3.9), "ITRIG")
    s.current((4.2, 0.7), (4.2, 3.9), "IBIAS\n70 µA")
    s.junction((7.4, 3.9), (7.4, 0.7), "B1\n100 µA")
    s.resistor((10, 3.9), (10, 0.7), "R1\n6.8 Ω")
    s.wire((1.4, 0.7), (10, 0.7))
    s.ground(5.8, 0.7)
    s.dot(4.2, 3.9)
    s.dot(7.4, 3.9, "node 1", dx=0, dy=0.3, ha="center")
    s.dot(4.2, 0.7), s.dot(5.8, 0.7), s.dot(7.4, 0.7)
    return s.figure


def circuit_jtl():
    s = Sketch(13, 6.1)
    s.inductor((1, 3.9), (4.4, 3.9), "L1  2 pH")
    s.inductor((5.2, 3.9), (12, 3.9), "L2  2 pH")
    s.wire((4.4, 3.9), (5.2, 3.9))
    s.current((4.8, 5.9), (4.8, 3.9), "IB  175 µA")
    s.junction((4.8, 3.9), (4.8, 0.6), "B1\n250 µA", side=-1)
    s.wire((4.8, 3.3), (6.6, 3.3))
    s.resistor((6.6, 3.3), (6.6, 1.9), "RS  2.74 Ω")
    s.inductor((6.6, 1.9), (6.6, 0.6), "LS  0.5 pH", bumps=3)
    s.ground(4.8, 0.6), s.ground(6.6, 0.6)
    s.dot(4.8, 3.9, "a", dx=0.16), s.dot(4.8, 3.3), s.dot(6.6, 1.9, "s", dx=-0.16, dy=0, ha="right")
    s.dot(1, 3.9, "in", dx=0, dy=0.3, ha="center"), s.dot(12, 3.9, "out", dx=0, dy=0.3, ha="center")
    return s.figure


def circuit_squid():
    s = Sketch(14.6, 7.2)
    s.current((7.6, 7.1), (7.6, 5.3), "IB")
    s.wire((5, 5.3), (10.2, 5.3))
    s.dot(7.6, 5.3, "top", dx=0.18, dy=-0.28)
    for x, side, names in ((5, 1, ("L1  5 pH", "B1", "R1", "a")), (10.2, 1, ("L2  5 pH", "B2", "R2", "b"))):
        s.inductor((x, 5.3), (x, 3.2), names[0], side=side)
        s.junction((x, 3.2), (x, 0.7), names[1] + "\n100 µA", side=-1)
        s.wire((x, 2.9), (x + 1.5, 2.9)), s.wire((x, 1.0), (x + 1.5, 1.0))
        s.resistor((x + 1.5, 2.9), (x + 1.5, 1.0), names[2] + "\n4.8 Ω")
        s.dot(x, 2.9, names[3], dx=-0.16, dy=0.22, ha="right"), s.dot(x, 1.0), s.ground(x, 0.7)
    s.inductor((3.6, 3.2), (3.6, 5.3), "LC  20 pH", side=-1)
    s.current((1.2, 5.9), (3.6, 5.9), "IC")
    s.wire((3.6, 5.9), (3.6, 5.3)), s.ground(3.6, 3.2), s.wire((1.2, 5.9), (1.2, 5.5)), s.ground(1.2, 5.5)
    s.text(4.3, 4.25, "K1\n0.2", ha="center", color=colors.muted, size=9)
    return s.figure


def circuit_aqfp():
    s = Sketch(15, 7)
    s.inductor((0.9, 4.2), (4.2, 4.2), "LIN  1.2 pH")
    s.dot(0.9, 4.2, "in", dx=0, dy=0.3, ha="center"), s.dot(6.6, 4.2, "q", dx=0, dy=0.3, ha="center")
    s.wire((4.2, 4.2), (6.6, 4.2))
    s.inductor((4.2, 2.9), (6.6, 2.9), "L1  1.6 pH", side=-1)
    s.inductor((6.6, 2.9), (9, 2.9), "L2  1.6 pH", side=-1)
    s.wire((6.6, 4.2), (6.6, 2.9)), s.dot(6.6, 2.9)
    s.junction((4.2, 2.9), (4.2, 0.7), "B1\n50 µA", side=-1), s.junction((9, 2.9), (9, 0.7), "B2\n50 µA")
    s.dot(4.2, 2.9, "a", dx=-0.16, dy=0.2, ha="right"), s.dot(9, 2.9, "b", dy=0.2)
    s.ground(4.2, 0.7), s.ground(9, 0.7)
    s.inductor((4.6, 6), (8.6, 6), "LX  8 pH")
    s.dot(4.6, 6, "x", dx=0, dy=0.3, ha="center"), s.wire((8.6, 6), (9.4, 6), (9.4, 5.8)), s.ground(9.4, 5.8)
    s.text(6.6, 5.2, "K1, K2: couple LX to L1 and L2", ha="center", color=colors.muted, size=9)
    s.wire((6.6, 4.2), (11, 4.2))
    s.inductor((11, 4.2), (11, 1.6), "LQ\n8 pH", side=-1), s.ground(11, 1.6)
    s.inductor((12.2, 1.6), (12.2, 4.2), "LOUT\n30 pH", side=1), s.ground(12.2, 1.6)
    s.wire((12.2, 4.2), (14, 4.2)), s.dot(14, 4.2, "out", dx=0, dy=0.3, ha="center")
    s.text(11.6, 4.55, "KOUT", ha="center", color=colors.muted, size=9)
    return s.figure


def circuit_comparator():
    s = Sketch(14.6, 6.9)
    s.dot(1.3, 6.1, "clock", dx=-0.16, dy=0, ha="right")
    s.wire((1.3, 6.1), (1.9, 6.1))
    s.ax.add_patch(Rectangle((1.9, 5.65), 2.4, 0.9, fill=False, edgecolor=colors.ink, linewidth=1.3))
    s.text(3.1, 6.1, "3 junctions", ha="center", size=9)
    s.inductor((4.3, 6.1), (7.6, 6.1), "LK4  3 pH")
    s.dot(7.6, 6.1, "c", dx=0.18, dy=0.2)
    for top, bottom, name in ((6.1, 3.6, "B1"), (3.6, 0.7, "B2")):
        s.junction((7.6, top), (7.6, bottom), name + "\n100 µA", side=-1)
        s.wire((7.6, top - 0.35), (9.2, top - 0.35)), s.wire((7.6, bottom + 0.35), (9.2, bottom + 0.35))
        s.resistor((9.2, top - 0.35), (9.2, bottom + 0.35), "6.86 Ω")
        s.dot(7.6, top - 0.35), s.dot(7.6, bottom + 0.35)
    s.dot(7.6, 3.6, "m", dx=0.18, dy=-0.02)
    s.current((3.6, 3.6), (5.2, 3.6), "IIN"), s.wire((5.2, 3.6), (7.6, 3.6)), s.wire((3.6, 3.6), (3.6, 3.2)), s.ground(3.6, 3.2)
    s.ground(7.6, 0.7)
    s.text(10.9, 4.85, "output 0: B1 switches", color=colors.muted, size=9), s.text(10.9, 2.15, "output 1: B2 switches", color=colors.muted, size=9)
    return s.figure


# ---------------------------------------------------------------- results

def axes(rows=1, columns=1, size=(8, 3.4), **options):
    figure, grid = plt.subplots(rows, columns, figsize=size, squeeze=False, **options)
    for ax in grid.flat:
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.grid(axis="y", color=colors.grid, linewidth=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(length=0)
    return figure, grid


def ps(times):
    return np.array(times) * 1e12


def first_pulse():
    o = tools.run(tools.read("first_pulse.cir"))
    figure, grid = axes(3, 1, (8, 5), sharex=True, height_ratios=(1, 1.7, 1.7))
    t = ps(o["time"])
    for ax, name, scale, title in zip(grid[:, 0], ("I(ITRIG)", "V(1)", "P(B1)"), (1e6, 1e3, 1),
                                      ("Trigger current (µA)", "Voltage of the junction (mV)", "Phase of the junction (rad)")):
        ax.plot(t, np.array(o[name]) * scale, color=colors.second if name == "I(ITRIG)" else colors.first, **LINE)
        ax.set_title(title, loc="left", fontsize=9.5, color=colors.ink)
    grid[1, 0].set(ylim=(-0.15, 1.15), yticks=(0, 0.5, 1))
    grid[2, 0].set(ylim=(-0.6, 8.2), yticks=(0, math.pi, 2 * math.pi), yticklabels=("0", "π", "2π"), xlabel="Time (ps)", xlim=(0, 60))
    grid[1, 0].annotate("one SFQ pulse:\narea 2.07 mV·ps", (34.6, 0.72), (39, 0.72), va="center", fontsize=9,
                        arrowprops=dict(arrowstyle="-", color=colors.muted, linewidth=0.8))
    grid[2, 0].annotate("the phase moves by 2π", (33.9, 3.6), (39, 3.6), va="center", fontsize=9,
                        arrowprops=dict(arrowstyle="-", color=colors.muted, linewidth=0.8))
    figure.tight_layout(h_pad=0.9)
    return figure


def jtl():
    o = tools.run(tools.read("jtl.cir"))
    figure, grid = axes(2, 1, (8, 4.6), sharex=True)
    t = ps(o["time"])
    for number in (1, 3, 5, 7):
        v, p = np.array(o[f"V(B1|X{number})"]) * 1e3, np.array(o[f"P(B1|X{number})"])
        grid[0, 0].plot(t, v, color=colors.first, **LINE)
        grid[1, 0].plot(t, p, color=colors.first, **LINE)
        top = v[t > 45].argmax() + (t <= 45).sum()
        grid[0, 0].text(t[top], v[top] + 0.05, str(number) if number > 1 else "junction 1", ha="center", fontsize=9)
        half = np.interp(4.2, p, t)
        grid[1, 0].text(half - 0.35, 4.2, str(number), ha="right", va="center", fontsize=9)
    grid[0, 0].set(ylim=(-0.2, 1.22), yticks=(0, 0.5, 1))
    grid[1, 0].set(ylim=(-0.4, 8), yticks=(0, math.pi, 2 * math.pi), yticklabels=("0", "π", "2π"), xlabel="Time (ps)", xlim=(45, 80))
    for ax, title in zip(grid[:, 0], ("Voltage of the junctions (mV)", "Phase of the junctions (rad)")):
        ax.set_title(title, loc="left", fontsize=9.5, color=colors.ink)
    figure.tight_layout(h_pad=0.9)
    return figure


def xor():
    import truth_table
    o = tools.run(tools.read("xor.cir"))
    figure, grid = axes(1, 1, (8, 3.7))
    ax, t = grid[0, 0], ps(o["time"])
    signals = (("CLK", "clock", colors.muted), ("A", "input a", colors.first), ("B", "input b", colors.first), ("Q1", "output q", colors.second))
    for row, (node, name, color) in enumerate(signals):
        ax.plot(t, np.array(o[f"V({node})"]) * 1e3 + 1.35 * (3 - row), color=color, linewidth=1.2)
        ax.text(76, 1.35 * (3 - row) + 0.32, name, ha="right", va="center", fontsize=9.5)
    rows = truth_table.table(o)
    for now, (a, b), q in rows[:5]:
        ax.axvline(now * 1e12, color=colors.edge, linewidth=0.8, zorder=0)
        ax.text(now * 1e12 - 25, 5.65, f"{a}, {b}", ha="center", fontsize=9.5)
        ax.text(now * 1e12 + 25, -0.62, str(q), ha="center", fontsize=9.5)
    ax.text(76, 5.65, "a, b", ha="right", fontsize=9.5), ax.text(76, -0.62, "output", ha="right", fontsize=9.5)
    ax.grid(False)
    ax.set(xlim=(78, 352), ylim=(-0.8, 6.1), yticks=(), xlabel="Time (ps)", xticks=range(100, 351, 50))
    figure.tight_layout()
    return figure


def margins():
    import margins as script
    import monte_carlo
    limits = tools.parallel(script.limit, [(name, sign) for name in script.NAMES for sign in (-1, 1)])
    figure, grid = axes(1, 2, (8, 3.6), width_ratios=(1.75, 1))
    ax = grid[0, 0]
    labels = {"BIAS": "all bias currents", "JC": "all critical currents", "IND": "all inductors"}
    for row, (name, low, high) in enumerate(zip(script.NAMES, limits[::2], limits[1::2])):
        y = -row - (0.5 if row > 2 else 0)
        ax.barh(y, high - low, left=low, height=0.52, color=colors.first if row < 3 else colors.pale)
        ax.text(low - 2, y, f"−{-low}" + " or more" * (low == -60), ha="right", va="center", fontsize=8.5)
        ax.text(high + 2, y, f"+{high}" + " or more" * (high == 60), va="center", fontsize=8.5)
        ax.text(-112, y, labels.get(name, name), ha="right", va="center", fontsize=9)
    ax.axvline(0, color=colors.ink, linewidth=0.8)
    ax.grid(False)
    ax.set(xlim=(-110, 100), ylim=(-9.1, 0.6), yticks=(), xticks=(-60, -30, 0, 30, 60), xlabel="Change (%)")
    ax.set_title("Range in which the gate works", loc="left", fontsize=9.5, color=colors.ink, x=-0.02)
    ax = grid[0, 1]
    sigmas = (0.02, 0.04, 0.06, 0.08, 0.1)
    good = [sum(tools.parallel(monte_carlo.works, [(s, seed) for seed in range(1, monte_carlo.CHIPS + 1)])) for s in sigmas]
    shares = [100 * g / monte_carlo.CHIPS for g in good]
    ax.plot([0] + [100 * s for s in sigmas], [100] + shares, color=colors.first, **LINE)
    ax.plot([100 * s for s in sigmas], shares, color=colors.first, **DOTS)
    ax.set(xlim=(0, 10.5), ylim=(0, 104), xlabel="Standard deviation of all parts (%)", xticks=range(0, 11, 2))
    ax.set_title("Chips that work (%)", loc="left", fontsize=9.5, color=colors.ink)
    figure.tight_layout(w_pad=1.5)
    return figure


def junction_iv():
    with tempfile.TemporaryDirectory() as folder:
        shutil.copy(EXAMPLES / "junction_iv.cir", folder)
        text = tools.read("junction_iv.cir").replace("junction_iv.csv", str(pathlib.Path(folder) / "curve.csv"))
        o = tools.run(text)
        curve = np.loadtxt(pathlib.Path(folder) / "curve.csv", delimiter=",", skiprows=1)
    figure, grid = axes(1, 1, (8, 3.8))
    ax = grid[0, 0]
    voltage, current = np.array(o["V(1)"]) * 1e3, np.array(o["I(IRAMP)"]) * 1e6
    ax.plot(voltage, current, color=colors.first, **LINE, zorder=2)
    points = curve[:80] * (1e3, 1e6)
    ax.plot(points[:, 0], points[:, 1], color=colors.second, **DOTS)
    ax.annotate("", (0.0, 74), (0.0, 46), arrowprops=dict(arrowstyle="-|>", color=colors.ink, linewidth=1))
    ax.annotate("", (2.655, 34), (2.74, 62), arrowprops=dict(arrowstyle="-|>", color=colors.ink, linewidth=1))
    ax.annotate("", (1.62, 100.5), (1.2, 100.5), arrowprops=dict(arrowstyle="-|>", color=colors.ink, linewidth=1))
    ax.text(0.07, 60, "current rises", va="center", fontsize=9), ax.text(2.58, 50, "current falls", ha="right", va="center", fontsize=9)
    ax.text(1.4, 107, "jump at the critical current", ha="center", fontsize=9)
    ax.plot([0.35, 0.55], [184, 184], color=colors.first, **LINE), ax.text(0.62, 184, "slow ramp, one run", va="center", fontsize=9)
    ax.plot([0.45], [166], color=colors.second, **DOTS), ax.text(0.62, 166, ".iv command, one run per point", va="center", fontsize=9)
    ax.set(xlim=(-0.08, 3.25), ylim=(-4, 205), xlabel="Voltage (mV)", ylabel="Current (µA)")
    figure.tight_layout()
    return figure


def squid():
    import squid_curves as script
    figure, grid = axes(1, 2, (8, 3.5))
    currents = np.arange(0, 401e-6, 5e-6)
    ax = grid[0, 0]
    for flux, color, name, x in ((0, colors.first, "flux 0", 214), (0.5, colors.second, "flux Φ₀/2", 97)):
        volts = np.array(tools.parallel(script.voltage, [(i, flux) for i in currents])) * 1e6
        ax.plot(volts, currents * 1e6, color=color, **LINE)
    ax.text(28, 168, "flux Φ₀/2", fontsize=9, rotation=0), ax.text(70, 238, "flux 0", ha="center", fontsize=9)
    ax.set(xlabel="Mean voltage (µV)", ylabel="Bias current (µA)", xlim=(-10, 850), ylim=(0, 400))
    ax.set_title("I-V curves", loc="left", fontsize=9.5, color=colors.ink)
    ax = grid[0, 1]
    fluxes = np.linspace(0, 2, 65)
    volts = np.array(tools.parallel(script.voltage, [(220e-6, f) for f in fluxes])) * 1e6
    ax.plot(fluxes, volts, color=colors.third, **LINE)
    ax.set(xlabel="Flux in the loop (flux quanta)", ylabel="Mean voltage (µV)", xlim=(0, 2), ylim=(220, 350), xticks=(0, 0.5, 1, 1.5, 2))
    ax.set_title("Voltage at a bias of 220 µA", loc="left", fontsize=9.5, color=colors.ink)
    figure.tight_layout(w_pad=2)
    return figure


def aqfp():
    import aqfp_bits
    o = tools.run(tools.read("aqfp.cir"))
    figure, grid = axes(3, 1, (8, 5.6), sharex=True, height_ratios=(1, 0.6, 2.7))
    t = ps(o["time"])
    ax = grid[0, 0]
    for number, color in enumerate(colors.shades, 1):
        ax.plot(t, np.array(o[f"I(IX{number})"]) * 1e3, color=color, linewidth=1.3)
        ax.text(100 + 50 * (number - 1), 1.56, str(number), ha="center", fontsize=9)
    ax.set(ylim=(-0.05, 1.8), yticks=(0, 0.75, 1.5))
    ax.set_title("Clock currents of the four phases (mA)", loc="left", fontsize=9.5, color=colors.ink)
    ax = grid[1, 0]
    ax.plot(t, np.array(o["I(IIN)"]) * 1e6, color=colors.second, **LINE)
    ax.set(ylim=(-9, 9), yticks=(-5, 0, 5))
    ax.set_title("Data at the input (µA)", loc="left", fontsize=9.5, color=colors.ink)
    for k, bit in enumerate(aqfp_bits.DATA):
        ax.text(100 + 200 * k, -4.4 if bit else 4.4, str(bit), ha="center", va="center", fontsize=9)
    ax = grid[2, 0]
    for number, color in enumerate(colors.shades, 1):
        base = 230 * (4 - number)
        ax.plot(t, np.array(o[f"I(LQ|X{number})"]) * 1e6 + base, color=color, **LINE)
        ax.axhline(base, color=colors.grid, linewidth=0.8, zorder=0)
        ax.text(-12, base, f"buffer {number}", ha="right", va="center", fontsize=9)
        for k, bit in enumerate(aqfp_bits.bits(o, number)):
            at = 100 + 50 * (number - 1) + 200 * k
            ax.text(at, base + (-35 if bit else 35), str(bit), ha="center", va="center", fontsize=9)
    ax.grid(False)
    ax.set(yticks=(), xlim=(0, 1200), ylim=(-130, 830), xlabel="Time (ps)", xticks=range(0, 1201, 200))
    ax.set_title("Current in LQ of each buffer: about ±95 µA for a 1 and a 0", loc="left", fontsize=9.5, color=colors.ink)
    figure.tight_layout(h_pad=0.9)
    return figure


def lines():
    text = tools.read("clock_line.cir")

    def delay(job):
        step, option = job
        o = tools.run(text.replace(".tran 0.1p", f".tran {step:.4f}p"), *option)
        at = [np.sum(np.array(o["time"]) * o[name]) / np.sum(o[name]) for name in ("V(IN)", "V(OUT)")]
        return (at[1] - at[0]) * 1e12

    steps = [0.01, 0.013, 0.02, 0.026, 0.03, 0.04, 0.05, 0.065, 0.08, 0.1, 0.13, 0.15, 0.2, 0.25]
    figure, grid = axes(1, 1, (8, 3.5))
    ax = grid[0, 0]
    exact = tools.parallel(delay, [(s, ("-A",)) for s in steps])
    rounded = tools.parallel(delay, [(s, ()) for s in steps])
    ax.plot(steps, exact, color=colors.first, **LINE), ax.plot(steps, exact, color=colors.first, **DOTS)
    ax.plot(steps, rounded, color=colors.second, **DOTS)
    ax.text(0.253, 5.2, "-A: exact delays", va="center", fontsize=9), ax.text(0.253, 10, "default: rounded\nto whole steps", va="center", fontsize=9)
    ax.set(xlabel="Timestep (ps)", ylabel="Delay of the whole line (ps)", xlim=(0, 0.3), ylim=(0, 11), xticks=(0, 0.05, 0.1, 0.15, 0.2, 0.25))
    figure.tight_layout()
    return figure


def losses():
    text = tools.read("lossy_line.cir")
    figure, grid = axes()
    ax = grid[0, 0]
    for delay, signal, color, label in ((100, "V(A3)", colors.first, "10 mm without losses"),
                                        (100, "V(B3)", colors.second, "10 mm of niobium line"),
                                        (300, "V(B3)", colors.third, "30 mm of niobium line")):
        result = tools.run(tools.change(text, TLINE=f"{delay}p").replace("200p\n.print", f"{delay + 100}p\n.print"))
        voltage = 1e3 * np.array(result[signal])
        time = 1e12 * np.array(result["time"]) - delay
        time -= 1e12 * result["time"][int(np.argmax(result["V(A3)"]))] - delay
        ax.plot(time, voltage, color=color, label=label, **LINE)
    ax.legend(loc="upper right", frameon=False, fontsize=9)
    ax.set(xlim=(-6, 12), ylim=(-0.4, 1.15), xlabel="Time after the peak on an ideal line (ps)", ylabel="Voltage at the receiver (mV)")
    figure.tight_layout()
    return figure


def jitter():
    import jtl_jitter as script
    parts = list(zip(*tools.parallel(script.delays, range(1, script.RUNS + 1))))
    times = [np.concatenate(p) * 1e12 for p in parts]
    figure, grid = axes(1, 2, (8, 3.4), width_ratios=(1.35, 1))
    ax = grid[0, 0]
    center, width = times[3].mean(), 0.05
    edges = np.arange(-0.725, 0.75, width)
    counts, _ = np.histogram(times[3] - center, edges)
    ax.bar(edges[:-1] + width / 2, counts, width * 0.82, color=colors.first)
    x = np.linspace(-0.7, 0.7, 200)
    sigma = times[3].std(ddof=1)
    ax.plot(x, len(times[3]) * width / (sigma * math.sqrt(2 * math.pi)) * np.exp(-0.5 * (x / sigma) ** 2), color=colors.second, **LINE)
    ax.set(xlabel="Arrival after 20 junctions, from the mean (ps)", xlim=(-0.7, 0.7), ylim=(0, None))
    ax.set_title(f"{len(times[3]):,} pulses, standard deviation {1000 * sigma:.0f} fs", loc="left", fontsize=9.5, color=colors.ink)
    ax = grid[0, 1]
    junctions, spread = np.array((5, 10, 15, 20)), np.array([1000 * x.std(ddof=1) for x in times])
    n = np.linspace(0, 21, 200)
    ax.plot(n, math.sqrt(np.mean(spread ** 2 / junctions)) * np.sqrt(n), color=colors.second, **LINE)
    ax.plot(junctions, spread, color=colors.first, **DOTS)
    ax.annotate("∝ √n", (12.5, 134), (14.2, 95), fontsize=9.5, arrowprops=dict(arrowstyle="-", color=colors.muted, linewidth=0.8))
    ax.set(xlabel="Junctions passed", xlim=(0, 21), ylim=(0, 200), xticks=(0, 5, 10, 15, 20))
    ax.set_title("Jitter (fs)", loc="left", fontsize=9.5, color=colors.ink)
    figure.tight_layout(w_pad=2)
    return figure


def grey_zone():
    import grey_zone as script
    jobs = [(current, 1 + run + script.RUNS * k) for k, current in enumerate(script.CURRENTS) for run in range(script.RUNS)]
    results = tools.parallel(script.ones, jobs)
    shares = [np.divide(*np.sum(results[k * script.RUNS:(k + 1) * script.RUNS], axis=0)) for k in range(len(script.CURRENTS))]
    threshold, sigma = script.fit(script.CURRENTS, shares)
    figure, grid = axes(1, 1, (8, 3.5))
    ax = grid[0, 0]
    x = np.linspace(-11, 11, 300)
    ax.plot(x, [50 * (1 + math.erf((v - threshold) / sigma / math.sqrt(2))) for v in x], color=colors.second, **LINE)
    ax.plot(script.CURRENTS, np.array(shares) * 100, color=colors.first, **DOTS)
    width = sigma * math.sqrt(2 * math.pi)
    ax.plot([threshold - width / 2, threshold + width / 2], [0, 100], color=colors.muted, linewidth=1, zorder=1)
    ax.annotate(f"grey zone {width:.1f} µA:\nwidth of the tangent at 50%", (threshold + width * 0.36, 86), (5.4, 52), fontsize=9, va="center",
                arrowprops=dict(arrowstyle="-", color=colors.muted, linewidth=0.8))
    ax.text(-10.6, 88, "dots: 1,010 decisions each", fontsize=9, color=colors.ink), ax.text(-10.6, 78, "curve: normal distribution", fontsize=9, color=colors.ink)
    ax.set(xlabel="Input current (µA)", ylabel="Output 1 (%)", xlim=(-11, 11), ylim=(-2, 102), yticks=(0, 25, 50, 75, 100))
    figure.tight_layout()
    return figure


def passes_pi(time, phase, count):
    """The first times at which a phase passes pi, 3 pi, ..., each on a cubic through the four nearest samples."""
    time, phase, found = ps(time), np.array(phase), []
    for level in math.pi * np.arange(1, 2 * count, 2):
        k = np.argmax(phase >= level)
        near = slice(k - 2, k + 2)
        roots = np.roots(np.polyfit(time[near] - time[k], phase[near] - level, 3))
        roots = roots[np.abs(roots.imag) < 1e-9].real
        found.append(time[k] + roots[np.argmin(np.abs(roots + (time[k] - time[k - 1]) / 2))])
    return np.array(found)


def convergence():
    steps = [0.2, 0.1, 0.05, 0.025, 0.0125, 0.00625]
    figure, grid = axes(1, 1, (8, 3.7))
    ax = grid[0, 0]
    for netlist, node, count, color, name in (("jtl.cir", "P(B1|X7)", 1, colors.first, "JTL, 7 junctions"), ("xor.cir", "P(Q1)", 2, colors.second, "exclusive-or gate")):
        text = tools.read(netlist)
        line = next(row for row in text.splitlines() if row.startswith(".tran"))
        stop = line.split()[2]

        def arrival(step):
            o = tools.run(text.replace(line, f".tran {step}p {stop} 0 {step}p"), "-A")
            return passes_pi(o["time"], o[node], count)
        fine = arrival(0.0015625)
        errors = [np.abs(arrival(step) - fine).max() * 1000 for step in steps]
        print(name, [f"{e:.3g}" for e in errors])
        ax.plot(steps, errors, color=color, **LINE), ax.plot(steps, errors, color=color, **DOTS)
        ax.text(steps[0] * 1.08, errors[0], name, va="center", fontsize=9)
    ax.plot([0.0125, 0.05], [0.7, 11.2], color=colors.muted, linewidth=1), ax.text(0.0235, 3.4, "half the step,\na quarter of the error", ha="right", fontsize=9)
    ax.set(xscale="log", yscale="log", xlabel="Timestep (ps)", ylabel="Error of the arrival time (fs)", xlim=(0.005, 0.5),
           xticks=steps, xticklabels=[f"{s:g}" for s in steps], yticks=(0.01, 0.1, 1, 10, 100), yticklabels=("0.01", "0.1", "1", "10", "100"))
    ax.minorticks_off()
    figure.tight_layout()
    return figure


def ring():
    text = tools.read("ring.cir")
    seeds = (1, 2, 3, 4, 5, 6)

    def turns(seed):
        o = tools.run(tools.change(text, seed=seed))
        return np.array(tools.pulses(o["time"], o["P(N5)"])[1:]) * 1e12
    runs = tools.parallel(turns, seeds)
    period = mean((r[-1] - r[0]) / (len(r) - 1) for r in runs)
    single = mean(stdev(np.diff(r)) for r in runs)
    figure, grid = axes(1, 1, (8, 3.5))
    ax = grid[0, 0]
    n = np.arange(2600)
    ax.fill_between(n * period / 1000, -single * np.sqrt(n), single * np.sqrt(n), color=colors.band, linewidth=0, zorder=0)
    for r in runs:
        k = np.arange(len(r))
        ax.plot(k * period / 1000, r - r[0] - k * period, color=colors.first, linewidth=1, alpha=0.85)
    ax.text(2, 21, f"shaded: {1000 * single:.0f} fs × √(number of turns)", fontsize=9)
    ax.set(xlabel="Time (ns)", ylabel="Pulse early or late (ps)", xlim=(0, 100), ylim=(-26, 26))
    figure.tight_layout()
    return figure


CIRCUITS = (circuit_first_pulse, circuit_jtl, circuit_squid, circuit_aqfp, circuit_comparator)
RESULTS = (first_pulse, jtl, xor, margins, junction_iv, squid, aqfp, lines, losses, jitter, grey_zone, convergence, ring)


def main():
    global tools, colors
    names = [f.__name__ for f in CIRCUITS + RESULTS]
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("binary", help="josaic, or the path to it")
    parser.add_argument("pictures", nargs="*", metavar="picture", help="only these: " + ", ".join(names))
    parser.add_argument("--output", type=pathlib.Path, default=ROOT / "docs" / "img")
    args = parser.parse_args()
    binary = shutil.which(args.binary)
    if not binary:
        parser.error(f"cannot run '{args.binary}'")
    if set(args.pictures) - set(names):
        parser.error("no such picture: " + ", ".join(set(args.pictures) - set(names)))
    output = args.output.resolve()
    os.environ["JOSAIC"] = str(pathlib.Path(binary).resolve())
    sys.path.insert(0, str(EXAMPLES))
    os.chdir(EXAMPLES)  # the scripts there read their netlists from the current folder
    import sfqtools as tools

    for colors in (figure_colors.LIGHT, figure_colors.DARK):
        figure_colors.use(colors)
        for draw in CIRCUITS + RESULTS:
            if args.pictures and draw.__name__ not in args.pictures:
                continue
            figure = draw()
            if draw in CIRCUITS:
                figure.savefig(figure_colors.path(output / f"{draw.__name__}.svg", colors), metadata={"Date": None})
            else:
                figure.savefig(figure_colors.path(output / f"guide_{draw.__name__}.png", colors), dpi=200)
            plt.close(figure)
            print(draw.__name__ + colors.suffix, flush=True)


if __name__ == "__main__":
    main()
