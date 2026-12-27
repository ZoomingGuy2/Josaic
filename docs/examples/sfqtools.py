"""Run Josaic from Python and find SFQ pulses in its output. Needs nothing but Python 3.8 or newer."""

import csv
import math
import os
import pathlib
import re
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor

PROGRAM = os.environ.get("JOSAIC", "josaic")  # the program, or the full path to it
PROCESSES = int(os.environ.get("JOSAIC_PROCESSES", 0)) or os.cpu_count()  # simulations at a time
FLUX_QUANTUM = 2.067833848e-15  # V s


def read(netlist):
    """The text of a netlist up to .end, with the files that it includes. You can add lines to it."""
    path, lines = pathlib.Path(netlist), []
    for line in path.read_text(encoding="utf-8").splitlines():
        words = line.lower().split()
        if words[:1] == [".end"]:
            break
        lines.append(read(path.parent / line.split()[1]) if words[:1] == [".include"] else line)
    return "\n".join(lines) + "\n"


def _definition(text, name):
    found = list(re.finditer(rf"(?im)^\s*\.(?:param|option)\b.*?\b{re.escape(name)}\s*=\s*([^\s=]+)", text))
    if len(found) != 1:
        raise ValueError(f"{name} is defined {len(found)} times in the netlist, not once")
    return found[0]


def value(text, name):
    """What a netlist says after NAME= in a .param or .option line, for example '230u'."""
    return _definition(text, name)[1]


def change(text, **values):
    """The netlist with other values in its .param and .option lines: change(text, BIAS=0.9, seed=3)."""
    for name, new in values.items():
        found = _definition(text, name)
        text = text[:found.start(1)] + str(new) + text[found.end(1):]
    return text


def run(text, *options):
    """Simulate a netlist. Returns the output as {"time": [0.0, ...], "V(1)": [...], ...}."""
    with tempfile.TemporaryDirectory() as folder:
        output = pathlib.Path(folder) / "output.csv"
        done = subprocess.run([PROGRAM, "-i", "-m", *options, "-o", str(output)], input=text,
                              capture_output=True, text=True, encoding="utf-8")
        if done.returncode:
            raise RuntimeError(done.stderr.strip() or f"{PROGRAM} stopped with exit code {done.returncode}")
        with open(output, newline="") as file:
            names, *rows = csv.reader(file)
    return {name: list(column) for name, column in zip(names, zip(*(map(float, row) for row in rows)))}


def parallel(function, items):
    """[function(item) for each item], but several at a time. Each simulation is a process of its own."""
    with ThreadPoolExecutor(PROCESSES) as pool:
        return list(pool.map(function, items))


def pulses(time, phase):
    """The times of the SFQ pulses at a node or junction: each one moves its phase by 2 pi."""
    times, level = [], (2 * round(phase[0] / (2 * math.pi)) + 1) * math.pi
    for t0, t1, p0, p1 in zip(time, time[1:], phase, phase[1:]):
        while p1 >= level:
            times.append(t0 + (t1 - t0) * (level - p0) / (p1 - p0))
            level += 2 * math.pi
    return times


def mean_voltage(time, phase):
    """The mean voltage between the first and the last sample, from the change of the phase."""
    return FLUX_QUANTUM / (2 * math.pi) * (phase[-1] - phase[0]) / (time[-1] - time[0])
