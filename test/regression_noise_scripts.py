"""The checks of the noise for users, benchmarks/accuracy/noise.py and jitter.py."""

import importlib.util
import math
import os
import pathlib
import random
import subprocess
import sys
import unittest


BINARY = pathlib.Path(sys.argv.pop(1)).resolve()
SCRIPTS = pathlib.Path(__file__).resolve().parents[1] / "benchmarks" / "accuracy"
sys.path.insert(0, str(SCRIPTS))
import noise
from noise import E, FLUX, H, K


def table(script, *options):
    """Run a script and return its exit code, the cells of its table and the text after the table."""
    result = subprocess.run([sys.executable, "-B", str(SCRIPTS / script), str(BINARY), *options], capture_output=True,
                            encoding="utf-8", env={**os.environ, "PYTHONIOENCODING": "utf-8"}, timeout=240)
    lines = result.stdout.splitlines()
    rows = [[cell.strip() for cell in line.strip("| ").split("|")] for line in lines[2:] if line.startswith("|")]
    return result.returncode, rows, "\n".join(line for line in lines if not line.startswith("|")) + result.stderr


class Formulas(unittest.TestCase):
    """The formulas have to turn into simpler ones where one of the effects is small or large."""

    def near(self, value, expected, tolerance=1e-3):
        self.assertLess(abs(value / expected - 1), tolerance, (value, expected))

    def test_resistor(self):
        self.near(noise.resistor(10, 4.2, 1e8, True), 4 * K * 4.2 / 10)
        self.near(noise.resistor(10, 4.2, 1e14, True), 2 * H * 1e14 / 10)
        self.near(noise.resistor(10, 4.2, 1e14, False), 4 * K * 4.2 / 10)

    def test_barrier(self):
        current = lambda voltage: voltage / 160
        self.near(noise.barrier(current(1e-7), 1e-7, 4.2, 0, False), 4 * K * 4.2 / 160)
        self.near(noise.barrier(current(20e-3), 20e-3, 4.2, 0, False), 2 * E * current(20e-3))
        self.near(noise.barrier(current(1e-7), 1e-7, 4.2, 1e12, True), noise.resistor(160, 4.2, 1e12, True))
        self.near(noise.barrier(current(2e-3), 2e-3, 4.2, 1e7, True), noise.barrier(current(2e-3), 2e-3, 4.2, 0, False))
        self.near(noise.barrier(current(2e-3), 2e-3, 0.01, 1e11, True), 2 * E * current(2e-3))  # hf below eV: no change

    def test_junctions(self):
        self.near(noise.rounded_voltage(20e-6, 10, 30e-6, 4.2, 20000), 10 * math.sqrt(30e-6 ** 2 - 20e-6 ** 2))
        self.near(noise.rounded_voltage(1e-9, 10, 1e-6, 4.2), 10 * 1e-6)
        for quantum in (False, True):  # a large current leaves nothing but a resistor, whose noise turns the phase
            self.near(noise.linewidth(1e-6, 2, 1e-3, 4.2, quantum), 4 * math.pi * K * 4.2 * 2 / FLUX ** 2)

    def test_steady_phase(self):
        """Without noise the phase grows with bias - sin(phase), and what steady() returns at a constant rate."""
        for bias in (1.05, 1.5, 4.0):
            before = noise.steady(-3.0, bias)
            for k in range(1, 400):
                phase = -3.0 + 0.05 * k
                now = noise.steady(phase, bias)
                time = sum(0.005 / (bias - math.sin(phase - 0.05 + 0.005 * (n + 0.5))) for n in range(10))
                self.near((now - before) / time, math.sqrt(bias ** 2 - 1), 2e-3)
                before = now

    def test_density(self):
        draw = random.Random(1)
        traces = [[3 + draw.gauss(0, 2) for _ in range(4096)] for _ in range(40)]
        value, error = noise.density(traces, 1e-12, 0.2e12, 128)
        self.assertLess(error, 0.03)
        self.near(value, 2 * 2 ** 2 * 1e-12, 4 * error)


class Scripts(unittest.TestCase):
    def test_noise(self):
        code, rows, rest = table("noise.py", "--amount", "0.1")
        self.assertEqual((code, len(rows), rest.strip()), (0, 14, ""), rest)
        self.assertEqual({len(row) for row in rows}, {6})

    def test_noise_with_too_little_bandwidth(self):
        code, rows, rest = table("noise.py", "--amount", "0.1", "--neb", "0.3T")
        self.assertEqual((code, len(rows)), (1, 14), rest)
        self.assertIn("Too far off: Thermal noise of 10 ohm at 4.2 K, 1 THz", rest)

    @unittest.skipUnless(importlib.util.find_spec("numpy"), "needs NumPy")
    def test_jitter(self):
        code, rows, rest = table("jitter.py", "--pulses", "200", "--jobs", "2")
        self.assertEqual((code, len(rows), rest.strip()), (0, 15, ""), rest)
        for row in rows:
            difference, error = (float(cell.rstrip("% ")) for cell in row[5:])
            self.assertLess(abs(difference), 5 * error, row)

    @unittest.skipUnless(importlib.util.find_spec("numpy"), "needs NumPy")
    def test_runs_with_a_shorter_timestep(self):
        import jitter
        import numpy

        line = jitter.LINES["JTL"]
        _, used = jitter.josaic(BINARY, line, "thermal", 2, 1, 0.1e-12, "1T")
        self.near = Formulas.near.__get__(self)
        self.near(used, 0.1e-12)
        _, used = jitter.josaic(BINARY, line, "thermal", 2, 1, 2e-12, "1T")
        self.assertLess(used, 1.1e-12)
        # two runs whose pulses need different times, each with a spread of 2
        runs = [numpy.array([[0.0, 0.0, 0.0], [mean - 2, mean, mean + 2]]) for mean in (10, 50)]
        self.near(jitter.spread(runs)[0], 2)


if __name__ == "__main__":
    unittest.main()
