"""Run all examples of the manual (docs/examples) and check that the pages still quote the right numbers."""

import contextlib
import importlib
import io
import os
import pathlib
import py_compile
import re
import shutil
import sys
import tempfile
import unittest

BINARY = pathlib.Path(sys.argv.pop(1)).resolve()
ROOT = pathlib.Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
os.environ["JOSAIC"] = str(BINARY)
os.environ.setdefault("JOSAIC_PROCESSES", "2")


class Documentation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temporary = tempfile.TemporaryDirectory()  # some examples write a file next to the netlist
        cls.folder = pathlib.Path(cls.temporary.name) / "examples"
        shutil.copytree(DOCS / "examples", cls.folder, ignore=shutil.ignore_patterns("__pycache__"))
        cls.start = os.getcwd()
        os.chdir(cls.folder)
        sys.path.insert(0, str(cls.folder))
        cls.tools = importlib.import_module("sfqtools")

    @classmethod
    def tearDownClass(cls):
        sys.path.remove(str(cls.folder))
        os.chdir(cls.start)
        cls.temporary.cleanup()

    def simulate(self, name, *options, **values):
        return self.tools.run(self.tools.change(self.tools.read(name), **values), *options)

    def arrivals(self, result, *names):
        """Times of the pulses in ps, one list for each name."""
        return [[1e12 * t for t in self.tools.pulses(result["time"], result[name])] for name in names]

    def page(self, name, *quotes):
        """The page contains these texts, whatever its line breaks are."""
        text = re.sub(r"\s+", " ", (DOCS / name).read_text(encoding="utf-8"))
        for quote in quotes:
            self.assertIn(quote, text, name)

    def near(self, values, expected, tolerance):
        self.assertEqual(len(values), len(expected), values)
        for value, right in zip(values, expected):
            self.assertAlmostEqual(value, right, delta=tolerance)

    def test_every_file_is_shown_and_can_be_read(self):
        pages = "\n".join(path.read_text(encoding="utf-8") for path in DOCS.glob("*.md"))
        for path in sorted((DOCS / "examples").glob("*.*")):
            self.assertIn(f"(examples/{path.name})", pages)
            if path.suffix == ".py":
                py_compile.compile(str(path), cfile=str(self.folder / "compiled"), doraise=True)
        py_compile.compile(str(ROOT / "tools/documentation_figures.py"), cfile=str(self.folder / "compiled"), doraise=True)

    def test_first_pulse(self):
        text = self.tools.read("first_pulse.cir")
        result = self.tools.run(text)
        time, voltage, phase = (result[name] for name in ("time", "V(1)", "P(B1)"))
        peak = max(range(len(time)), key=voltage.__getitem__)
        self.assertEqual(len(time), 1200)
        self.near([1e3 * voltage[peak], 1e12 * time[peak], phase[600], phase[-1]], [1.012, 33.95, 0.775, 7.059], 1.5e-3)
        self.assertAlmostEqual(sum(voltage[500:]) * 0.05e-12 / self.tools.FLUX_QUANTUM, 1, delta=1e-4)
        self.page("first_simulation.md", "1.012 mV, at 33.95 ps", "0.775 rad", "7.059 rad", "a pulse every 3.4 ps", "every 2.5 ps")
        for old, new, distance in (("70u", "50u", None), ("70u", "120u", 3.4), ("0  6.8", "0  15", 2.5)):
            self.assertIn(old, text)
            pulses, = self.arrivals(self.tools.run(text.replace(old, new)), "P(B1)")
            if distance is None:
                self.assertEqual(pulses, [])
            else:
                self.assertAlmostEqual(pulses[-1] - pulses[-2], distance, delta=0.05)

    def test_jtl(self):
        result = self.simulate("jtl.cir")
        times = self.arrivals(result, *(f"P(B1|X{k})" for k in (1, 3, 5, 7)))
        self.near([t for t, in times], [53.58, 57.28, 61.13, 64.96], 0.006)
        self.assertAlmostEqual(1e3 * max(result["V(B1|X7)"]), 0.83, delta=0.005)
        self.page("ex_usage.md", "B1|X1 53.58 ps", "B1|X3 57.28 ps", "B1|X5 61.13 ps", "B1|X7 64.96 ps", "0.83 mV", "by 1.9 ps")

    def test_logic_cell(self):
        truth = importlib.import_module("truth_table")
        text = self.tools.read("xor.cir")
        rows = truth.table(self.tools.run(text))
        self.assertEqual([(inputs, q) for _, inputs, q in rows], truth.RIGHT)
        self.near([1e12 * row[0] for row in rows], [114.3, 164.2, 214.2, 264.2, 314.2, 364.2], 0.1)
        for now, (a, b), q in rows:
            self.page("guide_logic_cell.md", f"{now * 1e12:.1f} ps {a} {b} {q}")
        # The margin of all bias currents is -12% to +25%
        for bias, works in ((0.88, True), (0.87, False), (1.25, True), (1.26, False)):
            self.assertEqual(truth.correct(self.tools.run(self.tools.change(text, BIAS=bias))), works, bias)
        self.page("guide_margins.md", "BIAS -12% +25%", "JC -19% +15%", "10%: 151 of 200")

    def test_margins_and_yield(self):
        margins, chips = importlib.import_module("margins"), importlib.import_module("monte_carlo")
        self.assertEqual([margins.limit(("JC", sign)) for sign in (-1, 1)], [-19, 15])
        good = sum(self.tools.parallel(chips.works, [(0.1, seed) for seed in range(1, 41)]))
        self.assertTrue(20 <= good <= 38, good)  # about three quarters
        self.assertEqual(sum(self.tools.parallel(chips.works, [(0.02, seed) for seed in range(1, 11)])), 10)

    def test_junction_iv(self):
        result = self.simulate("junction_iv.cir")
        curve = (self.folder / "junction_iv.csv").read_text(encoding="utf-8").split()  # the output of .iv
        self.assertEqual([curve[0], len(curve)], ["V,I", 161])
        self.assertIn("2.816", "".join(f"{1e3 * float(line.split(',')[0]):.3f} " for line in curve[1:] if line.endswith("1.050000e-04")))
        self.page("guide_iv_squid.md", "2.816041e-03,1.050000e-04")
        self.assertAlmostEqual(1e3 * max(v for v, i in zip(result["V(1)"], result["I(IRAMP)"]) if 100e-6 < i < 105e-6), 2.82, delta=0.03)
        self.assertLess(max(abs(v) for v in result["V(1)"][:240]), 1e-5)  # up to 96 uA
        self.assertAlmostEqual(1e3 * result["V(1)"][760], 2.805, delta=0.01)  # down again, at 96 uA

    def test_squid(self):
        curves = importlib.import_module("squid_curves")
        points = [(220e-6, 0), (220e-6, 0.25), (220e-6, 0.5), (200e-6, 0), (100e-6, 0.5)]
        self.near([1e6 * v for v in self.tools.parallel(curves.voltage, points)], [237.6, 308.6, 340.5, 0, 0], 0.4)
        self.page("guide_iv_squid.md", "0.0000 237.6 uV", "0.2500 308.6 uV", "0.5000 340.5 uV")

    def test_aqfp(self):
        chain = importlib.import_module("aqfp_bits")
        result = self.simulate("aqfp.cir")
        for number in range(1, 5):
            self.assertEqual(chain.bits(result, number), chain.DATA)
        self.assertTrue(87 < 1e6 * max(result["I(LQ|X1)"][3000:]) < 110)
        self.page("guide_aqfp.md", "buffer 4 1 0 1 1 0")

    def test_lines(self):
        text = self.tools.read("ptl.cir").replace(".tran 0.05p", ".tran 0.2p")
        for options, arrival in (((), 71.10), (("-A",), 70.98)):
            (time,), = self.arrivals(self.tools.run(text, *options), "P(D)")
            self.assertAlmostEqual(time, arrival, delta=0.01)
        (time,), = self.arrivals(self.simulate("ptl.cir"), "P(D)")
        self.assertAlmostEqual(time, 70.99, delta=0.01)
        self.page("guide_lines.md", "at 71.10 ps instead of 70.98 ps", "and the whole line 4 ps", "and the line 10 ps")

    def test_lines_with_losses(self):
        result = self.simulate("lossy_line.cir")
        self.near([t for t, in self.arrivals(result, "P(A4)", "P(B4)")], [162.67, 163.01], 0.01)
        self.near([1e3 * max(result[name]) for name in ("V(A3)", "V(B3)")], [1.048, 0.751], 0.003)
        self.page("lossy_lines.md", "after 162.67 ps without losses and after 163.01 ps", "| 10 mm | 1.05 mV | 0.75 mV | 0.3 ps |", "| 30 mm | 1.05 mV | 0.47 mV | 1.0 ps |")
        text = self.tools.change(self.tools.read("lossy_line.cir"), TLINE="300p").replace("200p\n.print", "400p\n.print")
        for bias, arrives in ((0.81, 1), (0.79, 0)):  # of the receiver
            result = self.tools.run(text.replace("155u", f"{155 * bias}u"))
            self.assertEqual([len(times) for times in self.arrivals(result, "P(A4)", "P(B4)")], [1, arrives])
        for options, delay in (((), 4.0), (("-A",), 5.2)):
            result = self.simulate("clock_line.cir", *options)
            first, last = ([sum(t * v for t, v in zip(result["time"], result[name])) / sum(result[name])] for name in ("V(IN)", "V(OUT)"))
            self.assertAlmostEqual(1e12 * (last[0] - first[0]), delay, delta=0.03)

    def test_noise(self):
        jitter = importlib.import_module("jtl_jitter")
        times = [1e15 * t for part in self.tools.parallel(jitter.delays, range(1, 9)) for t in part[-1]]
        mean = sum(times) / len(times)
        self.assertEqual(len(times), 8 * 39)
        self.assertAlmostEqual(mean, 38230, delta=60)
        self.assertAlmostEqual((sum((t - mean) ** 2 for t in times) / (len(times) - 1)) ** 0.5, 178, delta=35)
        self.page("guide_noise.md", "38.23 ps 178 fs", "sigma 3.53 uA, grey zone 8.85 uA")
        zone = importlib.import_module("grey_zone")
        shares = []
        for current in (-4, 0, 4):
            ones, total = zone.ones((current, 7 + current))
            self.assertEqual(total, 101)
            shares.append(ones / total)
        self.near(shares, [0.13, 0.51, 0.88], 0.2)

    def test_ring(self):
        text = self.tools.read("ring.cir")
        self.assertIn(".tran 0.05p 100n 0 1p", text)
        times, = self.arrivals(self.tools.run(text.replace("100n", "10n")), "P(N5)")
        self.assertAlmostEqual((times[-1] - times[10]) / (len(times) - 11), 38.34, delta=0.06)
        self.page("guide_long_runs.md", "period 38.34 ps", "0.18 ps")

    def test_scripts_print_what_the_pages_show(self):
        for name, page in (("jtl_delay", "ex_usage.md"), ("truth_table", "guide_logic_cell.md"), ("aqfp_bits", "guide_aqfp.md")):
            output = io.StringIO()
            code = compile((self.folder / f"{name}.py").read_text(encoding="utf-8"), name, "exec")
            with contextlib.redirect_stdout(output):
                exec(code, {"__name__": "__main__"})
            self.assertGreater(len(output.getvalue().splitlines()), 3)
            for line in output.getvalue().splitlines():
                self.page(page, " ".join(line.split()))


if __name__ == "__main__":
    unittest.main()
