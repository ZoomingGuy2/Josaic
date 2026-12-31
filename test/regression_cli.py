"""Process-level regressions for rejected input and small valid circuits."""

import csv
import math
import os
import pathlib
import re
import subprocess
import sys
import tempfile
import unittest


BINARY = pathlib.Path(sys.argv.pop(1)).resolve()


class CliRegression(unittest.TestCase):
    SIMPLE = "V1 N 0 DC 1\nR1 N 0 1k\n.tran 1p 5p DST\n.print V(N)\n"

    def run_deck(self, deck, timeout=5, files=None, extra=(), stdin=False, minimal=True):
        with tempfile.TemporaryDirectory(prefix="cli-", dir=pathlib.Path.cwd()) as tmp:
            root = pathlib.Path(tmp)
            (root / "input.cir").write_text(deck)
            for name, contents in (files or {}).items():
                (root / name).parent.mkdir(parents=True, exist_ok=True)
                (root / name).write_text(contents)
            result = subprocess.run(
                [str(BINARY), *(["-m", "1"] if minimal else []), *extra, "-o", "output.csv",
                 *([] if stdin else ["input.cir"])],
                input=deck if stdin else None, cwd=root, capture_output=True, text=True, timeout=timeout,
            )
            rows = None
            if (root / "output.csv").exists():
                with (root / "output.csv").open() as stream:
                    rows = list(csv.reader(stream))
            return result, rows

    def test_worker_budget(self):
        deck="I1 0 A DC 1u\nR1 A 0 10\nI2 0 B DC 2u\nR2 B 0 20\n.tran .1p 2p DST\n.print NODEP A\n.print NODEP B\n"
        expected=None
        for args,count in [((),1),(("--threads","1"),1),(("--threads=2",),2),(("-j","2"),2)]:
            result,rows=self.run_deck(deck,extra=("-V","1","--blocks",*args))
            self.assertEqual(result.returncode,0,result.stdout+result.stderr)
            self.assertIn(f"Independent blocks/workers: 2 / {count}",result.stdout)
            if expected is None:expected=rows
            self.assertEqual(expected,rows)
            result,rows=self.run_deck(deck,extra=("-V","1",*args))
            self.assertEqual(result.returncode,0,result.stdout+result.stderr)
            if not re.search("Domain solver not used: (not available|needs a CPU)",result.stdout):
                self.assertIn("Domains / groups / separators:",result.stdout)
                threads=re.search(r"Threads: (\d+), together in ",result.stdout)
                self.assertTrue(threads and 1<=int(threads[1])<=count,result.stdout)
            self.assertEqual(expected,rows)
        for value in ["0","-1","1.5","foo","1025","999999999999999999999",""]:
            result,rows=self.run_deck(deck,extra=(f"--threads={value}",))
            self.assertNotEqual(result.returncode,0)
            self.assertIsNone(rows)
            self.assertIn("Thread count",result.stdout+result.stderr)

    def test_pulse_invalid_parameters_fail_without_output(self):
        for mode in (0, 1):
            for verbose in (0, 1):
                for args in ("0 1 0 1p 1p 1p 0", "0 1 0 1p 1p 1p -1p", "0 1 -1p",
                             "0 1 0 -1p", "0 1 0 1p -1p", "0 1 0 1p 1p -1p",
                             "0 1 0 1p 1p 1p 8p 99"):
                    with self.subTest(mode=mode, verbose=verbose, args=args):
                        deck = f"V1 N 0 PULSE({args})\nR1 N 0 1k\n.tran 1p 8p 0 1p 0 DST\n.print V(N)\n.end\n"
                        result, rows = self.run_deck(deck, extra=("-a", str(mode), "-V", str(verbose)))
                        self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                        self.assertIn("Invalid PULSE parameters", result.stdout + result.stderr)
                        self.assertIsNone(rows)

    def test_pulse_large_cycle_count_has_defined_sample_values(self):
        step, period = 2.0 ** -40, 2.0 ** -104
        deck = (f"V1 N 0 PULSE(0 1 0 0 0 {period / 2:.17g} {period:.17g})\nR1 N 0 1k\n"
                f".tran {step:.17g} {8 * step:.17g} 0 {step:.17g} 0 DST\n.print V(N)\n.end\n")
        for mode in (0, 1):
            with self.subTest(mode=mode):
                result, rows = self.run_deck(deck, extra=("-a", str(mode)))
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertEqual(len(rows), 9)
                # Every sample is an exact multiple of PER, hence starts at 1 V.
                # This intentionally aliases the pulse; it does not resolve its physical frequency.
                for row in rows[1:]:
                    self.assertAlmostEqual(float(row[1]), 1.0, delta=1e-9)

    def test_custom_waveform_relative_path_and_stdin(self):
        deck = "V1 1 0 CUS(wave.dat 1p)\nR1 1 0 1k\n.tran 0.25p 2p DST\n.print V(1)\n.end\n"
        for stdin in (False, True):
            with self.subTest(stdin=stdin):
                result, rows = self.run_deck(deck, files={"wave.dat": "1 1 1 1\n"}, extra=("-a", "0"), stdin=stdin)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertGreater(len(rows), 1)
                for row in rows[1:]:
                    self.assertAlmostEqual(float(row[1]), 1.0, delta=1e-9)

    def test_custom_waveform_filename_case(self):
        for filename in ("Waveform.Data", "MixedDir/Waveform.Data"):
            for function in (f"CUS({filename} 1p)", f"cus ( {filename} 1p)",
                             f"CUS(\n+ {filename} 1p)", f"CUS(\n+{filename} 1p)"):
                with self.subTest(filename=filename, function=function):
                    deck = f"V1 N 0 {function}\nR1 N 0 1k\n.tran 0.25p 2p DST\n.print V(N)\n.end\n"
                    result, rows = self.run_deck(deck, files={filename: "1 1 1 1\n"}, extra=("-a", "0"))
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    self.assertGreater(len(rows), 1)
                    self.assertTrue(all(abs(float(row[1]) - 1.0) < 1e-9 for row in rows[1:]))

    def test_continuation_without_preceding_line(self):
        result, _ = self.run_deck("+ V1 N 0 DC 1\n" + self.SIMPLE + ".end\n", timeout=3)
        self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
        self.assertIn("Continuation has no preceding line", result.stdout + result.stderr)

    def test_blank_and_indented_comment_lines(self):
        result, _ = self.run_deck("\t\t\n\t* ignored comment\n\t# ignored comment\n" + self.SIMPLE + ".end\n", timeout=3)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_invalid_command_line(self):
        for args in (("--analysis=2",), ("--zebra", "1"), ("--aardvark=0",),
                     ("-m", "2"), ("-m", "1junk"), ("-V", "999"), ("-V", "1junk"),
                     ("-V", "999999999999999999999"), ("",), ("-",), ("--", ""),
                     ("-p",), ("-x", "1"), ("--help=1",)):
            with self.subTest(args=args):
                result, rows = self.run_deck(self.SIMPLE + ".end\n", extra=args, timeout=3)
                self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                self.assertIn("Command Line", result.stdout + result.stderr)
                self.assertIsNone(rows)

    def test_advertised_long_options_are_accepted(self):
        help_result = subprocess.run([str(BINARY), "--help"], capture_output=True, text=True, timeout=5)
        self.assertEqual(help_result.returncode, 0, help_result.stdout + help_result.stderr)
        advertised = set(re.findall(r"^-[A-Za-z], (--[A-Za-z]+)", help_result.stdout, re.MULTILINE))
        arguments = {"--analysis": ("--analysis=0",), "--help": ("--help",), "--input": ("--input",),
                     "--minimal": ("--minimal=1",), "--output": ("--output=output.csv",),
                     "--sanity": ("--sanity",), "--verbose": ("--verbose=1",), "--version": ("--version",), "--threads": ("--threads=2",),
                     "--accuracy": ("--accuracy",), "--blocks": ("--blocks",), "--reference": ("--reference",)}
        self.assertEqual(advertised, set(arguments))
        for option in advertised:
            with self.subTest(option=option):
                result, rows = self.run_deck(self.SIMPLE + ".end\n", extra=arguments[option], stdin=option == "--input")
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                if option not in ("--help", "--version"):
                    self.assertGreater(len(rows), 1)

    def test_output_preserves_input_files(self):
        for mode in ("relative", "hardlink", "file", "included", "iv"):
            with self.subTest(mode=mode), tempfile.TemporaryDirectory(prefix="preserve-", dir=pathlib.Path.cwd()) as tmp:
                root = pathlib.Path(tmp)
                path = root / "INPUT.CSV"
                deck = self.SIMPLE
                output = "./INPUT.CSV"
                if mode == "hardlink":
                    output = "ALIAS.CSV"
                elif mode == "file":
                    deck += ".file INPUT.CSV\n"
                    output = "safe.csv"
                elif mode == "included":
                    (root / "SOURCE.CSV").write_text("R2 N 0 2k\n")
                    deck += ".include SOURCE.CSV\n"
                    output = "SOURCE.CSV"
                elif mode == "iv":
                    deck += ".model M JJ(RTYPE=0 ICrit=100u RN=10 CAP=0.1p)\n.iv M 1u INPUT.CSV STEP=1u\n"
                    output = "safe.csv"
                path.write_text(deck + ".end\n")
                if mode == "hardlink":
                    os.link(path, root / output)
                before = {p: p.read_bytes() for p in root.iterdir()}
                result = subprocess.run([str(BINARY), "-m", "1", "-o", output, "INPUT.CSV"],
                                        cwd=root, capture_output=True, text=True, timeout=5)
                self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                self.assertIn("input file", result.stdout + result.stderr)
                for p, contents in before.items():
                    self.assertEqual(p.read_bytes(), contents, str(p))

    def test_nonfinite_derived_output_preserves_destinations(self):
        tail = ".tran 1p 5p 0 1p DST\n"
        cases = [
            (0, "V1 NP 0 DC 1E304\nV2 NN 0 DC -1E304\nR1 NP 0 1K\nR2 NN 0 1K\n"
             + tail + ".print V(NP,NN)\n", "V(NP,NN)"),
            (1, "P1 NP 0 DC 1E308\nP2 NN 0 DC -1E308\nR1 NP 0 1K\nR2 NN 0 1K\n"
             + tail + ".print P(NP,NN)\n", "P(NP,NN)"),
        ]
        for mode, deck, label in cases:
            for extension in ("csv", "dat", "raw", "stdout"):
                with self.subTest(mode=mode, label=label, extension=extension), \
                        tempfile.TemporaryDirectory(prefix="finite-", dir=pathlib.Path.cwd()) as tmp:
                    root = pathlib.Path(tmp)
                    destination = "output." + extension
                    (root / destination).write_text("preserved destination\n")
                    (root / "extra.csv").write_text("preserved extra\n")
                    (root / "input.cir").write_text(deck + ("" if extension == "stdout" else ".file extra.csv\n") + ".end\n")
                    command = [str(BINARY), "-m", "1", "-a", str(mode)]
                    if extension != "stdout":
                        command += ["-o", destination]
                    result = subprocess.run(command + ["input.cir"], cwd=root,
                                            capture_output=True, text=True, timeout=5)
                    self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                    self.assertIn('Non-finite output sample: "' + label + '"', result.stdout + result.stderr)
                    self.assertEqual((root / destination).read_text(), "preserved destination\n")
                    self.assertEqual((root / "extra.csv").read_text(), "preserved extra\n")
        result, rows = self.run_deck(cases[0][1].replace("1E304", "1E303"), extra=("-a", "0"))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        for row in rows[1:]:
            self.assertTrue(math.isfinite(float(row[1])))
            self.assertAlmostEqual(float(row[1]) / 1e303, 2.0, delta=2e-6)

    def test_recursive_includes(self):
        for files in ({"a.cir": ".include a.cir\n"},
                      {"a.cir": ".include b.cir\n", "b.cir": ".include a.cir\n"}):
            with self.subTest(files=files):
                result, _ = self.run_deck(".include a.cir\n" + self.SIMPLE + ".end\n", files=files, timeout=3)
                self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                self.assertIn("Cyclic include", result.stdout + result.stderr)

    def test_sanity_counts_do_not_change_circuit_solution(self):
        circuit = (".subckt CELL IN OUT\nR1 IN MID 1\nR2 MID OUT 2\n.ends\n"
                   "I1 0 A DC 1\nX1 A 0 CELL\n.tran 1p 5p DST\n.print V(A)\n")
        for extra_components, expected_voltage, crowded in [("", 3., False),
                ("RPAR A 0 6\nRTAIL A DANGLING 1\n", 2., True)]:
            for requested in ("CELL", "MISSING"):
                with self.subTest(crowded=crowded, requested=requested):
                    result, rows = self.run_deck(circuit + extra_components + ".end\n",
                                                 extra=("-a", "0", "-s", requested))
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    self.assertIn("Sanity check results:", result.stdout)
                    if requested == "MISSING":
                        self.assertIn("'MISSING' does not exist. Skip.", result.stdout)
                    else:
                        self.assertIn("'CELL':", result.stdout)
                    if crowded:
                        self.assertIn("Node 'A' looks overused (4)", result.stdout)
                        self.assertIn("Node 'DANGLING' looks either undefined or unused", result.stdout)
                    else:
                        self.assertIn("Everything looks fine!", result.stdout)
                    for row in rows[1:]:
                        self.assertAlmostEqual(float(row[1]), expected_voltage, delta=1e-9)

    def test_control_block_parameters_and_model(self):
        deck = ("I1 0 N DC 1\nR1 N 0 RES\n.control\nPARAM RES=2\n"
                "MODEL M JJ(CAP=0)\nTRAN 1P 5P DST\nPRINT V(N)\n.endc\n.end\n")
        for mode in (0, 1):
            result, rows = self.run_deck(deck, extra=("-a", str(mode)))
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            for row in rows[1:]:
                self.assertAlmostEqual(float(row[1]), 2.0, delta=1e-9)

    def test_piecewise_negative_first_time_is_rejected(self):
        for kind in ("PWL", "PWS"):
            result, rows = self.run_deck(f"V1 N 0 {kind}(-1P 1 2P 2)\nR1 N 0 1K\n"
                                         ".tran 0.1P 3P DST\n.print V(N)\n.end\n", extra=("-a", "0"))
            self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
            self.assertIn("First time must be finite and non-negative", result.stdout + result.stderr)
            self.assertIsNone(rows)

    def test_file_output_formats_preserve_values_and_units(self):
        for extension in ("csv", "dat", "raw"):
            with self.subTest(extension=extension), tempfile.TemporaryDirectory(prefix="formats-", dir=pathlib.Path.cwd()) as tmp:
                root = pathlib.Path(tmp)
                deck = ("V1 N 0 DC 1\nR1 N 0 1K\n.tran 1P 5P 0 1P 0 DST\n"
                        + f".file selected.{extension}\n.print V(N) P(N) I(R1)\n.end\n")
                (root / "input.cir").write_text(deck)
                result = subprocess.run([str(BINARY), "-m", "1", "-a", "0", "-o", "all.csv", "input.cir"],
                                        cwd=root, capture_output=True, text=True, timeout=5)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                baseline = [[float(x) for x in row] for row in list(csv.reader((root / "all.csv").read_text().splitlines()))[1:]]
                text = (root / ("selected." + extension)).read_text()
                if extension == "raw":
                    self.assertIn("No. Variables: 4", text)
                    self.assertIn("No. Points: 5", text)
                    for label in ("time Seconds", "V(N) Voltage", "P(N) Phase", "R1#branch Current"):
                        self.assertIn(label, text)
                    values = [line.split() for line in text.split("Values:\n", 1)[1].splitlines() if line.strip()]
                    selected = []
                    for i in range(5):
                        self.assertEqual(int(values[4 * i][0]), i)
                        selected.append([float(values[4 * i][1]), *[float(values[4 * i + k][0]) for k in (1, 2, 3)]])
                else:
                    selected = [[float(x) for x in row] for row in
                                (list(csv.reader(text.splitlines()))[1:] if extension == "csv"
                                 else [line.split() for line in text.splitlines()[1:]])]
                self.assertEqual(len(selected), len(baseline))
                for actual, expected in zip(selected, baseline):
                    self.assertEqual(len(actual), 4)
                    self.assertAlmostEqual(actual[1], 1.0, delta=1e-9)
                    self.assertAlmostEqual(actual[3], .001, delta=1e-12)
                    for a, b in zip(actual, expected):
                        self.assertTrue(math.isfinite(a))
                        self.assertAlmostEqual(a, b, delta=5e-6 * abs(b) + 1e-15)

    def test_progress_display_does_not_change_the_files(self):
        deck = ("I1 0 1 PULSE(0 .3m 1p 1p 1p 4p 9p)\nR1 1 0 5\nL1 1 2 2p\nB1 2 0 JM\n"
                + ".model JM JJ(RTYPE=0 ICRIT=.1m CAP=.05p RN=8)\n.tran .1p 20p 0 .5p\n")
        # Without requests every node is recorded, which the new engine leaves to the previous one.
        for requests, extension, engine in ((".print V(1) P(2) I(L1)\n", "csv", []), (".print V(1) P(2) I(L1)\n", "dat", ["-b"]),
                                            (".print V(1) P(2) I(L1)\n", "raw", ["-r"]), ("", "csv", []), ("", "raw", ["-r"]),
                                            ("", "dat", ["-a", "0"])):
            with self.subTest(requests=requests, extension=extension, engine=engine), \
                    tempfile.TemporaryDirectory(prefix="progress-", dir=pathlib.Path.cwd()) as tmp:
                root = pathlib.Path(tmp)
                (root / "input.cir").write_text(deck + requests + ".end\n")
                files, shown = [], []
                for name, options in (("quiet", ["-m", "1"]), ("shown", [])):
                    result = subprocess.run([str(BINARY), *options, *engine, "-o", name + "." + extension, "input.cir"],
                                            cwd=root, capture_output=True, text=True, timeout=5)
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    text = (root / (name + "." + extension)).read_text()
                    files.append(re.sub(r"^(Title|Date): .*\n", "", text, flags=re.M))
                    shown.append(result.stdout)
                self.assertIn("V(2)" if "-a" in engine else "P(2)" if extension != "raw" else "P(2) Phase", files[0])
                self.assertEqual(files[0], files[1])
                self.assertNotIn("%", shown[0])
                for status in ("Simulating", "Writing Output", *([] if requests else ["Formatting Output"])):
                    self.assertIn("100% " + status, shown[1])

    def test_seed_reporting_and_auto_replay(self):
        noisy = "I1 0 N DC 0\nR1 N 0 50\n.temp 4.2\n.neb 500g\n.tran 0.1p 20p DST\n.print V(N)\n"
        result, first = self.run_deck(noisy + ".option SEED=AUTO\n.end\n", extra=("-V", "1"))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        match = re.search(r"RNG seed:\s*(\d+)", result.stdout)
        self.assertIsNotNone(match, result.stdout)
        result, replay = self.run_deck(noisy + f".option SEED={match.group(1)}\n.end\n", extra=("--verbose=1",))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(first, replay)
        self.assertGreater(len({row[1] for row in first[1:]}), 1)
        result, _ = self.run_deck(self.SIMPLE + ".option SEED=18446744073709551615\n.end\n", extra=("-V", "1"))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("RNG seed: 18446744073709551615", result.stdout)
        for seed in ("18446744073709551616", "2^64", "1.5", "-1", "1e99"):
            with self.subTest(seed=seed):
                result, rows = self.run_deck(self.SIMPLE + f".option SEED={seed}\n.end\n")
                self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                self.assertIsNone(rows)

    def test_explicit_stdin_overrides_filename(self):
        # --input deliberately ignores a positional file, wherever it appears.
        with tempfile.TemporaryDirectory(prefix="stdin-", dir=pathlib.Path.cwd()) as tmp:
            result = subprocess.run([str(BINARY), "--input", "ignored.cir", "-m", "1", "-o", "out.csv"],
                                    input=self.SIMPLE + ".end\n", cwd=tmp, capture_output=True, text=True, timeout=3)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertTrue((pathlib.Path(tmp) / "out.csv").exists())

    def test_output_failure_and_unsupported_format(self):
        for filename, diagnostic in (("missing/output.csv", "Cannot open the requested file for output"),
                                     ("output.xlsx", "Unknown output type")):
            with self.subTest(filename=filename), tempfile.TemporaryDirectory(prefix="output-", dir=pathlib.Path.cwd()) as tmp:
                root = pathlib.Path(tmp)
                (root / "input.cir").write_text(self.SIMPLE + ".end\n")
                result = subprocess.run([str(BINARY), "-m", "1", "-o", filename, "input.cir"],
                                        cwd=root, capture_output=True, text=True, timeout=3)
                self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                self.assertIn(diagnostic, result.stdout + result.stderr)
                self.assertFalse((root / filename).exists())

    def test_output_write_failures(self):
        # Linux supplies a real device that opens successfully and rejects writes.
        # Other platforms still run the portable failing-flush library regression.
        if not sys.platform.startswith("linux"):
            return
        self.assertTrue(pathlib.Path("/dev/full").exists(), "Linux write-failure fixture unavailable")
        for kind in ("csv", "dat", "raw", "file", "iv", "stdout"):
            with self.subTest(kind=kind), tempfile.TemporaryDirectory(prefix="write-failure-", dir=pathlib.Path.cwd()) as tmp:
                root = pathlib.Path(tmp)
                deck = self.SIMPLE
                target = root / ("full." + (kind if kind in ("csv", "dat", "raw") else "csv"))
                target.symlink_to("/dev/full")
                args = ["-o", str(target)]
                if kind == "file":
                    deck += f".file {target}\n.print V(N)\n"
                    args = []
                elif kind == "iv":
                    deck += f".model M JJ(RTYPE=0 ICrit=100u RN=10 CAP=0)\n.iv M 1u {target} STEP=1u\n"
                    args = ["-o", str(root / "transient.csv")]
                if kind == "stdout":
                    with pathlib.Path("/dev/full").open("wb") as sink:
                        result = subprocess.run([str(BINARY), "-m", "0"], input=deck + ".end\n", cwd=root,
                                                stdout=sink, stderr=subprocess.PIPE, text=True, timeout=5)
                    destination = "standard output"
                else:
                    result = subprocess.run([str(BINARY), "-m", "1", *args], input=deck + ".end\n", cwd=root,
                                            capture_output=True, text=True, timeout=5)
                    destination = str(target)
                self.assertIn(result.returncode, (1, 255, 4294967295), result.stderr)
                self.assertIn("Failed to write or close output: " + destination, result.stderr)

    def test_invalid_transient(self):
        for parameters in ("-1p 5p", "0 5p", "1p -5p", "1p", "1p 5p 0 -1p",
                           "1p 5p 10p", "1p 5p 0 1p -1p", "1p 1E200", "1p 5p 4.9p", "1p 1.5p 1p"):
            with self.subTest(parameters=parameters):
                result, _ = self.run_deck(
                    f"V1 1 0 DC 1\nR1 1 0 1k\n.tran {parameters} DST\n.print V(1)\n.end\n"
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("Invalid transient analysis", result.stdout + result.stderr)

    def test_unrepresentable_result_storage_fails_cleanly(self):
        # The count fits int64 but exceeds vector<double>::max_size(); no large
        # allocation is attempted and no physical-memory pressure is induced.
        deck = self.SIMPLE.replace(".tran 1p 5p DST", ".tran 1 8e18 DST") + ".end\n"
        result, rows = self.run_deck(deck, timeout=3)
        self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
        self.assertIn("Cannot allocate transient result storage", result.stderr)
        self.assertIsNone(rows)

    def test_last_sample_window_and_clamped_fir(self):
        deck = "V1 N 0 DC 1\nR1 N 0 10\n.tran {} DST\n.print V(N)\n.end\n"
        result, rows = self.run_deck(deck.format("1p 5p 4p"), extra=("-a", "0"))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(len(rows), 2)
        self.assertAlmostEqual(float(rows[1][0]), 4e-12, delta=1e-20)
        result, rows = self.run_deck(deck.format("1p 5p 0 1p 1e100"), extra=("-a", "0"))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertTrue(all(abs(float(row[1]) - 1.0) < 1e-9 for row in rows[1:]))

    def test_invalid_parameter_expressions(self):
        for expression in ("{}", "1+", "1+*2", "(2)3", "SIN()", "(1]", "2/(3-"):
            with self.subTest(expression=expression):
                result, _ = self.run_deck(
                    f".param A={expression}\nV1 1 0 DC A\nR1 1 0 1k\n.tran 1p 5p DST\n.print V(1)\n.end\n",
                    timeout=2,
                )
                self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                self.assertIn("Parsing", result.stdout + result.stderr)

    def test_small_valid_transient(self):
        result, rows = self.run_deck("V1 1 0 DC 1\nR1 1 0 1k\n.tran 1p 5p DST\n.print V(1)\n.end\n")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertGreater(len(rows), 1)
        self.assertAlmostEqual(float(rows[-1][1]), 1.0, delta=1e-6)

    def test_legacy_uic_token(self):
        result, _ = self.run_deck("V1 1 0 DC 1\nR1 1 0 1k\n.tran 1p 5p 0 1p 0 UIC\n.print V(1)\n.end\n")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_recursive_subcircuits(self):
        for definitions in (
            ".subckt LOOP P N\nX2 LOOP P N\n.ends\n",
            ".subckt LOOP P N\nX2 OTHER P N\n.ends\n.subckt OTHER P N\nX3 LOOP P N\n.ends\n",
        ):
            with self.subTest(definitions=definitions):
                result, _ = self.run_deck(
                    "X1 LOOP 1 0\n" + definitions + ".tran 1p 5p DST\n.print V(1)\n.end\n", timeout=2
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("Recursive subcircuit", result.stdout + result.stderr)

    def test_valid_nested_subcircuits(self):
        result, rows = self.run_deck(
            "V1 1 0 DC 1\nX1 OUTER 1 0\n"
            ".subckt OUTER P N\nX2 INNER P N\n.ends\n"
            ".subckt INNER P N\nR1 P N 1k\n.ends\n"
            ".tran 1p 5p DST\n.print V(1)\n.end\n"
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertAlmostEqual(float(rows[-1][1]), 1.0, delta=1e-6)

    def test_hierarchical_pin_alias_issue81(self):
        # Supplied #81 circuit: 1 A through 10 ohm gives 10 V.
        deck = ("X1 TEST 1 0\nI1 0 1 1.0\n.subckt TEST IN GND\nR1 IN GND 10.0\n.ends\n"
                ".tran 0.25p 5n 0 1p\n.print V(IN.X1) V(GND.X1) V(0,IN.X1)\n.end\n")
        for mode in (0, 1):
            with self.subTest(mode=mode):
                result, rows = self.run_deck(deck, extra=("-a", str(mode)))
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertEqual(len(rows[0]), 4)
                self.assertIn("IN|X1", rows[0][1])
                for value, expected in zip(map(float, rows[-1][1:]), (10, 0, -10)):
                    self.assertAlmostEqual(value, expected, delta=2e-6)

    def test_nested_and_independent_pin_aliases(self):
        deck = ("X1 OUTER A 0\nX3 OUTER B 0\nI1 0 A DC 1\nI2 0 B DC 2\n"
                ".subckt OUTER P N\nX2 INNER P N\n.ends\n.subckt INNER IN RET\nR1 IN RET 10\n.ends\n"
                ".tran 0.25p 20p\n.print V(IN.X2.X1) V(RET.X2.X1) V(P.X1) V(IN.X2.X3) I(R1.X2.X1)\n.end\n")
        result, rows = self.run_deck(deck, extra=("-a", "0"))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(len(rows[0]), 6)
        for value, expected in zip(map(float, rows[-1][1:]), (10, 0, 10, 20, 1)):
            self.assertAlmostEqual(value, expected, delta=2e-6)

    def test_requested_parallel_capacitors_are_not_merged(self):
        deck = ("X1 OUTER N\nI1 0 N PWL(0 0 10p 100u)\n"
                ".subckt OUTER P\nX2 CELL P\n.ends\n"
                ".subckt CELL P\nC1 P 0 1p\nC2 P 0 3p\nR1 P 0 5\n.ends\n"
                ".tran 0.1p 40p 0 0.1p\n.print {}\n.end\n")

        def run(request, mode):
            result, rows = self.run_deck(deck.format(request), extra=("-a", str(mode), "-V", "1"))
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            count = int(re.search(r"Component count:\s*(\d+)", result.stdout).group(1))
            return count, [float(row[1]) for row in rows[1:]]

        for mode in (0, 1):
            traces = {}
            for name in ("C1", "C2"):
                expected = run(f"I({name}|X2|X1)", mode)
                for request in (f"I({name}.X2.X1)", f"@{name}.X2.X1[C]", f"DEVI {name}.X2.X1"):
                    with self.subTest(mode=mode, request=request):
                        self.assertEqual(run(request, mode), expected)
                traces[name] = expected[1]
            self.assertGreater(max(traces["C1"]), 1e-5)
            for first, second in zip(traces["C1"], traces["C2"]):
                self.assertAlmostEqual(second, 3 * first, delta=1e-10)
            # Unrequested parallel capacitors must still collapse into one device.
            self.assertEqual(run("V(N)", mode)[0], run("I(C1.X2.X1)", mode)[0] - 1)

    def test_formal_ground_pin_can_be_connected_to_a_node(self):
        deck = ("X1 TEST A B\nI1 0 A DC 1\nR0 B 0 5\n.subckt TEST IN GND\nR1 IN GND 10\n.ends\n"
                ".tran 0.25p 20p\n.print V(A) V(B) V(GND.X1) V(IN.X1,GND.X1)\n.end\n")
        result, rows = self.run_deck(deck, extra=("-a", "0"))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(len(rows[0]), 5)
        for value, expected in zip(map(float, rows[-1][1:]), (15, 5, 5, 10)):
            self.assertAlmostEqual(value, expected, delta=2e-6)

    def test_invalid_output_requests_fail(self):
        for request in ("V(NO_SUCH_NODE)", "I(NO_SUCH_DEVICE)", "V(IN.UNKNOWN)",
                        "Q(N)", "V()", "I()", "DEVV", "", "V(N,0,0)",
                        "NODEV N 0 0", "DEVI R1 R1", "PHASE R1 R1", "TRAN",
                        "V(N,)", "V(N,,0)", "I(R1,)"):
            with self.subTest(request=request):
                deck = self.SIMPLE[:self.SIMPLE.index(".print")] + f".print {request}\n.end\n"
                result, _ = self.run_deck(deck, timeout=3)
                self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                self.assertIn("Controls", result.stdout + result.stderr)

    def test_device_differences_and_current_alias(self):
        deck = ("V1 A 0 DC 1\nI1 A 0 DC 0.125\nR1 A B 1\nR3 B C 0.5\nR4 C 0 0.5\n"
                ".tran 0.25p 20p\n.print V(R1,R3) C(R1) I(R1,R3) V(I1) C(R1,I1) V(R1,A) I(V1)\n.end\n")
        for mode in (0, 1):
            with self.subTest(mode=mode):
                result, rows = self.run_deck(deck, extra=("-a", str(mode)))
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertEqual(len(rows[0]), 8)
                for value, expected in zip(map(float, rows[-1][1:]), (0.25, 0.5, 0, 1, 0.375, -0.5, -0.625)):
                    self.assertAlmostEqual(value, expected, delta=2e-6)

    def test_only_exact_ground_names_are_reserved(self):
        for name in ("GNDREF", "AGND", "LOCALGNDNODE"):
            for mode in (0, 1):
                with self.subTest(name=name, mode=mode):
                    deck = (f"V1 A 0 DC 1\nR1 A {name} 10\nR2 {name} 0 10\n"
                            f".tran 0.25p 20p\n.print V({name}) I(R1)\n.end\n")
                    result, rows = self.run_deck(deck, extra=("-a", str(mode)))
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    self.assertAlmostEqual(float(rows[-1][1]), 0.5, delta=2e-6)
                    self.assertAlmostEqual(float(rows[-1][2]), 0.05, delta=2e-6)

    def test_phase_trace_differences(self):
        deck = ("P1 A 0 DC 1.2\nP2 B 0 DC 0.3\nR1 A 0 10\nR2 B 0 10\n"
                ".tran 0.25p 20p\n.print P(R1,R2) P(A,B) P(P2,P1)\n.end\n")
        result, rows = self.run_deck(deck, extra=("-a", "1"))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(len(rows[0]), 4)
        for value, expected in zip(map(float, rows[-1][1:]), (0.9, 0.9, -0.9)):
            self.assertAlmostEqual(value, expected, delta=2e-6)

    def test_noisy_current_output_obeys_kcl(self):
        waves = ("NOISE(1p 0 1p)", "PNOISE(1p 1 0 1p 100p 16)")
        for waveform in waves:
            for mode in (0, 1):
                for terminal, sign in (("0 N", 1), ("N 0", -1)):
                    for filtering in ("0 1p", "0 3p 4p"):
                        with self.subTest(waveform=waveform, mode=mode, terminal=terminal, filtering=filtering):
                            deck = (f"I1 {terminal} {waveform}\nR1 N 0 10\n.option SEED=123\n"
                                    f".tran 1p 100p {filtering} DST\n.print I(I1) I(R1) I(I1,R1)\n.end\n")
                            result, rows = self.run_deck(deck, extra=("-a", str(mode)))
                            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                            self.assertGreater(len(rows), 2)
                            for row in rows[1:]:
                                source, resistor, difference = map(float, row[1:])
                                tolerance = 2e-6 * max(abs(source), abs(resistor)) + 1e-20
                                self.assertAlmostEqual(resistor, sign * source, delta=tolerance)
                                self.assertAlmostEqual(difference, source - resistor, delta=tolerance)

    def test_differential_source_history_without_single_source_trace(self):
        deck = ("I1 P N NOISE(1p 0 1p)\nRP P 0 10\nRN N 0 20\n.option SEED=321\n"
                ".tran 1p 100p 0 1p DST\n.print I(RP) I(RN) I(RP,I1) I(RN,I1)\n.end\n")
        for mode in (0, 1):
            with self.subTest(mode=mode):
                result, rows = self.run_deck(deck, extra=("-a", str(mode)))
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                for row in rows[1:]:
                    positive, negative, first, second = map(float, row[1:])
                    tolerance = 2e-6 * max(abs(positive), abs(negative)) + 1e-20
                    self.assertAlmostEqual(positive + negative, 0, delta=tolerance)
                    self.assertAlmostEqual(first, 2 * positive, delta=tolerance)
                    self.assertAlmostEqual(second, 0, delta=tolerance)

    def test_requesting_source_history_does_not_change_simulation(self):
        base = ("I1 0 N NOISE(1p 0 1p)\nR1 N 0 10\nI2 0 0 NOISE(2p 0 1p)\n"
                ".option SEED=991\n.tran 1p 100p 0 1p DST\n.print I(R1){}\n.end\n")
        result, plain = self.run_deck(base.format(""), extra=("-a", "0"))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        result, captured = self.run_deck(base.format(" I(I1) I(I2)"), extra=("-a", "0"))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual([row[:2] for row in plain], [row[:2] for row in captured])
        self.assertGreater(len({row[3] for row in captured[1:]}), 1)

    def test_named_subcircuit_parameters_issue_81(self):
        for mode in (0, 1):
            for defaults, override, expected in (("", "RES=10.0", 10),
                                                   (" RES=10", "RES=5.0", 5),
                                                   (" PARAMS: RES = 10", "", 10)):
                with self.subTest(mode=mode, defaults=defaults, override=override):
                    deck = (f"X1 TEST 1 0 {override}\nI1 0 1 1.0\n"
                            f".subckt TEST IN GND{defaults}\nR1 IN GND RES\n.ends\n"
                            ".tran 0.25p 5n 0 1p\n.print V(1) V(IN.X1)\n.end\n")
                    result, rows = self.run_deck(deck, extra=("-a", str(mode)))
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    for row in rows[1:]:
                        for value in map(float, row[1:]):
                            self.assertAlmostEqual(value, expected, delta=2e-6 * expected)

    def test_instance_replaces_device_values(self):
        new = {"R1": "3", "C1": "2p", "L1": "7p", "K1": "0.3", "E1": "3", "G1": "0.2", "T1": "4p", "B1": "0.5", "B2": "50u"}
        old = {"R1": "2", "C1": "1p", "L1": "5p", "K1": "0.1", "E1": "2", "G1": "0.1", "T1": "2p", "B1": "1", "B2": "100u"}

        def simulate(values, instance=""):
            result, rows = self.run_deck(
                ".model jj jj(rtype=1,vg=2.8m,cap=0.07p,r0=160,rn=16,icrit=0.1m)\n.subckt CELL A B\n"
                "R1 A 0 {R1}\nC1 A 0 {C1}\nL1 A M {L1}\nL2 M 0 5p\nK1 L1 L2 {K1}\nE1 E 0 A 0 {E1}\nR2 E 0 1\nG1 G 0 A 0 {G1}\n"
                "R3 G 0 1\nT1 A 0 B 0 TD={T1} Z0=2\nR4 B 0 2\nB1 B 0 jj AREA={B1}\nB2 B 0 jj IC={B2}\n.ends\n".format(**values)
                + f"I1 0 1 pwl(0 0 5p 200u)\nX1 CELL 1 2 {instance}\n.tran 0.1p 60p 0 1p\n"
                ".print V(1) V(2) V(E|X1) V(G|X1) P(B1|X1) P(B2|X1) I(L1|X1)\n.end\n")
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            return rows

        self.assertEqual(simulate(old, " ".join("=".join(item) for item in new.items())), simulate(new))
        self.assertNotEqual(simulate(old), simulate(new))

    def test_unknown_model_parameter_warns(self):
        for model, use in (("jj(rtype=1, flavor=3)", "B1 1 0 m"), ("ptl(flavor=3)", "T1 1 0 2 0 m Z0=5 TD=2p")):
            result, _ = self.run_deck(f"I1 0 1 1u\nR1 1 0 5\n{use}\n.model m {model}\n.tran 0.1p 5p\n.print V(1)\n.end\n")
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertIn("FLAVOR", result.stdout + result.stderr)

    def test_missing_subcircuit(self):
        result, _ = self.run_deck("V1 1 0 DC 1\nX1 NOWHERE 1 0\n.tran 1p 5p\n.print V(1)\n.end\n")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("subcircuit", result.stdout + result.stderr)

    def test_nested_parameter_scopes_and_independent_instances(self):
        deck = (".param RES=7\n.param EXTRA=1\n"
                "X1 A 0 OUTER RES={RES+3}\nX2 OUTER B 0 RES=20\n"
                "I1 0 A 1\nI2 0 B 1\n"
                ".subckt OUTER IN GND RES=1\n.param DERIVED=RES+EXTRA\n"
                "XCH IN GND CHILD RES = {RES*2}\n.ends\n"
                ".subckt CHILD IN GND RES=2\n.param TOTAL=RES+DERIVED\n"
                "R1 IN GND TOTAL\n.ends\n"
                ".tran 1p 8p\n.print V(A) V(B) V(IN.XCH.X1) V(IN.XCH.X2)\n.end\n")
        for mode in (0, 1):
            result, rows = self.run_deck(deck, extra=("-a", str(mode), "-V", "2"))
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            for row in rows[1:]:
                for value, expected in zip(map(float, row[1:]), (31, 61, 31, 61)):
                    self.assertAlmostEqual(value, expected, delta=2e-6 * expected)

    def test_legacy_component_overrides_and_parameter_precedence(self):
        deck = (".param SCALE=2\nX1 CELL A 0 R1={3*SCALE}\n"
                "X2 PARENT B 0 R1|XC=9\nX3 DECLARED C 0 R1=12\n"
                "I1 0 A 1\nI2 0 B 1\nI3 0 C 1\n"
                ".subckt CELL IN RET\nR1 IN RET 10\n.ends\n"
                ".subckt PARENT IN RET\nXC IN RET CELL\n.ends\n"
                ".subckt DECLARED IN RET R1=5\nR1 IN RET {2*R1}\n.ends\n"
                ".tran 1p 8p\n.print V(A) V(B) V(C)\n.end\n")
        for mode in (0, 1):
            result, rows = self.run_deck(deck, extra=("-a", str(mode)))
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            for row in rows[1:]:
                for value, expected in zip(map(float, row[1:]), (6, 9, 24)):
                    self.assertAlmostEqual(value, expected, delta=2e-6 * expected)

    def test_scoped_junction_models_and_global_shadowing(self):
        deck = (".param BASE=100u\n.model JM JJ(RTYPE=0 IC=900u RN=10 CAP=0.1p)\n"
                "P1 A 0 DC 1.5707963267948966\nP2 B 0 DC 1.5707963267948966\n"
                "X1 CELL A 0 CRIT={BASE}\nX2 CELL B 0 CRIT={2*BASE}\n"
                ".subckt CELL IN RET CRIT=300u\n.param SCALE=2\n"
                ".model JM JJ(RTYPE=0 IC={CRIT*SCALE} RN=10 CAP=0.1p)\n"
                "B1 IN RET JM\nXCH IN RET CHILD\n.ends\n"
                ".subckt CHILD IN RET\nB1 IN RET JM AREA=0.5\n.ends\n"
                ".tran 0.1p 20p\n.print I(B1.X1) I(B1.X2) I(B1.XCH.X1) I(B1.XCH.X2)\n.end\n")
        for mode in (0, 1):
            result, rows = self.run_deck(deck, extra=("-a", str(mode)))
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            for row in rows[-10:]:
                for value, expected in zip(map(float, row[1:]), (200e-6, 400e-6, 100e-6, 200e-6)):
                    self.assertAlmostEqual(value, expected, delta=2e-6 * expected)

    def test_instance_scope_does_not_collide_with_type_name(self):
        deck = ("X1 X1 N 0 RES=12\nI1 0 N 1\n"
                ".subckt X1 IN RET RES=5\nR1 IN RET RES\n.ends\n"
                ".subckt UNUSED IN RET\nR1 IN RET REQUIRED_AT_INSTANCE\n.ends\n"
                ".tran 1p 5p\n.print V(N)\n.end\n")
        result, rows = self.run_deck(deck, extra=("-V", "2"))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertTrue(all(abs(float(row[1]) - 12) < 24e-6 for row in rows[1:]))

    def test_invalid_instance_parameters(self):
        base = ("X1 CELL N 0 {}\nI1 0 N 1\n.subckt CELL IN RET RES=10\n"
                "R1 IN RET RES\n.ends\n.tran 1p 5p\n.print V(N)\n.end\n")
        for assignment in ("RES=", "RES=1 RES=2", "RES=MISSING", "RES={1+}", "RES={1+2", "RES==1"):
            with self.subTest(assignment=assignment):
                result, rows = self.run_deck(base.format(assignment), timeout=3)
                self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                self.assertIsNone(rows)
                self.assertIn("Parsing", result.stdout + result.stderr)
        cycle = base.format("").replace("RES=10", "RES=OTHER OTHER=RES")
        result, rows = self.run_deck(cycle, timeout=3)
        self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
        self.assertIn("RES", result.stdout + result.stderr)
        self.assertIsNone(rows)

    def test_initial_phase_voltage_output_matches_ideal_source(self):
        for startup in ("", " DST"):
            for timing in ("1p 5p", "1p 1p", "1p 5p 0 1p 2p", "1e-30 5e-30"):
                with self.subTest(startup=startup, timing=timing):
                    deck = ("V1 N 0 DC 1\nR1 N 0 10\n" + f".tran {timing}{startup}\n"
                            ".print V(N) V(R1) V(V1)\n.end\n")
                    result, rows = self.run_deck(deck, extra=("-a", "1"))
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    self.assertGreater(len(rows), 1)
                    for row in rows[1:]:
                        for value in map(float, row[1:]):
                            self.assertAlmostEqual(value, 1.0, delta=2e-6)

    def test_phase_voltage_conversion_for_time_varying_source(self):
        for startup in ("", " DST"):
            deck = ("V1 A B PWL(0 0 1p 1 2p 0.5 5p 0.5)\nR1 A B 10\nR0 B 0 5\n"
                    + f".tran 0.25p 5p{startup}\n.print V(A,B) V(R1) V(V1)\n.end\n")
            result, rows = self.run_deck(deck, extra=("-a", "1"))
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            for row in rows[1:]:
                t = float(row[0]) / 1e-12
                expected = t if t < 1 else (1 - 0.5 * (t - 1) if t < 2 else 0.5)
                for value in map(float, row[1:]):
                    self.assertAlmostEqual(value, expected, delta=2e-6)

    def test_unrepresentable_startup_interval(self):
        deck = "I1 0 N DC 1\nL1 N 0 1p\n.tran 1e308 1e308{}\n.print I(L1)\n.end\n"
        result, _ = self.run_deck(deck.format(""))
        self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
        self.assertIn("Startup interval exceeds", result.stdout + result.stderr)
        result, rows = self.run_deck(deck.format(" DST"))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertAlmostEqual(float(rows[1][1]), 1.0, delta=2e-6)

    def test_node_phase_preserves_junction_startup_history(self):
        for startup in ("", " DST"):
            for timing in ("0.01p 2p", "0.01p 0.01p", "0.01p 2p 0 0.03p 0.04p",
                           "0.01p 2p 0.5p 0.03p"):
                for floating in (False, True):
                    terminal = "A B" if floating else "A 0"
                    deck = (f"V1 {terminal} DC 0.1m\nB1 {terminal} JM\n"
                            + ("V2 B 0 DC 0.05m\nR0 B 0 10\n" if floating else "")
                            + ".model JM JJ(RTYPE=0 IC=100u RN=10 CAP=0.1p)\n"
                            + f".tran {timing}{startup}\n"
                            + (".print P(A,B) P(B1) P(B) P(B1,R0)\n" if floating else ".print P(A) P(B1)\n")
                            + ".end\n")
                    for mode in (0, 1):
                        with self.subTest(startup=startup, timing=timing, floating=floating, mode=mode):
                            result, rows = self.run_deck(deck, extra=("-a", str(mode)))
                            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                            self.assertGreater(len(rows), 1)
                            for row in rows[1:]:
                                values = list(map(float, row[1:]))
                                tolerance = 3e-6 * max(abs(v) for v in values) + 1e-9
                                self.assertAlmostEqual(values[0], values[1], delta=tolerance)
                                if floating:
                                    self.assertAlmostEqual(values[3], values[1] - values[2], delta=tolerance)

    def test_constant_phase_source_has_continuous_startup_history(self):
        # A warm constant phase has dphi/dt=0. A cold step retains the BDF2
        # impulse (3/2, -1/2), whose total area is sigma*delta(phi).
        sigma_si = 6.62607015e-34 / (4 * math.pi * 1.602176634e-19)
        for startup in ("", " DST"):
            for mode in (0, 1):
                with self.subTest(startup=startup, mode=mode):
                    deck = (f"P1 N 0 DC 1\nR1 N 0 10\n.tran 0.1p 2p{startup}\n"
                            ".print P(N) V(N) I(R1)\n.end\n")
                    result, rows = self.run_deck(deck, extra=("-a", str(mode)))
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    for i, row in enumerate(rows[1:]):
                        phase, voltage, current = map(float, row[1:])
                        coefficient = (1.5 if i == 0 else -.5 if i == 1 else 0) if startup else 0
                        expected = sigma_si / 1e-13 * coefficient
                        self.assertAlmostEqual(phase, 1, delta=2e-6)
                        self.assertAlmostEqual(voltage, expected, delta=2e-6 * abs(expected) + 1e-12)
                        self.assertAlmostEqual(current, expected / 10, delta=2e-7 * abs(expected) + 1e-13)

    def test_seeded_phase_sources_agree_between_modes(self):
        for waveform in ("NOISE(1p 0 1p)", "PNOISE(0.001 1 0 1p 100p 16)",
                         "FNOISE(0.001 1 0.05 0 1p 100p 16)"):
            for startup in ("", " DST"):
                for filtering in ("0 0.1p", "0.5p 0.3p 0.4p"):
                    with self.subTest(waveform=waveform, startup=startup, filtering=filtering):
                        deck = (f"P1 A B {waveform}\nR1 A B 10\nR0 B 0 5\n.option SEED=123\n"
                                f".tran 0.1p 20p {filtering}{startup}\n.print P(A,B) P(P1) I(R1)\n.end\n")
                        observed = []
                        for mode in (0, 1):
                            result, rows = self.run_deck(deck, extra=("-a", str(mode)))
                            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                            observed.append(rows)
                        self.assertEqual(len(observed[0]), len(observed[1]))
                        for first, second in zip(observed[0][1:], observed[1][1:]):
                            self.assertEqual(first[0], second[0])
                            for column, (a, b) in enumerate(zip(map(float, first[1:]), map(float, second[1:]))):
                                tolerance = 3e-6 * max(abs(a), abs(b)) + (1e-9 if column < 2 else 1e-13)
                                self.assertAlmostEqual(a, b, delta=tolerance)

    def test_capacitor_initial_voltage_requires_dst(self):
        for assignment in ("IC=1m", "IC = 1m", "IC={2*0.5m}"):
            for mode in (0, 1):
                with self.subTest(assignment=assignment, mode=mode):
                    deck = f"R1 N 0 10\nC1 N 0 1p {assignment}\n.tran 0.1p 2p\n.print V(N)\n.end\n"
                    result, rows = self.run_deck(deck, extra=("-a", str(mode)))
                    self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                    self.assertIn("capacitor IC requires .TRAN ... DST", result.stdout + result.stderr)
                    self.assertIsNone(rows)
        # IC remains a valid node name; the diagnostic applies to trailing options.
        result, rows = self.run_deck("R1 IC 0 10\nC1 IC 0 1p\n.tran 0.1p 2p DST\n.print V(IC)\n.end\n")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertTrue(all(float(row[1]) == 0 for row in rows[1:]))

    def test_invalid_junction_model_domains(self):
        for assignment, diagnostic in (("RTYPE=1e30", "RTYPE"), ("RTYPE=0.5", "RTYPE"),
                                       ("RTYPE=3", "RTYPE"), ("D=2", "D must"), ("D=-0.1", "D must"),
                                       ("RN=0", "RN"), ("RN=-1", "RN"), ("R0=0", "R0"),
                                       ("CAP=-0.1p", "CAP"), ("TC=0", "TC"), ("T=-1", "T must"),
                                       ("T=10 TC=9.1", "T must"), ("DELV=0", "DELV"), ("ICFCT=0", "ICFCT")):
            for mode in (0, 1):
                with self.subTest(assignment=assignment, mode=mode):
                    deck = ("P1 N 0 DC 0.3\nB1 N 0 JM\n"
                            f".model JM JJ(IC=100u RN=10 CAP=0.1p {assignment})\n"
                            ".tran 0.1p 1p\n.print I(B1)\n.end\n")
                    result, rows = self.run_deck(deck, extra=("-a", str(mode)))
                    self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                    self.assertIn(diagnostic, result.stdout + result.stderr)
                    self.assertIsNone(rows)

    def test_missing_junction_model(self):
        # JM exists in the subcircuit only, so the junction outside cannot use it.
        deck = ("P1 N 0 DC 0.3\n{}\nX1 CELL N 0\n.subckt CELL IN RET\n.model JM JJ(RTYPE=0 IC=100u RN=10 CAP=0.1p)\n"
                "B2 IN RET JM\n.ends\n.tran 0.1p 1p\n.print P(N)\n.end\n")
        for line, message in (("B1 N 0 JM", "Missing model: JM of junction B1"),
                              ("B1 N 0 JX AREA=2", "Missing model: JX of junction B1"),
                              ("B1 N 0 AREA=2", "No junction model is specified for junction B1")):
            for mode in ("0", "1"):
                with self.subTest(line=line, mode=mode):
                    result, rows = self.run_deck(deck.format(line), extra=("-a", mode))
                    self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                    self.assertIn(message, result.stdout + result.stderr)
                    self.assertIsNone(rows)

    def test_transparent_junction_finite_temperature_limit(self):
        tc, ic = 9.1, 100e-6
        for transparency in (0, .5, .99, 1):
            for temperature in (.1, 4.2, 8.0):
                alpha = 1.76 * tc / (2 * temperature) * math.sqrt(math.cos(math.pi / 2 * (temperature / tc) ** 2))
                for phase in (.3, math.pi - 1e-4, math.pi, math.pi + 1e-4, 1.7 * math.pi):
                    q = math.sqrt(max(0, 1 - transparency * math.sin(phase / 2) ** 2))
                    ratio = alpha if q == 0 else math.tanh(alpha * q) / q
                    expected = ic * math.sin(phase) * ratio / math.tanh(alpha)
                    deck = (f"P1 N 0 DC {phase:.17g}\nB1 N 0 JM\n"
                            f".model JM JJ(RTYPE=0 IC=100u CAP=0.1p D={transparency} T={temperature} TC={tc})\n"
                            ".tran 0.1p 1p\n.print I(B1) V(N) P(B1)\n.end\n")
                    for mode in (0, 1):
                        with self.subTest(D=transparency, T=temperature, phase=phase, mode=mode):
                            result, rows = self.run_deck(deck, extra=("-a", str(mode)))
                            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                            for row in rows[1:]:
                                _, current, voltage, observed_phase = map(float, row)
                                self.assertTrue(all(math.isfinite(float(v)) for v in row))
                                self.assertAlmostEqual(current, expected, delta=3e-6 * abs(expected) + 1e-12)
                                self.assertLess(abs(voltage), 1e-12)
                                self.assertAlmostEqual(observed_phase, phase, delta=3e-6 * abs(phase))

    def test_invalid_runtime_cpr_domain_fails(self):
        deck = ("P1 N 0 DC 1.5707963267948966\nB1 N 0 JM\n"
                ".model JM JJ(RTYPE=0 D=1 CPR={2})\n.tran 0.1p 1p\n.print I(B1)\n.end\n")
        for mode in (0, 1):
            result, rows = self.run_deck(deck, extra=("-a", str(mode)))
            self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
            self.assertIn("CPR", result.stdout + result.stderr)
            self.assertIsNone(rows)

    def test_zero_temperature_limit_and_singular_cusp(self):
        for transparency in (0, .5, 1):
            for phase in (.3, 2.9, math.pi - 1e-8, math.pi + 1e-8, 3.4):
                # The fully transparent zero-T law has one-sided limits +/-2*Ic;
                # use the half-angle identity, avoiding subtractive cancellation.
                expected = (2 * 100e-6 * math.sin(phase / 2) * math.copysign(1, math.cos(phase / 2))
                            if transparency == 1 else
                            100e-6 * math.sin(phase) / math.sqrt(1 - transparency * math.sin(phase / 2) ** 2))
                deck = (f"P1 N 0 DC {phase}\nB1 N 0 JM\n"
                        f".model JM JJ(RTYPE=0 IC=100u CAP=0 D={transparency} T=0)\n"
                        ".tran 0.1p 1p\n.print I(B1)\n.end\n")
                for mode in (0, 1):
                    with self.subTest(D=transparency, phase=phase, mode=mode):
                        result, rows = self.run_deck(deck, extra=("-a", str(mode)))
                        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                        self.assertAlmostEqual(float(rows[-1][1]), expected, delta=3e-6 * abs(expected) + 1e-12)
        singular = ("P1 N 0 DC 3.141592653589793\nB1 N 0 JM\n"
                    ".model JM JJ(RTYPE=0 IC=100u D=1 T=0)\n.tran 0.1p 1p\n.print I(B1)\n.end\n")
        for mode in (0, 1):
            result, rows = self.run_deck(singular, extra=("-a", str(mode)))
            self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
            self.assertIn("zero-temperature CPR is singular", result.stdout + result.stderr)
            self.assertIsNone(rows)

    def test_zero_capacitance_and_signed_sinusoidal_critical_current(self):
        for critical in (0, -1e-6):
            deck = ("P1 N 0 DC 1.5707963267948966\nB1 N 0 JM\n"
                    f".model JM JJ(RTYPE=0 IC={critical} CAP=0)\n.tran 0.1p 1p\n.print I(B1)\n.end\n")
            for mode in (0, 1):
                result, rows = self.run_deck(deck, extra=("-a", str(mode)))
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertAlmostEqual(float(rows[-1][1]), critical, delta=3e-12)

    def test_issue_108_four_sine_cycles(self):
        deck = ("I1 0 N SINE(0 315u 4g 20p 0 0 4)\nR1 N 0 1\n"
                ".tran 5p 1100p 0 5p DST\n.print I(I1) I(R1) V(N)\n.end\n")
        for mode in (0, 1):
            result, rows = self.run_deck(deck, extra=("-a", str(mode)))
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            active = stopped = 0
            for row in rows[1:]:
                time = float(row[0])
                expected = (315e-6 * math.sin(2 * math.pi * 4e9 * (time - 20e-12))
                            if 20e-12 <= time < 1020e-12 else 0)
                for value in map(float, row[1:]):
                    self.assertAlmostEqual(value, expected, delta=1e-9)
                active += abs(expected) > 300e-6
                stopped += time > 1020e-12
            self.assertGreater(active, 10)
            self.assertGreater(stopped, 10)

    def test_invalid_finite_sine_is_independent_of_verbosity(self):
        for frequency in ("0", "-4g"):
            for verbose in (0, 1):
                with self.subTest(frequency=frequency, verbose=verbose):
                    deck = (f"I1 0 N SINE(0 315u {frequency} 20p 0 0 4)\nR1 N 0 1\n"
                            ".tran 1p 100p DST\n.print I(I1)\n.end\n")
                    result, rows = self.run_deck(deck, extra=("-V", str(verbose)))
                    self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                    self.assertIn("NCYCLES requires positive FREQ", result.stdout + result.stderr)
                    self.assertIsNone(rows)

    def test_invalid_thermal_controls_fail_cleanly(self):
        for controls, diagnostic in ((".temp 4.2\n.neb 0", "NEB"), (".neb 0", "NEB"),
                                     (".temp 4.2\n.neb -1g", "NEB"), (".temp -1\n.neb 1g", "TEMP")):
            with self.subTest(controls=controls):
                deck = (f"I1 0 N NOISE(1p)\nR1 N 0 10\n{controls}\n"
                        ".tran 0.1p 2p DST\n.print V(N)\n.end\n")
                result, rows = self.run_deck(deck)
                self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                self.assertIn(diagnostic, result.stdout + result.stderr)
                self.assertIsNone(rows)

    def test_kinds_of_noise(self):
        def run(option="", controls=".temp 4.2", parameters="", step="0.1p"):
            return self.run_deck(
                "I1 0 A PWL(0 0 5p 70u)\nB1 A 0 JM\nR1 A 0 5\n"
                f".model JM JJ(RTYPE=1, VG=2.8m, CAP=0.07p, R0=160, RN=16, ICRIT=0.1m{parameters})\n"
                f".tran {step} 20p\n.print V(A)\n.option seed=3{option}\n{controls}\n.end\n", extra=("-V", "1"))

        def output(option):
            result, rows = run(option)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertEqual(result.stderr, "", option)
            return rows

        thermal, quantum, shot, flicker, everything = (output(f" noise={kind}") for kind in ("thermal", "quantum", "shot", "flicker", "all"))
        self.assertEqual(output(""), thermal)
        for k, rows in enumerate((thermal, quantum, shot, flicker, everything)):
            for other in (thermal, quantum, shot, flicker, everything)[k + 1:]:
                self.assertNotEqual(rows, other)
        for spelling in (" noise=quantum,shot,flicker", " NOISE = Shot , 1/f, quantum", " noise=shot, 1/f\n.option noise=quantum", " noise=thermal,all"):
            self.assertEqual(output(spelling), everything, spelling)
        for option, parameters, diagnostic in ((" noise=pink", "", "unknown kind of noise PINK"), (" noise=", "", "needs a kind of noise"),
                                               (" noise", "", "needs a kind of noise"), (" noise=shot;quantum", "", "unknown kind of noise"),
                                               ("", ", KF=-1", "KF must be")):
            with self.subTest(option=option, parameters=parameters):
                result, rows = run(option, parameters=parameters)
                self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                self.assertIn(diagnostic, result.stdout + result.stderr)
                self.assertIsNone(rows)
        # Settings that nobody means are pointed out, but they are no errors.
        for option, controls, warning in (("", ".temp 4.2k", "4200 kelvin"), (" noise=quantum", "", "nothing in this netlist has a temperature"),
                                          ("", ".temp 4.2\n.neb 10g", "bandwidth of the noise is too small")):
            with self.subTest(controls=controls):
                result, rows = run(option, controls)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertEqual(result.stderr.count(warning), 1, result.stderr)
                self.assertGreater(len(rows), 100)
        # Also if the timestep turns out to be too long
        result, rows = run(controls=".temp 4.2k", step="4p")
        step = float(re.search(r"Effective timestep \(s\):\s*(\S+)", result.stdout).group(1))
        self.assertLess(step, 3e-12)
        self.assertEqual(result.stderr.count("4200 kelvin"), 1, result.stderr)

    def test_noise_excess_arguments_fail_cleanly(self):
        for source in ("NOISE(1p 0 1p 99)", "PNOISE(1p 1 0 1p 20p 16 99)",
                       "ICNOISE(1p 1 0 1p 20p 16 99)", "FNOISE(1p 1 0 0 1p 20p 16 99)"):
            with self.subTest(source=source):
                deck = f"I1 0 N {source}\nR1 N 0 10\n.tran .25p 20p DST\n.print V(N)\n.end\n"
                result, rows = self.run_deck(deck)
                self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                self.assertIn("at most", result.stdout + result.stderr)
                self.assertIsNone(rows)

    def test_effective_grid_reporting_after_retry(self):
        for mode in (0, 1):
            with self.subTest(mode=mode):
                deck = ("V1 N 0 DC 1m\nB1 N 0 JM\n.model JM JJ(RTYPE=0)\n"
                        ".tran 2p 128p DST\n.print V(N)\n.end\n")
                result, rows = self.run_deck(deck, extra=("-a", str(mode), "-V", "1"))
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                match = re.search(r"Effective timestep \(s\):\s*(\S+)", result.stdout)
                self.assertIsNotNone(match, result.stdout)
                self.assertAlmostEqual(float(match.group(1)), .25e-12, delta=1e-26)
                self.assertIn("Computed samples: 512", result.stdout)
                self.assertTrue(rows)
        result, _ = self.run_deck(self.SIMPLE + ".end\n", extra=("-V", "1"))
        self.assertIn("Effective timestep (s):", result.stdout)
        self.assertIn("Computed samples: 5", result.stdout)

    def test_decimated_output_grid_has_no_roundoff_jitter(self):
        for mode in (0, 1):
            for start in ("100p", "100.25p"):
                with self.subTest(mode=mode, start=start):
                    deck = ("V1 N 0 PWL(0 0 20n 1)\nR1 N 0 1k\n"
                            f".tran 1p 20n {start} 10p 0 DST\n.print V(N)\n.end\n")
                    result, rows = self.run_deck(deck, extra=("-a", str(mode)))
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    self.assertEqual(len(rows) - 1, 1990)
                    # Exact integer ratios select a uniform grid; a fractional
                    # start rounds each requested point up to the next sample.
                    first_ps = 100 if start == "100p" else 101
                    for i, row in enumerate(rows[1:]):
                        expected_time = (first_ps + 10 * i) * 1e-12
                        self.assertAlmostEqual(float(row[0]), expected_time, delta=1e-20)
                        self.assertAlmostEqual(float(row[1]), expected_time / 20e-9, delta=1e-6)

    def test_nonfinite_solution_fails_before_output(self):
        for mode in (0, 1):
            for startup in ("", " DST"):
                with self.subTest(mode=mode, startup=startup):
                    deck = ("V1 N 0 DC 1e308\nR1 N 0 1e-300\n"
                            f".tran 1p 2p{startup}\n.print V(N) I(R1)\n.end\n")
                    result, rows = self.run_deck(deck, extra=("-a", str(mode)))
                    self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                    self.assertIn("Non-finite solution", result.stdout + result.stderr)
                    self.assertIsNone(rows)

    def test_phase_step_flux_quantum_area(self):
        # Phi0=h/(2e), exact SI definitions; NIST physics.nist.gov/cuu/Constants/
        flux_quantum = 6.62607015e-34 / (2 * 1.602176634e-19)
        for mode in (0, 1):
            for cycles, phase in ((1, "6.283185307179586"), (3, "18.84955592153876")):
                with self.subTest(mode=mode, cycles=cycles):
                    deck = (f"P1 N 0 DC {phase}\nR1 N 0 10\n.tran 1p 5p DST\n"
                            ".print V(N) V(P1)\n.end\n")
                    result, rows = self.run_deck(deck, extra=("-a", str(mode)))
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    for column in (1, 2):
                        area = sum(float(row[column]) * 1e-12 for row in rows[1:])
                        self.assertAlmostEqual(area / flux_quantum, cycles, delta=2e-6 * cycles)


    def test_nonminimal_run_reports_progress_and_writes_output(self):
        result, rows = self.run_deck(self.SIMPLE + ".end\n", minimal=False)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertGreater(len(rows), 1)

    def test_fractional_delay_reference_mode_phase_and_voltage(self):
        deck = ("V1 IN 0 PULSE(0 1 0 0.1p 0.1p 1p 3p)\n"
                "T1 IN 0 OUT1 0 Z0=50 TD=.35p\n"
                "R1 OUT1 0 50\n"
                "T2 IN 0 0 OUT2 Z0=50 TD=.35p\n"
                "R2 OUT2 0 50\n"
                "T3 IN 0 OUT3 REF Z0=50 TD=1p\n"
                "R3 OUT3 REF 50\n"
                "R4 REF 0 1\n"
                "T4 OUT4 REF IN 0 Z0=50 TD=.35p\n"
                "R5 OUT4 REF 50\n"
                "R6 REF 0 1\n"
                ".tran .1p 5p DST\n.print V(OUT1) V(OUT2) V(OUT3) V(OUT4)\n.end\n")
        for analysis in ("0", "1"):
            with self.subTest(analysis=analysis):
                result, rows = self.run_deck(deck, extra=("-A", "-r", "-a", analysis))
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertGreater(len(rows), 1)

    def test_exact_delay_far_longer_than_the_run(self):
        deck = ("V1 1 0 PULSE(0 1m 1p 1p 1p 2p 100p)\nR1 1 2 50\nT1 2 0 3 0 TD=0.1234567891234567 Z0=50\nR2 3 0 50\n"
                ".tran .1p 10p 0 .1p\n.print V(1) V(2) V(3)\n.end\n")
        for extra in ((), ("--blocks",), ("-A",), ("-A", "-r")):
            with self.subTest(extra=extra):
                result, rows = self.run_deck(deck, extra=extra)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                for row in rows[1:]:
                    self.assertAlmostEqual(float(row[2]), float(row[1]) / 2, delta=1e-9)
                    self.assertEqual(float(row[3]), 0)

    def test_rounded_line_delays_are_reported(self):
        def chain(count, delay, step):
            lines = "".join(f"T{k} N{k} 0 N{k + 1} 0 TD={delay}p Z0=50\n" for k in range(count))
            return (f"V1 IN 0 PULSE(0 1m 1p 1p 1p 2p 100p)\nR1 IN N0 50\n{lines}R2 N{count} 0 50\n"
                    f".tran {step}p 5p 0 1p\n.print V(N{count})\n.end\n")
        for extra in ((), ("--blocks",), ("-r",)):
            with self.subTest(extra=extra):
                result, _ = self.run_deck(chain(12, .02, .03125), extra=extra, minimal=False)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                output = " ".join((result.stdout + result.stderr).split())
                self.assertEqual(output.count("rounded to whole timesteps of 0.03125 ps"), 1)
                self.assertIn("12 of 12 transmission lines more than 10% too long or too short, by 0.135 ps in total", output)
                self.assertRegex(output, r"T\d+ takes 0.03125 ps instead of 0.02 ps")
                self.assertIn("A timestep of 0.02 ps", output)
        silent = {"exact": (chain(12, .02, .03125), ("-A",)), "fits": (chain(12, .02, .02), ()),
                  "small total": (chain(3, .02, .03125), ()), "long lines": (chain(12, 1.01, .03125), ())}
        for name, (deck, extra) in silent.items():
            with self.subTest(name=name):
                result, _ = self.run_deck(deck, extra=extra, minimal=False)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertNotIn("rounded to whole", result.stdout + result.stderr)

    def message(self, result):
        return " ".join((result.stdout + result.stderr).split())

    def assert_error(self, deck, *texts, extra=()):
        # A crash has another exit code.
        result, rows = self.run_deck(deck, extra=extra)
        self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
        self.assertIsNone(rows)
        for text in texts:
            self.assertIn(text, self.message(result))

    def test_sources_that_cannot_be_read_are_errors(self):
        cases = {"PULS(0 1m 1p 1p 1p 2p 10p)": "There is no waveform called PULS. Line: I1 0 N PULS(0 1M 1P 1P 1P 2P 10P)",
                 "SQRT(4)*1u": "There is no waveform called SQRT.", "PWL 0 0 1p 1m": "The values of PWL have to be in parentheses.",
                 "PULSE(0 1m 1p": "The parentheses of PULSE are not closed.", "SIN()": "The parentheses of SIN are empty.",
                 "PWL(0 0 1p (1m)": "The parentheses of PWL are not closed.", "DC": "The source has no value. Line: I1 0 N DC",
                 "DC ABC": "ABC", "AC 1": "AC", "DC - 1u": "expression", "2*(1u + 1u)": "parenthesis",
                 "PWL(0 0 1p)": "3 numbers specified. Please refer to the PWL definition: PWL(0 V0 T1 V1",
                 "PULSE(1m)": "PULSE(V1 V2 [TD [TR [TF [PW [PER]]]]])", "EXP(1m)": "required for EXP. 1 specified. Please refer to the EXP definition: EXP(V1 V2 [TD1"}
        for definition, text in cases.items():
            for source in ("I1 0 N ", "V1 N 0 ", "P1 N 0 "):
                with self.subTest(source=source + definition):
                    self.assert_error(f"{source}{definition}\nR1 N 0 10\n.tran .1p 2p DST\n.print V(N)\n.end\n", text.replace("I1 0 N ", source))
        for noise in ("NOYSE(1 1)", "PNOISE(1 1"):
            with self.subTest(noise=noise):
                self.assert_error("I1 0 N DC 1u\nB1 N 0 JJ1 ICNOISE=" + noise + "\n.model JJ1 JJ()\n.tran .1p 2p DST\n.print P(B1)\n.end\n")

    def test_constant_sources_and_words_after_them(self):
        silent = {"DC 2u": 2, "2u": 2, "DC=2u": 2, "DC = 2u": 2, "DC(2u)": 2, "(2u)": 2, "DC -2u": -2, "-2u": -2, "2*(IB+1u)": 4, "DC 2*(IB+1u)": 4,
                  "{2 * (IB + 1u)}": 4, "DC {IB}": 1, "IB": 1, "DC SQRT(4)*1u": 2, "DC 5u PWL(0 2u 1p 2u)": 2, "DC 2u ; about 70": 2, "2u ; bias (top)": 2, "5u pwl (0 2u 1p 2*(IB))": 2}
        warned = {"DC 2u * about 70": (2, "* ABOUT 70", "2U"), "2u (bias)": (2, "(BIAS)", "2U"), "2u AC 1": (2, "AC 1", "2U"), "DC 2u, 7u": (2, "7U", "2U"),
                  "PWL(0 2u 1p 2u) * 3": (2, "* 3", "PWL(...)"), "3 * PWL(0 2u 1p 2u)": (2, "3 *", "PWL(...)"), "DC 0 SIN(2u 0 1g) AC 1": (2, "AC 1", "SIN(...)")}
        for definition, expected in {**silent, **warned}.items():
            with self.subTest(definition=definition):
                value, unused, used = expected if definition in warned else (expected, None, None)
                result, rows = self.run_deck(f".param IB=1u\nI1 0 N {definition}\nR1 N 0 10\n.tran .1p 2p DST\n.print V(N)\n.end\n")
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertAlmostEqual(float(rows[-1][1]), value * 1e-5, delta=1e-11)
                if unused:
                    self.assertIn(f'have no effect: I1: "{unused}" (used: {used}) Expressions', self.message(result))
                else:
                    self.assertNotIn("have no effect", self.message(result))

    def test_words_without_effect_are_named_once(self):
        deck = (".param RX=3\n.subckt CELL A\nR1 A 0 2 * RX\nR2 A 0 5 TEMP = 4.2\nR3 A 0 {2 * RX} TEMP=0 NEB=1T SPREAD=0 nfree ; bias * 2\nC1 A 0 1p M=2\n.ends\n"
                + "".join(f"X{k} CELL N\n" for k in range(9)) + "I1 0 N DC 1u\n{more}.tran .1p 2p DST\n.print V(N)\n.end\n")
        result, _ = self.run_deck(deck.replace("{more}", "L1 N 0 1p\nL2 N 0 1p\nL3 N 0 1p\nK1 L1 L2 {0.2 * 2}\nK2 L1 L3 0.1 * 2\nE1 P 0 N 0 2 * RX\nR9 P 0 1\n"))
        output = self.message(result)
        self.assertEqual(result.returncode, 0, output)
        self.assertEqual(output.count("have no effect"), 1)
        self.assertRegex(output, r'have no effect: R1\|X\d: "\* RX" \(used: 2\) R2\|X\d: "TEMP = 4.2" \(used: 5\) C1\|X\d: "M=2" \(used: 1P\) '
                                 r'K2: "\* 2" \(used: 0.1\) E1: "\* RX" \(used: 2\) Expressions with spaces need braces')
        result, _ = self.run_deck(deck.replace("{more}", "C2 N 0 1p IC = 0\n" + "".join(f"R{k} N 0 1 M={k}\n" for k in range(10, 20))))
        self.assertIn("and 8 more lines like these", self.message(result))

    def test_coupling_factors(self):
        deck = "I1 0 A PWL(0 0 1p 100u)\nL1 A 0 2p\nL2 B 0 {}\nR1 A 0 1\nR2 B 0 1\nK1 L1 L2 {}\n.tran .1p 5p DST\n.print V(A) V(B)\n.end\n"
        for factor, shown in (("1.7", "1.7"), ("-1.001", "-1.001"), ("{2 * 0.6}", "1.2"), ("1e9", "1e+09")):
            with self.subTest(factor=factor):
                self.assert_error(deck.format("2p", factor), "Infringing line: K1 L1 L2", f"must lie between -1 and 1. Here it is {shown}.")
        # Perfectly coupled inductors have no inverse inductance. Without leakage the exact solution is that of one inductor.
        for second in ("2p", "8p", "7p"):
            for factor in ("1", "-1", "0.9999999999999999", "{1 / 3 * 3}"):
                for extra in ((), ("--blocks",), ("-a", "0")):
                    with self.subTest(second=second, factor=factor, extra=extra):
                        result, rows = self.run_deck(deck.format(second, factor), extra=extra)
                        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                        ratio = math.sqrt(float(second[:-1]) / 2) * (-1 if factor == "-1" else 1)
                        tau = 2e-12 * (1 + ratio * ratio)
                        t, v, w = map(float, rows[-1])
                        exact = 100e-6 / (1 + ratio * ratio) * tau / 1e-12 * (math.exp(1e-12 / tau) - 1) * math.exp(-t / tau)
                        self.assertAlmostEqual(v, exact, delta=.003 * exact)
                        self.assertAlmostEqual(w, ratio * v, delta=1e-5 * abs(ratio) * v)

    def test_transmission_lines_need_delay_and_impedance(self):
        deck = "V1 A 0 PWL(0 0 1p 1m)\nT1 A 0 B 0 {}\nR1 B 0 5\n.tran .1p 5p DST\n.print V(B)\n.end\n"
        for values in ("Z0=5", "TD=1p", "Z0=5 TD=0", "Z0=5 TD=-1p", "Z0=0 TD=1p", "Z0=-5 TD=1p", "Z0=5 TD = 1p", "Z0=5 DELAY=1p"):
            for extra in ((), ("--blocks",)):
                with self.subTest(values=values, extra=extra):
                    self.assert_error(deck.format(values), "Infringing line: T1 A 0 B 0", "needs a delay and an impedance", extra=extra)
        result, rows = self.run_deck(deck.format("LOSSLESS TD=1p Z0=5"))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertAlmostEqual(float(rows[-1][1]), 1e-3, delta=1e-8)

    def test_spread_of_junctions_in_every_notation(self):
        def phase(attributes, control="", seed=7):
            result, rows = self.run_deck(f".option seed={seed}\n.param LOCAL=0.3 BIG=0.3\n{control}\n.model JJ1 JJ(ICRIT=100u)\nB1 N 0 JJ1 {attributes}\n"
                                         "I1 0 N PWL(0 0 5p 50u)\n.tran .1p 60p DST\n.print P(B1)\n.end\n")
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            return rows[-1][1]
        nominal, spread = phase(""), phase("AREA=1 SPREAD=0.3")
        self.assertNotEqual(nominal, spread)
        self.assertNotEqual(spread, phase("AREA=1 SPREAD=0.3", seed=8))
        for case in (("SPREAD=0.3 AREA=1",), ("SPREAD=0.3",), ("SPREAD=0.3 IC=100u",), ("IC=100u SPREAD=0.3",), ("", ".spread 0.3"), ("", ".spread B=0.3"), ("AREA=1", ".spread B=0.3"),
                     ("", ".spread R=0.1 B={LOCAL}"), ("", ".spread LOCAL"), ("", ".spread BIG"), ("SPREAD=0.3", ".spread B=0.1")):
            with self.subTest(case=case):
                self.assertEqual(phase(*case), spread)
        self.assertEqual(phase("", ".spread R=0.3 L=0.3 C=0.3"), nominal)
        for control in ("J=0.3", "0.1 AREA=0.3", "B="):
            with self.subTest(control=control):
                self.assert_error(self.SIMPLE + f".spread {control}\n.end\n", f"Invalid spread: SPREAD {control}", "R=, L=, C= and B=")

    def test_layout_mark_after_an_inductance(self):
        deck = "I1 0 A DC 1u\nL1 A B 2P{}\nR1 B 0 10\n.tran .1p 2p DST\n.print V(A) V(B) I(L1)\n.end\n"
        _, expected = self.run_deck(deck.format(""))
        for marks in (" FCHECK", " fcheck", " SPREAD=1 FCHECK", " FCHECK SPREAD=1"):
            with self.subTest(marks=marks):
                result, rows = self.run_deck(deck.format(marks))
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertEqual(rows, expected)
        for marks in (" FCHECKS", " FCHECK=1", " FCHECK UNKNOWN=1"):
            with self.subTest(marks=marks):
                result, rows = self.run_deck(deck.format(marks))
                self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                self.assertIsNone(rows)

    def test_reference_mode_reverse_component_orientations(self):
        model = ".model JM JJ(RTYPE=1 VG=2.8m DELV=.1m CAP=.07p R0=160 RN=16 ICRIT=.1m)\n"
        cases = {
            "noisy-resistors-and-junctions":
                model + "I1 0 A DC 100u\n"
                "B1 0 A JM TEMP=4.2\n"
                "R1 A 0 10 TEMP=4.2\n"
                "B2 A B JM TEMP=4.2\n"
                "R2 B 0 10\n"
                "R3 0 B 20 TEMP=4.2\n"
                "R4 A B 30 TEMP=4.2\n"
                ".tran .1p 2p DST\n.print V(A) V(B)\n.end\n",
            "capacitors":
                "V1 A 0 DC 1\nR1 A 0 10\nC1 0 A 1p\nC2 A B 1p\nR2 B 0 10\n"
                ".tran .1p 2p DST\n.print V(A) V(B)\n.end\n",
            "voltage-sources":
                "V1 0 A DC 1\nR1 A 0 10\nV2 A B DC .5\nR2 B 0 10\n"
                ".tran .1p 2p DST\n.print V(A) V(B)\n.end\n",
        }
        for name, deck in cases.items():
            with self.subTest(name=name):
                result, rows = self.run_deck(deck, extra=("-r",))
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertGreater(len(rows), 1)

    def test_undotted_file_iv_and_malformed_cus_are_rejected(self):
        cases = ("FILE out.csv",
                 "IV M 1u input.csv STEP=1u",
                 "V2 N 0 XCUS(wave.dat 1p)",
                 "V2 N 0 _CUS(wave.dat 1p)",
                 "V2 N 0 CUS",
                 "V2 N 0 CUS()",
                 "V2 N 0 CUS(, 1p)")
        for line in cases:
            with self.subTest(line=line):
                result, rows = self.run_deck(self.SIMPLE + line + "\n.end\n")
                self.assertIn(result.returncode, (1, 255, 4294967295), result.stdout + result.stderr)
                self.assertIsNone(rows)

    def test_names_outside_the_code_page(self):
        # An English Windows has no Chinese letters in its code page.
        with tempfile.TemporaryDirectory(prefix="cli-", dir=pathlib.Path.cwd()) as tmp:
            root = pathlib.Path(tmp) / "\u8d85\u5bfc \u7535\u8def"
            root.mkdir()
            files = {"\u7535\u8def.cir": ".model jj jj(rtype=0, icrit=0.1m, cap=0.03p, rn=10)\n"
                                         "V1 n 0 CUS(\u6ce2\u5f62.dat 1p)\n.include \u90e8\u5206.inc\n.tran 1p 5p DST\n"
                                         ".file \u7ed3\u679c.dat\n.print V(n)\n.iv jj 0.2m \u66f2\u7ebf.csv\n.end\n",
                     "\u90e8\u5206.inc": "R1 n 0 1k\n", "\u6ce2\u5f62.dat": "1 2 3 4 5\n"}
            for name, contents in files.items():
                (root / name).write_text(contents, encoding="utf-8")
            deck, wanted = root / "\u7535\u8def.cir", ["\u7ed3\u679c.dat", "\u66f2\u7ebf.csv"]
            for folder, argument in ((root, deck.name), (root, str(deck)), (root.parent, str(deck))):
                for output in ("\u8f93\u51fa.csv", "\u8f93\u51fa.raw"):
                    with self.subTest(folder=folder, argument=argument, output=output):
                        result = subprocess.run([str(BINARY), "-m", "-o", output, argument], cwd=folder, capture_output=True, timeout=30)
                        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                        for path in [folder / output, *(root / name for name in wanted)]:
                            self.assertGreater(path.stat().st_size, 0, path)
                            path.unlink()
            result = subprocess.run([str(BINARY), "-m", "-o", deck.name, deck.name], cwd=root, capture_output=True, timeout=30)
            self.assertNotEqual(result.returncode, 0, "the netlist would be overwritten")
            missing = subprocess.run([str(BINARY), "-m", "\u6ca1\u6709.cir"], cwd=root, capture_output=True, timeout=30)
            self.assertNotEqual(missing.returncode, 0)
            self.assertIn("\u6ca1\u6709.cir", missing.stderr.decode("utf-8"))

    def test_pwl_jump(self):
        for mode in ("0", "1"):
            for solver in ((), ("-b",), ("-r",)):
                with self.subTest(mode=mode, solver=solver):
                    deck = "V1 N 0 PWL(0 0 3p 0 3p 1m 6p 1m 6p 0)\nR1 N 0 1k\n.tran 1p 9p DST\n.print V(N)\n"
                    result, rows = self.run_deck(deck, extra=("-a", mode, *solver))
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    for time, value in rows[1:]:
                        inside = 2.9e-12 < float(time) < 5.9e-12
                        self.assertAlmostEqual(float(value), 1e-3 if inside else 0, delta=1e-9, msg=time)
        result, rows = self.run_deck("V1 N 0 PWL(0 0 5p 1m 3p 0)\nR1 N 0 1k\n.tran 1p 9p DST\n.print V(N)\n")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("3P comes after 5P", result.stdout + result.stderr)

    def test_pi_junction_falls(self):
        # In a loop with more than 3.29 pH (Phi0 / 2 pi Ic) the phase of a pi junction with 0.1 mA leaves zero by itself, along
        # the same way in every solver. Just above that it falls very slowly, and must not be taken for being at rest.
        beta = 0.1e-3 / 3.291059757e-16
        for inductance, resistance, stop in ((10, 16, "400p"), (4, 16, "400p"), (3.6, 2, "1200p"), (100, 16, "400p"), (3, 16, "400p")):
            if inductance > 3.29:
                low, high = 1e-3, math.pi
                for _ in range(60):
                    middle = (low + high) / 2
                    if math.sin(middle) * beta * inductance * 1e-12 > middle: low = middle
                    else: high = middle
            else: low = 0
            for sign in ("", "-"):
                for solver in ((), ("-b",), ("-r",), ("-a", "0")):
                    with self.subTest(inductance=inductance, sign=sign, solver=solver):
                        deck = (f".model pj jj(rtype=1, vg=2.8m, cap=0.07p, r0={resistance}, rn={resistance}, icrit=0.1m, phi={sign}PI)\n"
                                f"B1 1 0 pj\nL1 1 0 {inductance}p\n.tran 0.05p {stop} 0 1p\n.print phase B1\n")
                        result, rows = self.run_deck(deck, extra=solver)
                        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                        self.assertAlmostEqual(float(rows[-1][1]), -low if sign else low, delta=1e-5)


if __name__ == "__main__":
    unittest.main()
