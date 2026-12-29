"""The library and the program give the same output files, byte by byte."""

import pathlib
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

ROOT = pathlib.Path(__file__).resolve().parent
# Netlist, and options of both. Those with noise have a seed.
RUNS = [
    ("ex_jtl_basic.cir", []), ("ex_jtl_basic.cir", ["-b"]), ("ex_jtl_basic.cir", ["-r"]), ("ex_jtl_basic.cir", ["-a", "0"]),
    ("ex_jtl_string.cir", []), ("ex_dcsfq_jtl_sink.cir", []), ("ex_mitll_dff_wr.cir", []), ("ex_mitll_xor_wr.cir", ["-A"]),
    ("ex_ksa4bit.cir", []), ("ex_ksa4bit.cir", ["-A", "-j", "2"]), ("ex_pi_DQFP_buffer_chan.cir", []),
    ("comp/tx.cir", ["-A"]), ("comp/ccvs.cir", []), ("comp/nonlinear_inductor.cir", []), ("param/test_param_nest.cir", []),
]


def output(command, file):
    result = subprocess.run([str(part) for part in command], capture_output=True, text=True, timeout=80)
    if result.returncode:
        raise RuntimeError("{} failed:\n{}{}".format(command, result.stdout, result.stderr))
    return file.read_bytes()


def main():
    program, library = map(pathlib.Path, sys.argv[1:3])
    with tempfile.TemporaryDirectory(prefix="josaic-interface-") as directory:
        def compare(job):
            number, (netlist, options) = job
            ours, theirs = (pathlib.Path(directory) / "{}-{}.csv".format(name, number) for name in ("library", "program"))
            expected = output([program, "-m", "1", "-o", theirs, *options, ROOT / netlist], theirs)
            if output([library, ROOT / netlist, ours, *options], ours) != expected:
                return "{} {}: the library and the program differ".format(netlist, " ".join(options))
            return None
        with ThreadPoolExecutor(2) as pool:
            problems = [problem for problem in pool.map(compare, enumerate(RUNS)) if problem]
    if problems:
        sys.exit("\n".join(problems))
    print("{} runs of the library and the program agree.".format(len(RUNS)))


if __name__ == "__main__":
    main()
