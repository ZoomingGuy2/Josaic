#!/usr/bin/env python3
"""Check the C++ sources against the rules in .clang-tidy. Needs clang and clang-tidy 18 or later."""

import argparse
import concurrent.futures
import os
import pathlib
import re
import shutil
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
EXCEPTION = re.compile(r"NOLINT\w*(?!\w)(?!\([\w.,-]+\): \S)")


def unexplained():
    """Exceptions that don't name their rule and a reason."""
    for path in sorted([*ROOT.glob("src/*.[ch]pp"), *ROOT.glob("include/**/*.hpp")]):
        for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            if EXCEPTION.search(line):
                yield f"{path.relative_to(ROOT)}:{number}: write NOLINT(rule): reason"


def configure(build):
    command = ["cmake", "-S", ROOT, "-B", build, "-DCMAKE_BUILD_TYPE=Release", "-DCMAKE_EXPORT_COMPILE_COMMANDS=ON",
               "-DCMAKE_C_COMPILER=clang", "-DCMAKE_CXX_COMPILER=clang++"]
    subprocess.run(command, check=True, stdout=subprocess.DEVNULL)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-dir", type=pathlib.Path, default=ROOT / "build/lint")
    parser.add_argument("files", nargs="*", help="only these sources")
    arguments = parser.parse_args()
    for tool in ("cmake", "clang++", "clang-tidy"):
        if not shutil.which(tool):
            sys.exit(f"{tool} is not installed")
    configure(arguments.build_dir)

    def check(path):
        return subprocess.run(["clang-tidy", "--quiet", "-p", arguments.build_dir, path], capture_output=True, text=True)

    findings = list(unexplained())
    files = arguments.files or sorted(ROOT.glob("src/*.cpp"))
    with concurrent.futures.ThreadPoolExecutor(os.cpu_count()) as pool:
        for result in pool.map(check, files):
            if result.returncode:
                findings.append(result.stdout or result.stderr)
    print("\n".join(findings) or f"{len(files)} files follow the rules.")
    return bool(findings)


if __name__ == "__main__":
    sys.exit(main())
