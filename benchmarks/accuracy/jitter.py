#!/usr/bin/env python3
"""Compare the timing jitter of SFQ pulses with a separate, short Python solver.

Pulses run through two lines of junctions with noise. Each line goes to Josaic as a netlist and to the short solver in
this file, which has another integration method and other random numbers. Needs NumPy and takes about a minute.
"""

import argparse
import math
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

K, H, E = 1.380649e-23, 6.62607015e-34, 1.602176634e-19  # Boltzmann, Planck, elementary charge
SIGMA = H / (4 * math.pi * E)  # flux quantum / 2 pi
TEMPERATURE = 4.2
CRITICAL, CAPACITANCE = 100e-6, 70e-15  # of every junction
SHUNTED, BARE = 6.86, 160.0  # resistance in ohm across a junction with and without a shunt
START, STOP = 70e-12, 110e-12  # when the pulse comes, long after the bias currents have settled, and the end of a run

# Every junction goes to ground, has a bias current and is connected to the next one by an inductor.
LINES = {
    "JTL": dict(resistance=[SHUNTED] * 24, inductance=5e-12, bias=[70e-6] * 24, show=(1, 6, 11, 21)),
    "unshunted": dict(resistance=[SHUNTED] * 4 + [BARE] * 24 + [SHUNTED] * 4, inductance=4e-12,
                      bias=[70e-6] * 4 + [15e-6] * 24 + [70e-6] * 4, show=(5, 10, 15, 25)),
}


def program(text):
    found = shutil.which(text)
    if not found:
        raise argparse.ArgumentTypeError(f"cannot run '{text}': no such program")
    return Path(found).resolve()


def drive(t):
    """The current that starts a pulse: 130 uA for 2 ps, with edges of 2 ps."""
    return 130e-6 * np.interp(t - START, [0, 2e-12, 4e-12, 6e-12], [0, 1, 1, 0])


def independent(line, kinds, copies, seed, step=0.04e-12):
    """Times at which the phase of the junctions to show passes pi, for many copies of a line at once.

    C dv/dt = bias - Ic sin(phase) - v/R - noise - currents into the inductors and dphase/dt = v/sigma, with the
    leapfrog method. The noise is constant during each step."""
    resistance, bias = np.array(line["resistance"])[:, None], np.array(line["bias"])[:, None]
    steps, junctions, random = round(STOP / step), len(resistance), np.random.default_rng(seed)

    def noise():
        white = random.standard_normal((steps, junctions, copies), dtype=np.float32)
        if "quantum" in kinds:  # from 4kT/R to (2hf/R)*coth(hf/2kT)
            x = np.maximum(H * np.fft.rfftfreq(steps, step) / (2 * K * TEMPERATURE), 1e-9)
            white = np.fft.irfft(np.fft.rfft(white, axis=0) * np.sqrt(x / np.tanh(x))[:, None, None], steps, axis=0)
        return white * np.sqrt(2 * K * TEMPERATURE / (resistance * step))

    first = noise()
    second = noise() if "shot" in kinds else None  # see "Shot noise" in docs/noise_sources.md
    tunnel = resistance == BARE
    phase, voltage = np.zeros((junctions, copies)), np.zeros((junctions, copies))
    times = np.full((len(line["show"]), copies), np.nan)
    show = np.array(line["show"]) - 1
    loss = step / (2 * resistance * CAPACITANCE)
    for n in range(steps):
        current = bias * min(1, n * step / 10e-12) - CRITICAL * np.sin(phase)
        if second is None:
            current -= first[n]
        else:
            current -= np.where(tunnel, first[n] * np.cos(phase / 2) + second[n] * np.sin(phase / 2), first[n])
        current[0] += drive(n * step)
        between = SIGMA / line["inductance"] * np.diff(phase, axis=0)
        current[:-1] += between
        current[1:] -= between
        voltage = ((1 - loss) * voltage + step / CAPACITANCE * current) / (1 + loss)
        before = phase[show]
        phase += step / SIGMA * voltage
        now = phase[show]
        passed = (before < math.pi) & (now >= math.pi) & np.isnan(times)
        times[passed] = step * (n + (math.pi - before[passed]) / (now[passed] - before[passed]))
    return times


def josaic(binary, line, kinds, copies, seed, step, neb):
    """The same with Josaic. Also returns the timestep it used, because it halves the timestep and starts again when a
    junction moves too far in one step."""
    count = len(line["resistance"])
    text = ["* lines of junctions", f".tran {step:.6g} {STOP:.6g} {START:.6g} {max(step, 0.1e-12):.6g}",
            f".temp {TEMPERATURE}", f".neb {neb}", f".option seed={seed} noise={kinds}",
            f".model shunted jj(rtype=0, icrit={CRITICAL}, cap={CAPACITANCE}, rn={SHUNTED})",
            f".model bare jj(rtype=1, icrit={CRITICAL}, cap={CAPACITANCE}, vg=2.8m, delv=0.1m, r0={BARE}, rn=16)"]
    for c in range(copies):
        for j, (resistance, bias) in enumerate(zip(line["resistance"], line["bias"]), 1):
            text += [f"B{c}_{j} {c}_{j} 0 {'bare' if resistance == BARE else 'shunted'}",
                     f"I{c}_{j} 0 {c}_{j} pwl(0 0 10p {bias})"]
            if j < count:
                text.append(f"L{c}_{j} {c}_{j} {c}_{j + 1} {line['inductance']}")
        text.append(f"Iin{c} 0 {c}_1 pwl(0 0 {START} 0 {START + 2e-12} 130u {START + 4e-12} 130u {START + 6e-12} 0)")
        text += [f".print phase B{c}_{j}" for j in line["show"]]
    with tempfile.TemporaryDirectory(prefix="josaic-jitter-") as folder:
        output = Path(folder) / "output.csv"
        result = subprocess.run([str(binary), "-m", "-V", "1", "-o", str(output), "-i"], cwd=folder, text=True, errors="replace",
                                input="\n".join([*text, ".end", ""]), stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if result.returncode or not output.is_file():
            raise SystemExit(f"{binary} failed:\n{result.stdout[-3000:]}")
        data = np.loadtxt(output, delimiter=",", skiprows=1)
    used = re.search(r"Effective timestep \(s\): (\S+)", result.stdout)
    clock, phase = data[:, 0], data[:, 1:]
    after = np.argmax(phase >= math.pi, axis=0)
    columns = np.arange(phase.shape[1])
    low, high = phase[after - 1, columns], phase[after, columns]
    times = np.where(after > 0, clock[after - 1] + (math.pi - low) / (high - low) * (clock[after] - clock[after - 1]), np.nan)
    return times.reshape(copies, -1).T, float(used[1]) if used else step


def run(job):
    which, binary, name, kinds, copies, seed, step, neb = job
    line = LINES[name]
    if which == "solver":  # has a timestep of its own
        return independent(line, kinds, copies, seed), step
    return josaic(binary, line, kinds, copies, seed, step, neb)


def spread(runs):
    """The jitter: standard deviation of the time from the first junction shown to each of the others.

    Taken within every run and then averaged, since pulses in runs with a halved timestep travel at a slightly different speed."""
    return np.sqrt(np.mean([(times[1:] - times[0]).var(axis=1, ddof=1) for times in runs], axis=0))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("binary", type=program, help="josaic, or the path to it")
    parser.add_argument("--step", type=float, help="timestep of Josaic in ps (default: 0.05 for the JTL, 0.025 for the "
                                                   "unshunted line)")
    parser.add_argument("--neb", default="5T", help="bandwidth of the noise, as after .neb (default: 5T)")
    parser.add_argument("--pulses", type=int, default=4000, help="pulses per line and kind of noise (default: 4000)")
    parser.add_argument("--jobs", type=int, default=4, help="processes at a time (default: 4)")
    args = parser.parse_args()
    copies = 100
    batches = max(1, round(args.pulses / copies))
    cases = [("JTL", "thermal"), ("JTL", "quantum"), ("unshunted", "thermal"), ("unshunted", "quantum"),
             ("unshunted", "quantum,shot")]
    print("| Line | Noise | Junctions passed | Python solver | Josaic | Difference | Statistical error |")
    print("|---|---|---:|---:|---:|---:|---:|")
    with ProcessPoolExecutor(args.jobs) as pool:
        waiting, notes = [], []
        asked = {name: (args.step or default) * 1e-12 for name, default in (("JTL", 0.05), ("unshunted", 0.025))}
        for name, kinds in cases:
            waiting.append([[pool.submit(run, (which, args.binary, name, kinds, copies, seed, asked[name], args.neb))
                             for seed in range(1, batches + 1)] for which in ("solver", "josaic")])
        for (name, kinds), both in zip(cases, waiting):
            results = []
            for part in both:
                runs, steps = zip(*(job.result() for job in part))
                lost = sum(np.isnan(times).any(axis=0).sum() for times in runs)
                if lost:
                    raise SystemExit(f"{lost} pulses got lost in the {name} line")
                results.append(spread(runs) * 1e15)
                shorter = sum(step < 0.99 * asked[name] for step in steps)
                if shorter:
                    notes.append(f"Josaic shortened the timestep in {shorter} of {batches} runs: {name}, {kinds}")
            first = LINES[name]["show"][0]
            for junction, theirs, ours in zip(LINES[name]["show"][1:], *results):
                error = 1 / math.sqrt(copies * batches)
                print(f"| {name} | {kinds} | {junction - first} | {theirs:.1f} fs | {ours:.1f} fs | "
                      f"{100 * (ours / theirs - 1):+.1f} % | {100 * error:.1f} % |", flush=True)
    if notes:
        print("", *notes, sep="\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
