#!/usr/bin/env python3
"""Compare the noise of Josaic with formulas.

Simulates resistors, tunnel junctions, an RC circuit and shunted junctions, whose noise is known exactly, and prints
what the formulas say and what came out. Takes about a minute and needs nothing but Python.
"""

import argparse
import math
import shutil
import subprocess
import sys
import tempfile
from array import array
from operator import mul
from pathlib import Path

K, H, E = 1.380649e-23, 6.62607015e-34, 1.602176634e-19  # Boltzmann, Planck, elementary charge
FLUX = H / (2 * E)  # flux quantum


def program(text):
    """A program given by its path or, like josaic, by a name that the shell would find."""
    found = shutil.which(text)
    if not found:
        raise argparse.ArgumentTypeError(f"cannot run '{text}': no such program")
    return Path(found).resolve()


def dot(a, b):
    return sum(map(mul, a, b))


def average(values):
    """Mean of independent values, and its statistical error."""
    mean = sum(values) / len(values)
    return mean, math.sqrt(sum((x - mean) ** 2 for x in values) / (len(values) - 1) / len(values))


# ---- formulas. Power densities are those for positive frequencies only.

def x_coth(x):
    return x / math.tanh(x) if abs(x) > 1e-6 else 1.0


def resistor(resistance, temperature, frequency, quantum):
    """Current noise in A^2/Hz: 4kT/R (Johnson, Nyquist), and with quantum noise (2hf/R)*coth(hf/2kT)."""
    return 4 * K * temperature / resistance * (x_coth(H * frequency / (2 * K * temperature)) if quantum else 1)


def barrier(current, voltage, temperature, frequency, quantum):
    """Current noise in A^2/Hz of a tunnel junction with a constant voltage: 2eI*coth(eV/2kT). With quantum noise it is
    the average of 2e(V +- hf/e)/R*coth(e(V +- hf/e)/2kT), where R = V/I."""
    v, x = E * voltage / (2 * K * temperature), H * frequency / (2 * K * temperature)
    return 4 * K * temperature * current / voltage * (0.5 * (x_coth(v + x) + x_coth(v - x)) if quantum else x_coth(v))


def linewidth(critical, resistance, current, temperature, quantum):
    """Width in Hz of the line that a shunted junction without capacitance emits. The noise around its own frequency
    mixes down and adds to the slow noise of the shunt (Likharev and Semenov; with quantum noise Koch et al.)."""
    voltage = resistance * math.sqrt(current ** 2 - critical ** 2)
    slope = resistance ** 2 * current / voltage
    mixed = 0.5 * (critical / current) ** 2 * (x_coth(E * voltage / (K * temperature)) if quantum else 1)
    return math.pi / FLUX ** 2 * slope ** 2 * 4 * K * temperature / resistance * (1 + mixed)


def rounded_voltage(critical, resistance, current, temperature, points=6000):
    """Mean voltage of a shunted junction without capacitance that noise helps over its energy barrier (Ambegaokar and
    Halperin)."""
    gamma, bias, step = FLUX * critical / (2 * math.pi * K * temperature), current / critical, 2 * math.pi / points
    total = 0.0
    for k in range(points + 1):  # Simpson's rule. The inner one of the two integrals is a Bessel function
        y = k * step
        z = 2 * gamma * math.sin(y / 2)
        bessel = sum(math.exp(z * (math.cos((m + 0.5) * math.pi / 64) - 1)) for m in range(64)) / 64
        weight = 1 if k in (0, points) else 4 if k % 2 else 2
        total += weight / 3 * math.exp(z - gamma * bias * y) * bessel * step
    return resistance * critical / gamma * -math.expm1(-2 * math.pi * gamma * bias) / total


# ---- measurements

def simulate(binary, folder, title, lines, options, step, stop, start, every):
    """Run a netlist and return the printed columns without the time."""
    netlist = ["* " + title, *lines, *options, f".tran {step:.12g} {stop:.12g} {start:.12g} {every:.12g}", ".end", ""]
    output = Path(folder) / "output.csv"
    result = subprocess.run([str(binary), "-m", "-V", "0", "-o", str(output), "-i"], cwd=folder, text=True,
                            errors="replace", input="\n".join(netlist), stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode or not output.is_file():
        raise SystemExit(f"{binary} failed:\n{result.stdout[-3000:]}")
    numbers = array("d")
    with output.open() as stream:
        width = next(stream).count(",") + 1
        for line in stream:
            numbers.extend(map(float, line.split(",")))
    output.unlink()
    return [numbers[k::width] for k in range(1, width)]


def density(traces, step, frequency, length):
    """Power density at a frequency, and its relative statistical error. Every trace is cut into pieces that overlap by
    half, and the Fourier component of each piece is squared (Welch's method)."""
    window = [1 - math.cos(2 * math.pi * k / length) for k in range(length)]
    waves = [[w * wave(2 * math.pi * frequency * step * k) for k, w in enumerate(window)] for wave in (math.cos, math.sin)]
    total, pieces = 0.0, 0
    for trace in traces:
        mean = sum(trace) / len(trace)
        for start in range(0, len(trace) - length + 1, length // 2):
            piece = trace[start:start + length]
            total += sum((dot(piece, wave) - mean * sum(wave)) ** 2 for wave in waves)
            pieces += 1
    return 2 * step * total / pieces / dot(window, window), math.sqrt(19 / 18 / pieces)


def steady(phase, bias):
    """The phase a junction would have if it turned at a constant speed instead of waiting where the supercurrent is
    largest. This leaves the slow drift that comes from noise."""
    turn = 2 * math.pi * math.floor(phase / (2 * math.pi) + 0.5)
    return turn + 2 * math.atan((bias * math.tan((phase - turn) / 2) - 1) / math.sqrt(bias ** 2 - 1))


class Bench:
    """Simulates many copies of a small circuit at once. Each copy has noise of its own."""

    def __init__(self, binary, folder, step=0.05e-12, neb="5T", temperature=4.2, seed=1, amount=1.0):
        self.binary, self.folder, self.step, self.neb = binary, folder, step, neb
        self.temperature, self.seed, self.copies = temperature, seed, max(8, round(100 * amount))

    def run(self, title, lines, kinds, stop, start, every, step=None):
        options = [f".temp {self.temperature:.12g}", f".neb {self.neb}",
                   f".option seed={self.seed}" + (f" noise={kinds}" if kinds else "")]
        return simulate(self.binary, self.folder, title, lines, options, step or self.step, stop, start, every)

    def spectrum(self, title, model, device, voltage, kinds, frequencies):
        """Current noise of a device at a constant voltage: its mean current, and density and error per frequency."""
        lines = [model] if model else []
        for k in range(1, self.copies + 1):
            lines += [f"V{k} {k} 0 {voltage:.12g}", device.format(k), f".print i(V{k})"]
        traces = self.run(title, lines, kinds, 1.35e-9, 50e-12, self.step)
        current = -sum(sum(t) / len(t) for t in traces) / len(traces)
        length = 2 * round(12.8e-12 / self.step)
        return current, [density(traces, self.step, f, length) for f in frequencies]

    def resistor(self, resistance, temperature, frequencies, quantum):
        device = f"R{{0}} {{0}} 0 {resistance} TEMP={temperature:.12g}"
        return self.spectrum("resistors", None, device, 0, "quantum" if quantum else "", frequencies)[1]

    def barrier(self, voltage, frequencies, quantum):
        """A junction without supercurrent. It has 160 ohm below its gap voltage of 2.8 mV and 16 ohm above."""
        model = ".model barrier jj(rtype=1, vg=2.8m, delv=0.1m, icrit=1e-12, r0=160, rn=16, cap=0)"
        kinds = "quantum,shot" if quantum else "shot"
        return self.spectrum("junctions", model, "B{0} {0} 0 barrier", voltage, kinds, frequencies)

    def capacitor(self, resistance, capacitance):
        """Mean square of the voltage in V^2."""
        lines, relaxation = [], resistance * capacitance
        for k in range(1, 2 * self.copies + 1):
            lines += [f"R{k} {k} 0 {resistance}", f"C{k} {k} 0 {capacitance}", f".print v({k})"]
        traces = self.run("RC circuits", lines, "", 1000 * relaxation, 10 * relaxation, relaxation / 2)
        value, error = average([dot(t, t) / len(t) for t in traces])
        return value, error / value

    def oscillator(self, critical, resistance, bias, quantum):
        """Frequency and linewidth in Hz of junctions that carry more than their critical current. The noise makes their
        phases drift apart, just as it makes the pulses of a clock drift."""
        lines, lag = [f".model shunted jj(rtype=0, icrit={critical}, rn={resistance}, cap=0)"], 200e-12
        for k in range(1, 2 * self.copies + 1):
            lines += [f"I{k} 0 {k} pwl(0 0 1p {critical * bias:.12g})", f"B{k} {k} 0 shunted", f".print phase B{k}"]
        traces = self.run("oscillators", lines, "quantum" if quantum else "", 100.5 * lag, lag, lag)
        growth = [[steady(b, bias) - steady(a, bias) for a, b in zip(t, t[1:])] for t in traces]
        mean = sum(map(sum, growth)) / sum(map(len, growth))
        value, error = average([sum((x - mean) ** 2 for x in g) / len(g) for g in growth])
        return mean / (2 * math.pi * lag), value / (2 * math.pi * lag), error / value

    def rounded_voltage(self, critical, resistance, current):
        lines, start, every = [f".model shunted jj(rtype=0, icrit={critical}, rn={resistance}, cap=0)"], 0.1e-9, 0.1e-9
        for k in range(1, self.copies + 1):
            lines += [f"I{k} 0 {k} pwl(0 0 1p {current:.12g})", f"B{k} {k} 0 shunted", f".print phase B{k}"]
        traces = self.run("junctions at their critical current", lines, "", 10.15e-9, start, every)
        span = every * (len(traces[0]) - 1)
        value, error = average([FLUX / (2 * math.pi) * (t[-1] - t[0]) / span for t in traces])
        return value, error / value

    def flicker(self, critical, frequency):
        """Fluctuation of the critical current in A^2/Hz: the supercurrent at a constant phase of pi/2."""
        lines, step = [f".model default jj(rtype=1, icrit={critical}, cap=0)"], 0.02 / frequency
        for k in range(1, max(4, self.copies // 4) + 1):
            lines += [f"P{k} {k} 0 pwl(0 0 10n {math.pi / 2:.17g})", f"B{k} {k} 0 default", f".print i(B{k})"]
        traces = self.run("critical currents", lines, "1/f", 600 / frequency, 10 / frequency, step, step)
        return density(traces, step, frequency, 512)


def checks(bench):
    """Name, formula, unit, expected value, measured value and relative statistical error of every check."""
    T = bench.temperature
    for quantum, temperature, frequencies in ((False, T, (0.1e12, 1e12)), (True, T, (0.1e12, 1e12)), (True, 0.1, (0.1e12,))):
        for f, (value, error) in zip(frequencies, bench.resistor(10, temperature, frequencies, quantum)):
            yield (f"{'Quantum' if quantum else 'Thermal'} noise of 10 ohm at {temperature:g} K, {f / 1e12:g} THz",
                   "(2hf/R)·coth(hf/2kT)" if quantum else "4kT/R", "pA²/Hz",
                   resistor(10, temperature, f, quantum) * 1e24, value * 1e24, error)
    for quantum, voltage, frequencies in ((False, 1e-3, (0.1e12,)), (False, 3.5e-3, (0.1e12,)), (True, 3.5e-3, (0.1e12, 1e12))):
        current, results = bench.barrier(voltage, frequencies, quantum)
        for f, (value, error) in zip(frequencies, results):
            yield (f"{'Quantum and shot' if quantum else 'Shot'} noise of a junction at {voltage * 1e3:g} mV, {f / 1e12:g} THz",
                   "the same for V + hf/e and V - hf/e, averaged" if quantum else "2eI·coth(eV/2kT)", "pA²/Hz",
                   barrier(current, voltage, T, f, quantum) * 1e24, value * 1e24, error)
    value, error = bench.capacitor(10, 1e-12)
    yield "Mean square voltage of 10 ohm and 1 pF", "kT/C", "µV²", K * T / 1e-12 * 1e12, value * 1e12, error
    value, error = bench.rounded_voltage(50e-6, 10, 50e-6)
    yield ("Voltage of a 50 µA junction at its critical current", "Ambegaokar–Halperin", "µV",
           rounded_voltage(50e-6, 10, 50e-6, T) * 1e6, value * 1e6, error)
    for quantum in (False, True):
        frequency, value, error = bench.oscillator(1e-3, 1.0, 1.5, quantum)
        yield (f"Linewidth of a junction at {frequency / 1e9:.0f} GHz, {'quantum' if quantum else 'thermal'} noise",
               "Koch–Van Harlingen–Clarke" if quantum else "Likharev–Semenov", "MHz",
               linewidth(1e-3, 1.0, 1.5e-3, T, quantum) / 1e6, value / 1e6, error)
    value, error = bench.flicker(100e-6, 1e8)
    yield ("1/f noise of a critical current of 100 µA, 100 MHz", "KF·Ic²/f", "pA²/Hz",
           2e-12 * T / 4.2 * (100e-6) ** 2 / 1e8 * 1e24, value * 1e24, error)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("binary", type=program, help="josaic, or the path to it")
    parser.add_argument("--step", type=float, default=0.05, help="timestep in ps (default: 0.05)")
    parser.add_argument("--neb", default="5T", help="bandwidth of the noise, as after .neb (default: 5T)")
    parser.add_argument("--temp", type=float, default=4.2, help="temperature in K (default: 4.2)")
    parser.add_argument("--seed", type=int, default=1, help="another seed draws other noise (default: 1)")
    parser.add_argument("--amount", type=float, default=1.0, help="amount of data: 4 takes four times as long and "
                        "halves the statistical error (default: 1)")
    parser.add_argument("--tolerance", type=float, default=4.0, help="deviation in %% that is all right, on top of three "
                        "times the statistical error (default: 4)")
    args = parser.parse_args()
    if not (args.step > 0 and args.temp > 0 and args.amount > 0):
        parser.error("the timestep, the temperature and the amount of data must be positive")
    sys.stdout.reconfigure(errors="replace")  # the output has a few characters that not every console knows
    print("| | Formula | Expected | Josaic | Deviation | Statistical error |")
    print("|---|---|---:|---:|---:|---:|")
    wrong = []
    with tempfile.TemporaryDirectory(prefix="josaic-noise-") as folder:
        bench = Bench(args.binary, folder, args.step * 1e-12, args.neb, args.temp, args.seed, args.amount)
        for name, formula, unit, expected, value, error in checks(bench):
            number = [f"{x:#.3g}".rstrip(".") + " " + unit for x in (expected, value)]
            deviation = value / expected - 1
            print(f"| {name} | {formula} | {number[0]} | {number[1]} | {100 * deviation:+.1f} % | {100 * error:.1f} % |", flush=True)
            if abs(deviation) > args.tolerance / 100 + 3 * error:
                wrong.append(name)
    if wrong:
        print("\nToo far off: " + "; ".join(wrong))
    return 1 if wrong else 0


if __name__ == "__main__":
    sys.exit(main())
