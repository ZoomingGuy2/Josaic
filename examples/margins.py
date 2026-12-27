"""Margins of the gate in xor.cir: how far can a parameter move before the truth table is wrong?"""

from sfqtools import change, parallel, read, run, value
from truth_table import correct

NETLIST = read("xor.cir")
NAMES = ["BIAS", "JC", "IND",  # all bias currents, all critical currents, all inductors of the gate
         "IIN", "ISTO", "IMID", "ICLK", "IRES", "IOUT"]  # single bias currents


def works(name, percent):
    """Does the gate work when this parameter is changed by so many percent?"""
    return correct(run(change(NETLIST, **{name: f"{value(NETLIST, name)}*{1 + percent / 100}"})))


def limit(job):
    """The last whole percent, at most 60, up to which the gate works. sign is -1 or 1."""
    name, sign = job
    good, bad = 0, 61
    while bad - good > 1:
        middle = (good + bad) // 2
        if works(name, sign * middle):
            good = middle
        else:
            bad = middle
    return sign * good


if __name__ == "__main__":
    limits = parallel(limit, [(name, sign) for name in NAMES for sign in (-1, 1)])
    for name, low, high in zip(NAMES, limits[::2], limits[1::2]):
        print(f"{name:5} {low:+4d}% {high:+4d}%")
