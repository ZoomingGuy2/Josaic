"""How many chips would work? The gate of xor.cir with random deviations of all its parts."""

from sfqtools import parallel, read, run
from truth_table import correct

NETLIST = read("xor.cir")
CHIPS = 200


def works(job):
    """Simulate one chip. The seed decides the value of every junction, inductor and resistor."""
    sigma, seed = job
    return correct(run(NETLIST + f".spread {3 * sigma}\n.option seed={seed}\n"))  # .spread means 3 standard deviations


if __name__ == "__main__":
    for sigma in (0.02, 0.04, 0.06, 0.08, 0.1):
        good = sum(parallel(works, [(sigma, seed) for seed in range(1, CHIPS + 1)]))
        print(f"standard deviation {100 * sigma:3.0f}%: {good} of {CHIPS} chips work")
