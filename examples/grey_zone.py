"""Grey zone of the comparator in comparator.cir: how often is the output 1 at each input current?"""

import math
from statistics import NormalDist

from sfqtools import change, parallel, pulses, read, run

NETLIST = read("comparator.cir")
CURRENTS = range(-10, 11)  # uA
RUNS = 10  # for each current, with 100 decisions each


def ones(job):
    """How many clock pulses give a 1, and how many clock pulses there are."""
    current, seed = job
    output = run(change(NETLIST, IIN=f"{current}u", seed=seed))
    return len(pulses(output["time"], output["P(M)"])), len(pulses(output["time"], output["P(K3)"]))


def fit(currents, shares):
    """Threshold and width of the normal distribution that fits best, from a straight line through its quantiles."""
    points = [(x, NormalDist().inv_cdf(p)) for x, p in zip(currents, shares) if 0.02 < p < 0.98]
    n = len(points)
    mx, my = sum(x for x, _ in points) / n, sum(y for _, y in points) / n
    slope = sum((x - mx) * (y - my) for x, y in points) / sum((x - mx) ** 2 for x, _ in points)
    return mx - my / slope, 1 / slope


if __name__ == "__main__":
    jobs = [(current, 1 + run_ + RUNS * k) for k, current in enumerate(CURRENTS) for run_ in range(RUNS)]
    results = parallel(ones, jobs)
    shares = []
    for k, current in enumerate(CURRENTS):
        count, total = map(sum, zip(*results[k * RUNS:(k + 1) * RUNS]))
        shares.append(count / total)
        print(f"{current:4} uA  {count:4} of {total}  {100 * shares[-1]:5.1f}%")
    threshold, sigma = fit(CURRENTS, shares)
    print(f"threshold {threshold:.2f} uA, sigma {sigma:.2f} uA, grey zone {sigma * math.sqrt(2 * math.pi):.2f} uA")
