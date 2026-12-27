"""Timing jitter of SFQ pulses in the JTL of jtl_jitter.cir, from many runs with different noise."""

from statistics import mean, stdev

from sfqtools import change, parallel, pulses, read, run

NETLIST = read("jtl_jitter.cir")
PERIOD, RUNS = 50e-12, 50
NODES = ["P(N5)", "P(N10)", "P(N15)", "P(N20)"]


def delays(seed):
    """For each node, how long after its input pulse each pulse arrives. The first pulses are left out."""
    output = run(change(NETLIST, seed=seed))
    result = []
    for node in NODES:
        arrivals = pulses(output["time"], output[node])[1:40]
        result.append([time - (k + 2) * PERIOD for k, time in enumerate(arrivals)])
    return result


if __name__ == "__main__":
    runs = parallel(delays, range(1, RUNS + 1))
    print("node     pulses   mean delay   jitter")
    for node, parts in zip(NODES, zip(*runs)):
        times = [time for part in parts for time in part]
        print(f"{node:7} {len(times):6}   {mean(times) * 1e12:7.2f} ps   {stdev(times) * 1e15:4.0f} fs")
