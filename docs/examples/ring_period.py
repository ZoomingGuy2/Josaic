"""Period and jitter of the ring oscillator in ring.cir, from every passage of the flux quantum."""

from statistics import stdev

from sfqtools import pulses, read, run

if __name__ == "__main__":
    result = run(read("ring.cir"))
    times = pulses(result["time"], result["P(N5)"])[10:]  # without the first turns, until the ring has settled
    period = (times[-1] - times[0]) / (len(times) - 1)
    print(f"{len(times) - 1} turns, period {period * 1e12:.2f} ps")
    for turns in (1, 10, 100):
        # How much the time for so many turns varies, from pieces of the run that do not overlap
        pieces = [later - earlier for earlier, later in zip(times[::turns], times[turns::turns])]
        print(f"jitter after {turns:3} turns: {stdev(pieces) * 1e12:.2f} ps, from {len(pieces)} pieces")
