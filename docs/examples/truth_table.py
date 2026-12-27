"""Check the truth table of the clocked gate in xor.cir."""

from sfqtools import pulses, read, run

# What xor.cir sends to the inputs a and b before each clock pulse, and the right output after it
RIGHT = [((0, 0), 0), ((0, 1), 1), ((1, 0), 1), ((1, 1), 0), ((0, 0), 0), ((0, 0), 0)]


def table(output):
    """For each clock pulse its time, and how many pulses came in at a and b before it and out at q after it."""
    time = output["time"]
    clock, a, b, q = (pulses(time, output[f"P({node})"]) for node in ("CLK", "A", "B", "Q1"))
    rows = []
    for before, now, after in zip([0, *clock], clock, [*clock[1:], time[-1]]):
        inputs = tuple(sum(before < t < now for t in signal) for signal in (a, b))
        rows.append((now, inputs, sum(now < t < after for t in q)))
    return rows


def correct(output):
    """True if every clock pulse is there, with the right inputs and the right output."""
    return [(inputs, q) for _, inputs, q in table(output)] == RIGHT


if __name__ == "__main__":
    result = run(read("xor.cir"))
    print("clock       a  b  output")
    for now, (a, b), q in table(result):
        print(f"{now * 1e12:6.1f} ps   {a}  {b}  {q}")
    print("correct" if correct(result) else "WRONG")
