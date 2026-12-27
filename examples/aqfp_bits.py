"""Read the bits of the AQFP chain in aqfp.cir: the sign of the current in LQ while a buffer is switched on."""

from sfqtools import read, run

PERIOD, SHIFT = 200e-12, 50e-12  # clock period, and the time from one phase to the next
DATA = [1, 0, 1, 1, 0]


def bits(output, buffer):
    """The bits of buffer 1 to 4. Each is read when the clock current of this buffer has its maximum."""
    time, current = output["time"], output[f"I(LQ|X{buffer})"]
    step = time[1] - time[0]
    times = [PERIOD / 2 + (buffer - 1) * SHIFT + k * PERIOD for k in range(len(DATA))]
    return [int(current[round(t / step)] > 0) for t in times]


if __name__ == "__main__":
    result = run(read("aqfp.cir"))
    print("data    ", *DATA)
    for number in range(1, 5):
        print(f"buffer {number}", *bits(result, number))
