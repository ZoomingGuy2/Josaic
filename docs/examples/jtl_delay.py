"""When does the pulse pass each printed junction of the JTL in jtl.cir?"""

from sfqtools import pulses, read, run

if __name__ == "__main__":
    result = run(read("jtl.cir"))
    for name in ("B1|X1", "B1|X3", "B1|X5", "B1|X7"):
        times = pulses(result["time"], result[f"P({name})"])
        print(name, *(f"{time * 1e12:.2f} ps" for time in times))
