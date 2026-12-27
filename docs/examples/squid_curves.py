"""I-V and V-Phi curves of the SQUID in squid.cir. Every point is a run of its own."""

from sfqtools import change, mean_voltage, parallel, read, run

NETLIST = read("squid.cir")
PERIOD = 1.034e-3  # control current for one flux quantum, in A


def voltage(point):
    """The mean voltage at a bias current (A) and a flux (in flux quanta)."""
    bias, flux = point
    output = run(change(NETLIST, IBIAS=bias, ICONTROL=flux * PERIOD))
    return mean_voltage(output["time"], output["P(TOP)"])


if __name__ == "__main__":
    fluxes = [k / 16 for k in range(33)]
    print("flux/Phi0  V at 220 uA")
    for flux, v in zip(fluxes, parallel(voltage, [(220e-6, flux) for flux in fluxes])):
        print(f"{flux:9.4f}  {v * 1e6:6.1f} uV")
    currents = [10e-6 * k for k in range(41)]
    print("bias       V at 0      V at 1/2 flux quantum")
    points = [(current, flux) for current in currents for flux in (0, 0.5)]
    voltages = parallel(voltage, points)
    for current, v0, v1 in zip(currents, voltages[::2], voltages[1::2]):
        print(f"{current * 1e6:5.0f} uA  {v0 * 1e6:7.1f} uV  {v1 * 1e6:7.1f} uV")
