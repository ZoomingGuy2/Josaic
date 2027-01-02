# All guides and example files

Each guide has a complete netlist that runs, its real output and a picture. All files are in the folder
[`docs/examples`](https://github.com/ZoomingGuy2/Josaic/tree/master/docs/examples) of the repository, and a test runs them with every
version of Josaic, so the numbers on the pages stay right.

| Guide | What you learn | Files |
|---|---|---|
| [First simulation](first_simulation.md) | A netlist line by line, the table, a plot | [first_pulse.cir](examples/first_pulse.cir), [plot.py](examples/plot.py) |
| [SFQ pulses in a JTL](ex_usage.md) | Subcircuits, input pulses, counting pulses and measuring delays | [jtl.cir](examples/jtl.cir), [jtl_delay.py](examples/jtl_delay.py) |
| [A logic cell and its truth table](guide_logic_cell.md) | A clocked RSFQ gate with a test bench, and a script that checks it | [xor.cir](examples/xor.cir), [xor_cells.cir](examples/xor_cells.cir), [truth_table.py](examples/truth_table.py) |
| [Margins and yield](guide_margins.md) | Limits of each value, random deviations | [margins.py](examples/margins.py), [monte_carlo.py](examples/monte_carlo.py) |
| [I-V curves and SQUIDs](guide_iv_squid.md) | `.iv`, slow ramps, mean voltages, magnetic flux | [junction_iv.cir](examples/junction_iv.cir), [squid.cir](examples/squid.cir), [squid_curves.py](examples/squid_curves.py) |
| [AQFP buffers](guide_aqfp.md) | Coupled inductors, a clock with four phases, reading bits | [aqfp.cir](examples/aqfp.cir), [aqfp_bits.py](examples/aqfp_bits.py) |
| [Transmission lines](guide_lines.md) | Rounded delays and the option `-A` | [ptl.cir](examples/ptl.cir), [clock_line.cir](examples/clock_line.cir) |
| [Lines with losses](lossy_lines.md) | What niobium lines do to a pulse, and when it matters | [lossy_line.cir](examples/lossy_line.cir) |
| [Jitter and errors from noise](guide_noise.md) | Many runs with noise, jitter, the grey zone of a comparator | [jtl_jitter.cir](examples/jtl_jitter.cir), [jtl_jitter.py](examples/jtl_jitter.py), [comparator.cir](examples/comparator.cir), [grey_zone.py](examples/grey_zone.py) |
| [Is the timestep small enough?](guide_timestep.md) | Checking a result with a smaller step | the netlists above |
| [Long simulations](guide_long_runs.md) | What to print, digits, splitting the work | [ring.cir](examples/ring.cir), [ring_period.py](examples/ring_period.py) |
| [Running it from Python](guide_python.md) | Everything the scripts have in common | [sfqtools.py](examples/sfqtools.py) |

To try one, save its files in one folder and open a terminal there:

```sh
josaic -o jtl.csv jtl.cir
python3 plot.py jtl.csv
python3 jtl_delay.py
```

The netlists need nothing but Josaic. The scripts need Python 3.8 or newer and `sfqtools.py` in the same folder; only `plot.py` also needs matplotlib.

## More circuits

- The folder [`test`](https://github.com/ZoomingGuy2/Josaic/tree/master/test) of the repository has larger ones. Names of complete circuits begin with `ex_`, for
  example the 4-bit adder `ex_ksa4bit.cir`. Small ones for single components are in `test/comp`.
- For programs in C++, [`examples/optimizer`](https://github.com/ZoomingGuy2/Josaic/tree/master/examples/optimizer) searches a margin with the
  [library](API.md#timing-checks-in-the-optimizer) and checks the times of pulses in phase, voltage and current.
- [Flux noise and SQUIDs](squid_noise.md) and [Junctions with a gate](gate_junctions.md) have examples of their own.
