# Accuracy benchmarks

- [`timestep.py`](timestep.py) shows how much the result of any netlist depends on the timestep.
- [`noise.py`](noise.py) compares the noise of resistors and junctions with exact formulas.
- [`jitter.py`](jitter.py) compares the timing jitter of SFQ pulses with a separate solver of about 40 lines of Python in the same file.
- [`run_accuracy.py`](run_accuracy.py) compares rounded and exact transmission-line delays with a WRspice
  reference, on a small AQFP circuit.

`jitter.py` needs Python 3 with NumPy, the others Python 3 and nothing else. The pages
[accuracy](../../docs/accuracy.md) and [noise](../../docs/noise_sources.md#how-accurate-is-it) explain the results.

## The timestep: `timestep.py`

The script runs a netlist at several timesteps and compares each run with the one at the smallest
step:

```sh
python3 benchmarks/accuracy/timestep.py build/dev/josaic test/ex_ksa4bit.cir \
  --steps 0.25,0.125,0.05,0.025,0.01,0.0025 -A
```

| Timestep | Run | Time | Largest error | Of peak | Largest pulse shift | Pulses | Missing |
|---:|---|---:|---:|---:|---:|---:|---:|
| 0.25 ps | default | 0.09 s | 295 µV | 28 % | 159 fs | 31 | 0 |
| 0.125 ps | default | 0.13 s | 123 µV | 12 % | 106 fs | 31 | 0 |
| 0.05 ps | default | 0.25 s | 54.4 µV | 5.2 % | 40.8 fs | 31 | 0 |
| 0.025 ps | default | 0.45 s | 20.1 µV | 1.9 % | 14.7 fs | 31 | 0 |
| 0.01 ps | default | 1.03 s | 303 nV | 0.029 % | 0.0278 fs | 31 | 0 |
| 0.0025 ps | default | 3.96 s | reference | | | | |
| 0.25 ps | -A | 0.12 s | 138 µV | 13 % | 26.8 fs | 31 | 0 |
| 0.125 ps | -A | 0.19 s | 40 µV | 3.9 % | 13.6 fs | 31 | 0 |
| 0.05 ps | -A | 0.33 s | 6.74 µV | 0.65 % | 1.26 fs | 31 | 0 |
| 0.025 ps | -A | 0.60 s | 1.86 µV | 0.18 % | 0.166 fs | 31 | 0 |
| 0.01 ps | -A | 1.03 s | 303 nV | 0.029 % | 0.0278 fs | 31 | 0 |

- *Largest error* is the largest difference to the reference over all printed values, for each unit.
- *Largest pulse shift* is how far a pulse is off in time. A pulse is timed where its trace passes half of its
  largest value. *Missing* counts pulses without a partner within 3 ps (`--window`).
- `-A` adds runs with exact line delays. `--stock /path/to/josim-cli` adds one with another program, for example
  the original JoSIM, at the step of the netlist.

The error of a run is about the square of its step, so the reference should have at most a quarter of the
smallest step you are interested in. All steps must divide the print step of the netlist. The netlist
goes to JoSIM through the standard input, without its `.file` and `.iv` lines, so nothing is written next
to it. Switch noise off for this test: a run with another step draws other noise.

CTest runs this script on a small netlist as `regression::timestep`.

## Noise: `noise.py` and `jitter.py`

```sh
python3 benchmarks/accuracy/noise.py build/dev/josaic
python3 benchmarks/accuracy/jitter.py build/dev/josaic
```

Both print a table with the expected value, the value from Josaic, the deviation and the statistical error.
[Noise](../../docs/noise_sources.md#how-accurate-is-it) shows both tables. The noise is random, so expect
deviations of up to about twice the statistical error on top of the effect of the timestep.

- `noise.py` takes about half a minute. Its exit code is 1 if a value is further off than `--tolerance` (4%) plus three times the
  statistical error. `--amount 4` halves the statistical error and takes four times as long. `--step`, `--neb`, `--temp`
  and `--seed` change the timestep in ps, the bandwidth, the temperature in kelvin and the random numbers.
- `jitter.py` sends 4,000 pulses through each line, on four cores in about 40 s. `--pulses 16000` halves the
  statistical error, `--step` and `--neb` change the settings of Josaic, `--jobs` the number of processes.

CTest runs short versions of both as `regression::noise_scripts`.

## Line delays: `run_accuracy.py`

JoSIM rounds the delay of each lossless line (`T`) to a whole number of timesteps. Josaic does the same by
default. `-A` (`--accuracy`, `--accurate-delays`) keeps the exact delay: delays of one step
or more interpolate the recorded wave, shorter ones include the present sample.

[`near_time_dense.cir`](near_time_dense.cir) has four junctions and four lines. It is cut out of a 32-bit
AQFP adder at the output (Sum 11) and the time where rounding the delays caused the largest error in the
whole run, so a small circuit is enough to compare with a WRspice reference. The reference is
[a WRspice trace](wrspice_physical_0p9765625fs.csv) with the original delays, made with
[this netlist](wrspice_physical_0p9765625fs.cir): WRspice 4.3.23, Gear integration of order 2, steps of at
most 0.98 fs. Twice that step changes the current at 3339 ps by 0.0003 µA.

```sh
python3 benchmarks/accuracy/run_accuracy.py build/dev/josaic
```

| Mode | I(3339 ps) (µA) | Absolute error vs WRspice (µA) | RMS 3333–3344 ps (µA) | Descending crossing (ps) |
|---|---:|---:|---:|---:|
| Rounded (default) | 2.952230 | 0.362265 | 0.969390 | 3339.7449 |
| Fractional (`-A` / `--accuracy`) | 3.131098 | 0.183397 | 0.119333 | 3339.9759 |
| WRspice physical delay | 3.314495 | 0.000000 | 0.000000 | 3340.0254 |

Look at the RMS and the crossing, not at the single value in the first column. With rounded delays this circuit
decides by a hair: changing the bias source by a few parts in 10¹³ moves the current at
3339 ps to anywhere between about -5.3 and +5.4 µA, with every solver including the reference path. JoSIM 3.1.0
gives 5.353546 µA there, and the previous engine (`-b`) 1.687913 µA. The RMS was at
least 0.44 µA in all runs changed like that. With exact delays the result does not react to such changes.

CTest runs this check as `regression::accuracy`. It also verifies that the three spellings of the option give
the same result.
