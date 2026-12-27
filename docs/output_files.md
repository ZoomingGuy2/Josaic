# Output files

The [`.print` lines](syntax.md#output) of the netlist say what is recorded, and `-o` says where it goes. The ending of the file name chooses the format:

| Ending | Format | Digits |
|---|---|---|
| `.csv` | Numbers separated by commas. The first line has the names. For spreadsheets, Python, MATLAB, Origin | 7 |
| `.dat` | The same with spaces. For gnuplot and older scripts | 7 |
| `.raw` | The text form of the SPICE raw file, for SPICE waveform viewers | 6 |

Any other ending is an error. Everything is in seconds, volts, amperes and radians.

## CSV and DAT

```text
time,"V(1)","P(B1)","I(ITRIG)"
0.000000e+00,0.000000e+00,0.000000e+00,0.000000e+00
5.000000e-14,3.106543e-07,3.146446e-05,0.000000e+00
```

- One line for each printed time. The number of lines is the simulated time divided by the interval of the output.
- The first time is 0, or the start of the output if `.tran` has one. The stop time itself is not included: 60 ps in steps of 0.05 ps are 1,200 lines, the last one at
  59.95 ps.
- The columns have the order of the `.print` lines. Names are in capital letters, and parts of subcircuits have a bar: `P(B1.X1)` becomes `P(B1|X1)`.
- **Seven digits** are plenty for voltages and currents. In runs longer than 100 ns they limit the times, see
  [Long simulations](guide_long_runs.md#mind-the-seven-digits).

## RAW

```text
Title: "result"
Date: Sat Dec 26 18:41:17 2026
Plotname: Transient Analysis
Flags: real
No. Variables: 4
No. Points: 1200
Command: Josaic v1.0.0
Variables:
 0 time Seconds
 1 V(1) Voltage
 2 P(B1) Phase
 3 ITRIG#branch Current
Values:
0    0
     0
     0
     0
1    5e-14
```

Currents have the name of the component followed by `#branch`. Six digits are not enough for the times in runs longer than 10 ns with a step of 0.01 ps, or 100 ns with 0.1 ps.

## Several files from one run

`.file NAME` in the netlist sends all `.print` lines after it to that file:

```text
.file phases.csv
.print P(B1)
.file voltage.dat
.print V(1)
```

- The files are written to the folder of the netlist. The ending works as above; a name without an ending gives a RAW file.
- If you also give `-o`, that file gets all columns.

## I-V curves

The command [`.iv`](guide_iv_squid.md#a-single-junction) writes a file of its own with two columns, `V,I`: the voltage first, in volts and amperes.

## No file

Without `-o` and without `.file` the table appears in the terminal. With `-m` nothing appears.
The table is written at the end of a run, so a run that you stop leaves no file.
