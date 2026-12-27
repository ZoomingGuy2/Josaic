"""Plot every column of a CSV file from Josaic: python3 plot.py result.csv. Needs matplotlib."""

import csv
import sys

import matplotlib.pyplot as plt

with open(sys.argv[1], newline="") as file:
    names, *rows = csv.reader(file)
time = [float(row[0]) * 1e12 for row in rows]
figure, axes = plt.subplots(len(names) - 1, sharex=True, squeeze=False)
for k, ax in enumerate(axes[:, 0], 1):
    ax.plot(time, [float(row[k]) for row in rows], linewidth=1)
    ax.set_ylabel(names[k])
ax.set_xlabel("time (ps)")
plt.show()
