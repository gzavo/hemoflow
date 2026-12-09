#!/usr/bin/env python
"""Plot the sac mean velocity of the multi-cycle aneurysm run (output of utils/sack_mean_velocity.py -o).

Left: the whole run with the last cycle shaded; right: the cycles overlaid on the time within the cycle.
The time step comes from the solver XML, the cycle length from its waveform file (3 cycles in one period).

  python plot_sac_cycles.py CONFIG.xml SAC_VELOCITY.csv OUT.png
Environment: hemoflow.
"""
import argparse
import os
import re

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("config")
ap.add_argument("csv")
ap.add_argument("png")
args = ap.parse_args()
CYCLES = 3

xml = open(args.config).read()
dt = float(re.search(r"<dt>\s*([^<\s]+)", xml).group(1))
wave = os.path.join(os.path.dirname(os.path.abspath(args.config)),
                    re.search(r"<timeScaleFunction>\s*([^<\s]+)", xml).group(1))
P = float(open(wave).read().split()[-2]) / CYCLES

d = np.genfromtxt(args.csv, delimiter=",", names=True)
t, u = d["step"] * dt, d["mean_velocity_magnitude"]
cyc = np.minimum((t // P + 1e-9).astype(int), CYCLES - 1)
last = cyc == CYCLES - 1

fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.2))
a.plot(t, u, color="C0", lw=1.3)
a.axvspan((CYCLES - 1) * P, CYCLES * P, color="0.9", label="last cycle (verification average)")
a.axhline(u[last].mean(), color="k", ls="--", lw=0.8, label=f"last-cycle mean {u[last].mean():.4f} m/s")
for k in range(1, CYCLES):
    a.axvline(k * P, color="0.5", lw=0.6)
a.set(xlabel="time [s]", ylabel="sac mean |u| [m/s]", title=f"Aneurysm sac velocity, {CYCLES} cycles")
a.legend(fontsize=8)
for k in range(CYCLES):
    m = cyc == k
    b.plot(t[m] - k * P, u[m], label=f"cycle {k + 1}, mean {u[m].mean():.4f}")
b.set(xlabel="time in cycle [s]", ylabel="sac mean |u| [m/s]", title="Cycles overlaid")
b.legend(fontsize=8)
fig.tight_layout()
fig.savefig(args.png, dpi=150)
print("wrote", args.png)
