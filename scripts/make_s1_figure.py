#!/usr/bin/env python3
"""Histogram of the lowest singlet and triplet excitation energies.

Reads the arrays saved by check_excited_states.py --dump and plots S1 and T1
for the molecules without imaginary frequencies, in the Scientific Data
figure style (sans-serif lettering, white background, comma thousands
separators, untruncated count axis).

Usage:
    python3 make_s1_figure.py s1_t1.npz ../figures/excitation_energy_hist.png
"""
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter

plt.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
                     "font.size": 9})


def main():
    d = np.load(sys.argv[1])
    keep = d["no_imag"]
    s1, t1 = d["s1"][keep], d["t1"][keep]
    bins = np.arange(0.0, 10.05, 0.05)
    fig, ax = plt.subplots(figsize=(3.5, 2.6), dpi=300)
    ax.hist(s1, bins=bins, histtype="step", color="#1f4e8c", linewidth=1.2, label="Lowest singlet (S$_1$)")
    ax.hist(t1, bins=bins, histtype="step", color="#c0392b", linewidth=1.2, linestyle="--",
            label="Lowest triplet (T$_1$)")
    ax.set_xlabel("Vertical excitation energy (eV)")
    ax.set_ylabel("Number of molecules")
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 1.3 * max(np.histogram(s1, bins)[0].max(), np.histogram(t1, bins)[0].max()))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(v):,}"))
    ax.legend(frameon=False, fontsize=8, loc="upper right", ncol=1)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(sys.argv[2], facecolor="white")
    print(f"molecules plotted: {keep.sum():,}", file=sys.stderr)


if __name__ == "__main__":
    main()
