#!/usr/bin/env python3
"""Element-occurrence and IE-versus-HOMO figures in the Scientific Data style.

One sequential pass over the gs_td_min_set CSV collects (i) the number of
molecules containing each element, parsed from pubchem_molecular_formula,
and (ii) the vertical ionization energy and the negative HOMO energy (eV) of
the molecules with a successful cation calculation (the cation_set). The
figures use sans-serif lettering, a white background and comma thousands
separators.

Usage:
    python3 make_validation_figures.py <gs_td_min_set.csv.xz | cache.npz> <figures_dir> [--cache cache.npz]

With --cache, the parsed values are saved so that the figures can be redrawn
from the .npz file without reading the CSV again.
"""
import csv
import lzma
import os
import re
import sys
from collections import Counter

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm
from matplotlib.ticker import FuncFormatter

HARTREE_EV = 27.211386245988
ELEMENT_RE = re.compile(r"([A-Z][a-z]?)")
plt.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
                     "font.size": 9})
COMMA = FuncFormatter(lambda v, _: f"{int(v):,}")


def read(path):
    elements, ie, homo = Counter(), [], []
    with lzma.open(path, "rt", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            elements.update(set(ELEMENT_RE.findall(row["pubchem_molecular_formula"])))
            if row["cation_calculation_status"] != "success":
                continue
            try:
                ie.append(float(row["ionization_potential_hartree"]) * HARTREE_EV)
                homo.append(-float(row["alpha_homo_hartree"]) * HARTREE_EV)
            except ValueError:
                pass
    return elements, np.array(ie), np.array(homo)


def element_figure(elements, out):
    order = sorted(elements, key=lambda e: -elements[e])
    fig, ax = plt.subplots(figsize=(7.2, 2.6), dpi=300)
    ax.bar(range(len(order)), [elements[e] for e in order], color="#1f4e8c", width=0.75)
    ax.set_yscale("log")
    ax.set_xticks(range(len(order)), order, fontsize=7)
    ax.set_xlim(-0.6, len(order) - 0.4)
    ax.set_xlabel("Element")
    ax.set_ylabel("Number of molecules (log scale)")
    ax.yaxis.set_major_formatter(COMMA)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(out, facecolor="white")


def ie_figure(ie, homo, out):
    a, b = np.polyfit(homo, ie, 1)
    fig, ax = plt.subplots(figsize=(3.5, 3.1), dpi=300)
    lo, hi = 3.0, 15.0
    h = ax.hexbin(homo, ie, gridsize=120, extent=(lo, hi, lo, hi), norm=LogNorm(), cmap="viridis",
                  mincnt=1, linewidths=0)
    ax.plot([lo, hi], [lo, hi], color="black", linestyle="--", linewidth=0.8, label="Equality")
    ax.plot([lo, hi], [a * lo + b, a * hi + b], color="#c0392b", linewidth=0.8, label="Linear fit")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ax.set_xticks(np.arange(4, 15, 2))
    ax.set_yticks(np.arange(4, 15, 2))
    ax.set_xlabel("Negative HOMO energy (eV)")
    ax.set_ylabel("Vertical ionization energy (eV)")
    ax.legend(frameon=False, fontsize=8, loc="lower right", handlelength=1.6)
    cb = fig.colorbar(h, ax=ax, shrink=0.8)
    cb.set_label("Molecules per bin")
    cb.ax.yaxis.set_major_formatter(COMMA)
    fig.tight_layout()
    fig.savefig(out, facecolor="white")
    return a, b


def main():
    if sys.argv[1].endswith(".npz"):
        d = np.load(sys.argv[1])
        elements = Counter(dict(zip(d["el_names"].tolist(), d["el_counts"].tolist())))
        ie, homo = d["ie"], d["homo"]
    else:
        elements, ie, homo = read(sys.argv[1])
    if "--cache" in sys.argv:
        names = sorted(elements)
        np.savez_compressed(sys.argv[sys.argv.index("--cache") + 1], el_names=np.array(names),
                            el_counts=np.array([elements[e] for e in names]), ie=ie, homo=homo)
    outdir = sys.argv[2]
    element_figure(elements, os.path.join(outdir, "elements_count.png"))
    a, b = ie_figure(ie, homo, os.path.join(outdir, "IP_vs_minusHOMO.png"))
    print(f"elements {len(elements)}; cation_set {len(ie):,}; fit slope {a:.3f} intercept {b:.3f}; "
          f"MAE {np.mean(np.abs(ie - homo)):.3f} eV", file=sys.stderr)


if __name__ == "__main__":
    main()
