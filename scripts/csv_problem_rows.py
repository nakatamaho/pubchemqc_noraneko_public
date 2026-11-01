#!/usr/bin/env python3
"""List the master-CSV rows with missing excited states, negative excitation
energies or a missing imaginary-frequency count.

Output columns (tab-separated, no header): CID, number of missing excitation
energies (of 10 singlets and 10 triplets), any negative excitation energy
(0/1), missing imaginary-frequency count (0/1), natom,
optimization_trajectory_steps, calculation_success.

Usage:
    python3 csv_problem_rows.py <master.csv.xz> > csv_problem_rows.tsv
"""
import csv
import lzma
import math
import sys


def fval(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def main():
    with lzma.open(sys.argv[1], "rt", encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh):
            s = [fval(r[f"singlet_exc_energy_{n}_ev"]) for n in range(1, 11)]
            t = [fval(r[f"triplet_exc_energy_{n}_ev"]) for n in range(1, 11)]
            miss = sum(v is None for v in s + t)
            neg = any(v is not None and v < 0 for v in s + t)
            noimag = r["num_imaginary_frequencies"].strip() == ""
            if miss or neg or noimag:
                print("\t".join([r["compound_id"], str(miss), str(int(neg)), str(int(noimag)),
                                 r["natom"], r["optimization_trajectory_steps"],
                                 r["calculation_success"]]))


if __name__ == "__main__":
    main()
