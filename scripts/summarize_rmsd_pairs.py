#!/usr/bin/env python3
"""Summarize RMSD pair files from compare_b3lyp2017_geometries.py or compare_pm6_geometries.py.

The mirrored RMSD is used (smaller of direct and mirrored) only when the PubChem
isomeric SMILES has no '@', that is, no specified tetrahedral stereocentre;
otherwise the direct RMSD is used.

Usage:
    python3 summarize_rmsd_pairs.py pairs.tsv > summary.json
"""
import csv
import json
import sys

BINS = [(1, 5), (6, 10), (11, 15), (16, 20), (21, 99)]


def main():
    ok, status = [], {}
    for r in csv.reader(open(sys.argv[1]), delimiter="\t"):
        if len(r) < 6:
            continue
        status[r[2]] = status.get(r[2], 0) + 1
        if r[2] != "ok":
            continue
        direct, mirrored = float(r[3]), float(r[4])
        ok.append((int(r[1]), direct if "@" in r[5] else min(direct, mirrored)))
    n = len(ok)
    v = sorted(x for _, x in ok)
    pct = lambda vals, cond: round(100 * sum(map(cond, vals)) / len(vals), 1)
    out = {"status": status, "compared": n, "median_rmsd": v[n // 2],
           "pct_lt_0.2": pct(v, lambda x: x < 0.2), "pct_0.2_0.5": pct(v, lambda x: 0.2 <= x < 0.5),
           "pct_ge_0.5": pct(v, lambda x: x >= 0.5), "by_heavy_atoms": {}}
    for lo, hi in BINS:
        s = [x for h, x in ok if lo <= h <= hi]
        if s:
            out["by_heavy_atoms"][f"{lo}-{hi}"] = {"n": len(s), "pct_lt_0.2": pct(s, lambda x: x < 0.2),
                                                   "pct_ge_0.5": pct(s, lambda x: x >= 0.5),
                                                   "median": sorted(s)[len(s) // 2]}
    json.dump(out, sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    main()
