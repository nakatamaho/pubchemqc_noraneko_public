"""Recount master-table statistics quoted in the manuscript from the master CSV.

Usage: python3 recount_master_csv.py <master.csv.xz> > recount.json

Reports row and unique-CID counts, topology_match_level and imaginary-frequency
distributions, cation/anion status pairs, and optimization step statistics.
Uses only the Python standard library.
"""
import csv, json, lzma, sys
from collections import Counter
path = sys.argv[1]
topo, imag, ion, steps = Counter(), Counter(), Counter(), []
n = 0
cids = set()
with lzma.open(path, "rt", encoding="utf-8", newline="") as fh:
    for row in csv.DictReader(fh):
        n += 1
        cids.add(row["compound_id"])
        topo[row["topology_match_level"]] += 1
        v = row["num_imaginary_frequencies"].strip()
        try:
            k = int(float(v)); imag["0" if k == 0 else "1" if k == 1 else ">=2" if k > 1 else "neg"] += 1
        except ValueError:
            imag["missing:" + v[:20]] += 1
        ion[(row["cation_calculation_status"], row["anion_calculation_status"])] += 1
        s = row["optimization_trajectory_steps"].strip()
        try:
            s = int(float(s))
            if s > 0: steps.append(s)
        except ValueError:
            pass
steps.sort()
m = len(steps)
out = {"rows": n, "unique_cids": len(cids), "topology": topo, "imaginary": imag,
       "ion_status_pairs": {f"{a}|{b}": c for (a, b), c in ion.items()},
       "traj_positive": m, "traj_total": sum(steps), "traj_mean": sum(steps)/m,
       "traj_median": steps[m//2], "traj_max": steps[-1]}
print(json.dumps(out, indent=1, default=dict))
