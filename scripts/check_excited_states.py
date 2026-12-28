#!/usr/bin/env python3
"""Consistency checks of the TD-DFT excited states in the master CSV.

One sequential pass over the master CSV. For each molecule it checks that ten
singlet and ten triplet excitation energies are present, that they are
positive and in increasing order within each manifold, that the
wavelength columns agree with the energies (lambda = 1239.842 / E), and it
records S1, T1 and S1 - T1.

Usage:
    python3 check_excited_states.py <master.csv.xz> [--dump s1_t1.npz] > excited_checks.json

With --dump, S1 and T1 energies (eV) and a flag for zero imaginary
frequencies are saved for plotting (make_s1_figure.py).
"""
import csv
import json
import lzma
import sys

import numpy as np

N = 10
HC_EV_NM = 1239.842


def floats(row, fmt):
    out = []
    for n in range(1, N + 1):
        try:
            out.append(float(row[fmt.format(n)]))
        except (KeyError, ValueError):
            out.append(None)
    return out


def main():
    c = {"molecules": 0, "complete_10s_10t": 0, "nonpositive_energy": 0,
         "unordered_singlets": 0, "unordered_triplets": 0,
         "wavelength_mismatch": 0, "s1_below_t1": 0, "t1_below_0.5ev": 0}
    s1s, t1s, gaps, nomin = [], [], [], []
    with lzma.open(sys.argv[1], "rt", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            c["molecules"] += 1
            s = floats(row, "singlet_exc_energy_{}_ev")
            t = floats(row, "triplet_exc_energy_{}_ev")
            sw = floats(row, "singlet_wavelength_{}_nm")
            if None in s or None in t:
                continue
            c["complete_10s_10t"] += 1
            if min(s + t) <= 0:
                c["nonpositive_energy"] += 1
                continue
            c["unordered_singlets"] += any(b < a - 1e-6 for a, b in zip(s, s[1:]))
            c["unordered_triplets"] += any(b < a - 1e-6 for a, b in zip(t, t[1:]))
            if any(w is None or abs(w - HC_EV_NM / e) > 0.01 * w for w, e in zip(sw, s)):
                c["wavelength_mismatch"] += 1
            c["s1_below_t1"] += s[0] < t[0]
            c["t1_below_0.5ev"] += t[0] < 0.5
            s1s.append(s[0]); t1s.append(t[0]); gaps.append(s[0] - t[0])
            nomin.append(row["num_imaginary_frequencies"].strip() in ("0", "0.0"))
    q = lambda v, p: sorted(v)[int(p * (len(v) - 1))]
    for name, v in (("s1_ev", s1s), ("t1_ev", t1s), ("s1_minus_t1_ev", gaps)):
        c[name] = {p: round(q(v, x), 3) for p, x in (("p01", .01), ("median", .5), ("p99", .99))}
    # the same statistics for the molecules plotted by make_s1_figure.py
    c["no_imaginary_frequency"] = {"molecules": sum(nomin)}
    for name, v in (("s1_ev", s1s), ("t1_ev", t1s)):
        kept = [x for x, k in zip(v, nomin) if k]
        c["no_imaginary_frequency"][name] = {p: round(q(kept, x), 3) for p, x in (("p01", .01), ("median", .5), ("p99", .99))}
    if "--dump" in sys.argv:
        np.savez_compressed(sys.argv[sys.argv.index("--dump") + 1], s1=np.array(s1s, dtype=np.float32),
                            t1=np.array(t1s, dtype=np.float32), no_imag=np.array(nomin, dtype=bool))
    json.dump(c, sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    main()
