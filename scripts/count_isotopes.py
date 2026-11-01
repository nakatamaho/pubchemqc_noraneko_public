#!/usr/bin/env python3
"""Count isotope-labelled molecules (PubChem InChI with an /i layer) in the master CSV.

Reports the number of labelled rows, their topology_match_level labels, and
how many have the same isotope-free InChI as another CID in the dataset.

Usage:
    python3 count_isotopes.py <master.csv.xz> > isotope_counts.json
"""
import csv
import json
import lzma
import sys
from collections import Counter


def strip_isotope_layer(inchi):
    return "/".join(p for p in inchi.split("/") if not p.startswith("i"))


def main():
    labels, isotopic, plain = Counter(), [], set()
    with lzma.open(sys.argv[1], "rt", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            inchi = row["pubchem_inchi"]
            if "/i" in inchi:
                labels[row["topology_match_level"]] += 1
                isotopic.append(strip_isotope_layer(inchi))
            else:
                plain.add(inchi)
    json.dump({"isotope_labelled": len(isotopic),
               "labels": dict(labels),
               "same_isotope_free_inchi_as_other_cid": sum(i in plain for i in isotopic)},
              sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    main()
