#!/usr/bin/env python3
"""Re-evaluate the RDKit tautomer tier of topology_match_level.

The extraction labelled a row TAUTOMER_RDKIT when the RDKit canonical
tautomers (TautomerEnumerator.Canonicalize, default settings) of the PubChem
SMILES and the regenerated SMILES were identical; the RDKit version used then
was not recorded. This script repeats that comparison with the installed RDKit
for the rows that reached the tier (labels other than STRICT and
TAUTOMER_INCHI, written by csv_property_checks.py) and counts, per released
label, how many rows the installed version places in the tier.

Input columns (tab-separated, no header): CID, label, PubChem InChIKey,
regenerated InChIKey, PubChem SMILES, regenerated SMILES.

Usage:
    python3 rerun_rdkit_tier.py rdkit_rows.tsv --workers 32 > rdkit_tier_rerun.json
"""
import argparse
import csv
import json
import sys
from collections import Counter
from multiprocessing import Pool

import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")
_ENUM = None


def canonical(smiles):
    global _ENUM
    if _ENUM is None:
        _ENUM = rdMolStandardize.TautomerEnumerator()
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None
        canon = _ENUM.Canonicalize(mol)
        return None if canon is None else Chem.MolToSmiles(canon)
    except Exception:
        return None


def classify(row):
    label, p, s = row[1], row[4], row[5]
    cp, cs = canonical(p), canonical(s)
    if cp is None or cs is None:
        return label, "failed"
    return label, "match" if cp == cs else "differ"


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("rows")
    ap.add_argument("--workers", type=int, default=32)
    args = ap.parse_args()
    with open(args.rows, newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    counts = Counter()
    with Pool(args.workers) as pool:
        for i, (label, result) in enumerate(pool.imap_unordered(classify, rows, chunksize=200), 1):
            counts[f"{label}.{result}"] += 1
            if i % 50000 == 0:
                print(f"[{i}/{len(rows)}]", file=sys.stderr, flush=True)
    json.dump({"rdkit": rdkit.__version__, "rows": len(rows), "counts": dict(sorted(counts.items()))},
              sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    main()
