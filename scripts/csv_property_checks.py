#!/usr/bin/env python3
"""Per-property availability and related checks on the master CSV (one pass).

Reports, for the master CSV:
  - excited states: rows with 10 singlet and 10 triplet energies present and
    finite, rows with any zero and any negative excitation energy;
  - vibrations: rows with a readable imaginary-frequency count, the lowest
    frequency of rows with imaginary modes in bins;
  - ions: rows with finite cation/anion energies, IE and EA, and the largest
    deviation of IE and EA from the energy differences in the same row;
  - isotopes: rows whose PubChem isomeric SMILES carries isotope labels, and
    how many of them have the same isotope-free PubChem InChI as another CID;
  - the rows that need the RDKit tautomer comparison (labels other than
    STRICT and TAUTOMER_INCHI), written to a file for a re-run.

Usage:
    python3 csv_property_checks.py <master.csv.xz> <rdkit_rows.tsv> > csv_property_checks.json
"""
import csv
import json
import lzma
import math
import re
import sys
from collections import Counter

ISOTOPE_SMILES = re.compile(r"\[\d+[A-Z]")


def fval(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def strip_isotope_layer(inchi):
    return "/".join(p for p in inchi.split("/") if not p.startswith("i"))


def main():
    c = Counter()
    low_bins = Counter()
    ie_dev = ea_dev = 0.0
    isotopic, inchis = [], set()
    with lzma.open(sys.argv[1], "rt", encoding="utf-8", newline="") as fh, \
            open(sys.argv[2], "w", newline="") as out:
        w = csv.writer(out, delimiter="\t")
        for row in csv.DictReader(fh):
            c["rows"] += 1
            s = [fval(row[f"singlet_exc_energy_{n}_ev"]) for n in range(1, 11)]
            t = [fval(row[f"triplet_exc_energy_{n}_ev"]) for n in range(1, 11)]
            if None not in s and None not in t:
                c["exc_10s10t_finite"] += 1
            vals = [v for v in s + t if v is not None]
            c["exc_any_zero"] += any(v == 0.0 for v in vals)
            c["exc_any_negative"] += any(v < 0.0 for v in vals)
            nimag = row["num_imaginary_frequencies"].strip()
            if nimag == "":
                c["imag_count_missing"] += 1
                c["imag_missing_lowest_freq_present"] += fval(row["lowest_vib_frequency_cm-1"]) is not None
            elif int(float(nimag)) > 0:
                low = fval(row["lowest_vib_frequency_cm-1"])
                if low is not None:
                    for lim in (-1000, -500, -100, -50, -10, 0):
                        if low < lim:
                            low_bins[f"<{lim}"] += 1
                            break
                    else:
                        low_bins["0"] += 1
            e0 = fval(row["total_energy_hartree"])
            ec, ea_ = fval(row["cation_total_energy_hartree"]), fval(row["anion_total_energy_hartree"])
            ie, ea = fval(row["ionization_potential_hartree"]), fval(row["electron_affinity_hartree"])
            c["cation_energy_finite"] += ec is not None
            c["anion_energy_finite"] += ea_ is not None
            c["ie_finite"] += ie is not None
            c["ea_finite"] += ea is not None
            c["ie_and_ea_finite"] += ie is not None and ea is not None
            if None not in (e0, ec, ie):
                ie_dev = max(ie_dev, abs(ie - (ec - e0)))
            if None not in (e0, ea_, ea):
                ea_dev = max(ea_dev, abs(ea - (e0 - ea_)))
            inchi = row["pubchem_inchi"]
            inchis.add(inchi)
            if ISOTOPE_SMILES.search(row["pubchem_smiles"]):
                isotopic.append(strip_isotope_layer(inchi))
            if row["topology_match_level"] not in ("STRICT", "TAUTOMER_INCHI"):
                w.writerow([row["compound_id"], row["topology_match_level"], row["pubchem_inchikey"],
                            row["svp_inchikey"], row["pubchem_smiles"], row["svp_canonical_smiles"]])
    c["isotope_labelled"] = len(isotopic)
    c["isotope_labelled_same_parent_inchi_as_other_cid"] = sum(1 for i in isotopic if i in inchis)
    out = dict(c)
    out["lowest_freq_bins_of_rows_with_imaginary_modes"] = dict(low_bins)
    out["max_abs_ie_minus_energy_difference_hartree"] = ie_dev
    out["max_abs_ea_minus_energy_difference_hartree"] = ea_dev
    json.dump(out, sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    main()
