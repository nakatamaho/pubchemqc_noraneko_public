#!/usr/bin/env python3
"""
Sample example molecules for each topology_match_level tier from the
PubChemQC CSV summary, with side-by-side identifier comparison.

Intended use: produce a small SI table that documents typical structure-change
modes (REARRANGED, COMPOSITION_CHANGED, SKELETON, TAUTOMER_RDKIT) so that
reviewers can see what the dataset actually contains in those tiers, rather
than being given only a percentage.

For each requested tier the script extracts up to N rows, prints a table to
stdout, and (optionally) writes:

  -- topology_examples.csv -- the raw extracted rows (full identifier columns)
     for downstream filtering or hand-curation
  -- topology_examples.tex -- a LaTeX longtable suitable for the SI

Diff rendering: where a tier shows non-trivial change between PubChem-side
and SVP-side identifiers, the script computes a simple character-level diff
on the SMILES strings (LCS-based, longest matching prefix/suffix removed)
and emits a short "diff hint" column to make the change readable at a glance.

Usage:
    python3 sample_topology_examples.py molecules_all.csv \
        --tiers REARRANGED,COMPOSITION_CHANGED,SKELETON,TAUTOMER_RDKIT \
        --per-tier 20 \
        --out-csv examples.csv \
        --out-tex examples.tex

By default samples uniformly within each tier (deterministic seed). Use
--seed 0 for non-deterministic.
"""

from __future__ import annotations

import argparse
import csv
import os
import random
import sys
from typing import Iterator

DEFAULT_TIERS = "REARRANGED,COMPOSITION_CHANGED,SKELETON,TAUTOMER_RDKIT"

# Columns we read and propagate to the example output. Read order is the
# extractor's CSV column order; we don't depend on positional indices, only
# on column names.
ID_COLUMNS = [
    "compound_id",
    "topology_match_level",
    "pubchem_molecular_formula",
    "svp_formula",
    "pubchem_smiles",
    "svp_canonical_smiles",
    "pubchem_inchi",
    "svp_inchi",
    "pubchem_inchikey",
    "svp_inchikey",
]


def _shorten_inchi(inchi: str, maxlen: int = 60) -> str:
    """Trim an InChI string for display while preserving the most informative
    layers. The standard 'InChI=1S/' prefix is kept, the formula layer is
    kept, and the rest is truncated with an ellipsis."""
    if not inchi or len(inchi) <= maxlen:
        return inchi
    return inchi[:maxlen - 1] + "\u2026"


def _diff_hint(a: str, b: str, maxlen: int = 40) -> str:
    """Emit a compact one-line description of the difference between two
    SMILES strings. Strategy: strip the common prefix and the common suffix,
    then return the changed substrings on each side. Not semantic -- this
    only points the reader at *where* the strings differ; SMILES strings
    have no canonical alignment so a true semantic diff would require
    parsing.

    Returns an empty string when the two strings are identical."""
    if a == b:
        return ""
    if not a or not b:
        return f"[empty side: {'pubchem' if not a else 'svp'}]"

    # common prefix
    pre = 0
    while pre < min(len(a), len(b)) and a[pre] == b[pre]:
        pre += 1
    # common suffix (do not overlap with the prefix region)
    suf = 0
    while (suf < min(len(a), len(b)) - pre and
           a[-1 - suf] == b[-1 - suf]):
        suf += 1

    a_mid = a[pre:len(a) - suf] or "(empty)"
    b_mid = b[pre:len(b) - suf] or "(empty)"
    if len(a_mid) > maxlen:
        a_mid = a_mid[:maxlen - 1] + "\u2026"
    if len(b_mid) > maxlen:
        b_mid = b_mid[:maxlen - 1] + "\u2026"
    return f"{a_mid}  ->  {b_mid}"


def stream_rows(csv_path: str) -> Iterator[dict[str, str]]:
    """Yield rows of the CSV as dicts keyed by header name.

    Streams the file with the standard csv module so that 17 GiB CSVs do
    not need to be loaded into memory; only one row is materialized at a time.
    """
    with open(csv_path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            yield row


def reservoir_sample_per_tier(
    csv_path: str,
    tiers: list[str],
    per_tier: int,
    seed: int,
) -> dict[str, list[dict[str, str]]]:
    """Single pass over the CSV; reservoir-sample up to per_tier rows for
    each requested tier value of topology_match_level.

    Reservoir sampling (Algorithm R, Vitter 1985): with a reservoir of size
    k and an unknown total population, after seeing the i-th item replace
    a random reservoir slot with probability k/i. Yields a uniform sample
    without needing to know the per-tier population size in advance.
    """
    rng = random.Random(seed) if seed is not None else random.Random()
    reservoirs: dict[str, list[dict[str, str]]] = {t: [] for t in tiers}
    seen: dict[str, int] = {t: 0 for t in tiers}
    tier_set = set(tiers)

    for row in stream_rows(csv_path):
        tier = row.get("topology_match_level", "")
        if tier not in tier_set:
            continue
        seen[tier] += 1
        i = seen[tier]
        slim = {k: row.get(k, "") for k in ID_COLUMNS}
        if i <= per_tier:
            reservoirs[tier].append(slim)
        else:
            j = rng.randint(0, i - 1)  # 0..i-1 inclusive
            if j < per_tier:
                reservoirs[tier][j] = slim

    print("[sample] population sizes encountered:", file=sys.stderr)
    for t in tiers:
        print(f"  {t:<25s}: {seen[t]:>10,} molecules"
              f"  -> sampled {len(reservoirs[t]):>3d}", file=sys.stderr)
    return reservoirs


def render_text(samples: dict[str, list[dict[str, str]]]) -> None:
    """Write a human-readable text table to stdout. Uses fixed-width
    formatting with truncated InChI strings so that reviewing the output in
    a terminal is feasible."""
    for tier, rows in samples.items():
        print(f"\n══ {tier}  (n = {len(rows)}) ══")
        for row in rows:
            cid = row["compound_id"]
            print(f"  CID {cid}")
            print(f"    pubchem  : {row['pubchem_molecular_formula']:<14s}  "
                  f"{row['pubchem_smiles']}")
            print(f"    svp      : {row['svp_formula']:<14s}  "
                  f"{row['svp_canonical_smiles']}")
            hint = _diff_hint(row["pubchem_smiles"],
                              row["svp_canonical_smiles"])
            if hint:
                print(f"    diff     : {hint}")
            print(f"    inchikey : {row['pubchem_inchikey']:<28s}  ->  "
                  f"{row['svp_inchikey']}")


def render_csv(samples: dict[str, list[dict[str, str]]], out_path: str) -> None:
    """Concatenate per-tier samples into a single CSV with the same identifier
    columns plus a 'diff_hint_smiles' column. Order: tier order, then
    ascending compound_id within tier."""
    with open(out_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(ID_COLUMNS + ["diff_hint_smiles"])
        for tier, rows in samples.items():
            rows_sorted = sorted(rows, key=lambda r: r["compound_id"])
            for row in rows_sorted:
                hint = _diff_hint(row["pubchem_smiles"],
                                  row["svp_canonical_smiles"])
                writer.writerow([row[c] for c in ID_COLUMNS] + [hint])
    print(f"[sample] wrote CSV: {out_path}", file=sys.stderr)


def render_tex(samples: dict[str, list[dict[str, str]]], out_path: str) -> None:
    """Write a longtable-format LaTeX SI fragment.

    The longtable spans pages because the per-tier sample count can be 20+,
    so we use longtable rather than table+tabular. SMILES strings can contain
    underscores and other LaTeX-active characters, so we wrap them in
    \\texttt and run a minimal escape pass.
    """
    def _tex_escape(s: str) -> str:
        # Inside \texttt we still need to escape backslash and a handful
        # of special characters, but not most punctuation.
        s = s.replace("\\", r"\textbackslash{}")
        s = s.replace("&", r"\&").replace("%", r"\%").replace("#", r"\#")
        s = s.replace("$", r"\$").replace("{", r"\{").replace("}", r"\}")
        s = s.replace("_", r"\_").replace("^", r"\^{}").replace("~", r"\~{}")
        return s

    lines: list[str] = []
    lines.append(r"% Auto-generated by sample_topology_examples.py.")
    lines.append(r"% Insert into the Supporting Information.")
    lines.append(r"\begin{longtable}{p{1.6cm}p{1.6cm}p{4.0cm}p{4.0cm}}")
    lines.append(r"\caption{Representative molecules sampled from "
                 r"non-trivial \texttt{topology\_match\_level} tiers. The "
                 r"PubChem-side SMILES is the input; the SVP-side SMILES "
                 r"is regenerated by Open~Babel from the \wbd/def2-SVP "
                 r"optimized geometry. CIDs are PubChem identifiers.}\\")
    lines.append(r"\label{tab:topology_examples}\\")
    lines.append(r"\toprule")
    lines.append(r"Tier & CID & PubChem SMILES & SVP SMILES \\")
    lines.append(r"\midrule")
    lines.append(r"\endfirsthead")
    lines.append(r"\toprule")
    lines.append(r"Tier & CID & PubChem SMILES & SVP SMILES \\")
    lines.append(r"\midrule")
    lines.append(r"\endhead")
    lines.append(r"\bottomrule")
    lines.append(r"\endfoot")

    for tier, rows in samples.items():
        rows_sorted = sorted(rows, key=lambda r: r["compound_id"])
        for i, row in enumerate(rows_sorted):
            tier_cell = _tex_escape(tier) if i == 0 else ""
            cid = _tex_escape(row["compound_id"])
            ps = _tex_escape(row["pubchem_smiles"])
            ss = _tex_escape(row["svp_canonical_smiles"])
            lines.append(
                f"{tier_cell} & \\texttt{{{cid}}} "
                f"& \\texttt{{{ps}}} & \\texttt{{{ss}}} \\\\"
            )
        lines.append(r"\midrule")
    # final \midrule before \bottomrule is harmless; longtable repeats
    # the foot rule which is what closes the table.
    lines.append(r"\end{longtable}")
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"[sample] wrote LaTeX: {out_path}", file=sys.stderr)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Sample topology_match_level examples from a PubChemQC CSV.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("csv_path", help="Path to molecules_all.csv")
    parser.add_argument(
        "--tiers",
        default=DEFAULT_TIERS,
        help="Comma-separated list of topology_match_level values to sample",
    )
    parser.add_argument(
        "--per-tier",
        type=int,
        default=20,
        help="Maximum number of example molecules to sample per tier",
    )
    parser.add_argument(
        "--out-csv",
        default=None,
        help="Optional path to write the sampled rows as CSV",
    )
    parser.add_argument(
        "--out-tex",
        default=None,
        help="Optional path to write a LaTeX longtable fragment for SI inclusion",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Random seed for reservoir sampling (use --seed=-1 for non-deterministic)",
    )
    args = parser.parse_args()

    if not os.path.isfile(args.csv_path):
        print(f"ERROR: CSV not found: {args.csv_path}", file=sys.stderr)
        sys.exit(1)

    tiers = [t.strip() for t in args.tiers.split(",") if t.strip()]
    seed = None if args.seed < 0 else args.seed

    samples = reservoir_sample_per_tier(
        args.csv_path, tiers, args.per_tier, seed
    )

    render_text(samples)
    if args.out_csv:
        render_csv(samples, args.out_csv)
    if args.out_tex:
        render_tex(samples, args.out_tex)


if __name__ == "__main__":
    main()
