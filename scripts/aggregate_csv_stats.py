#!/usr/bin/env python3
r"""
Aggregate per-molecule CSV summary statistics for the PubChemQC wB97X-D paper.

Reads the CSV produced by extract_csv_tar.py and prints both human-readable
text tables and ready-to-paste LaTeX fragments covering:

  Tier 1 (must-have for the paper):
    A. topology_match_level distribution
    B. cation x anion success cross-tabulation
    C. imaginary-frequency mode-count distribution
    D. element occurrence counts (parsed from svp_formula or pubchem formula)

  Tier 2 (substantially strengthens the paper):
    E. DFT optimization step-count distribution from optimization_trajectory_steps
    F. CREST conformer count distribution    (n/a from CSV alone -- see notes)
    G. TD-DFT and overall failure mode breakdown via the calculation_success
       column

  Tier 3 (application-section ammunition):
    H. excited-state screening counts -- singlet fission and TADF candidate
       populations under several thresholds

  Plus:
    -- molecular weight distribution percentiles
    -- atom count distribution percentiles
    -- summary completion-tier counts that should appear in Table 1

Tier E uses the optimization_trajectory_steps column emitted by
extract_csv_tar_inchi_smiles.py. Tier F still requires CREST-stage output.

Output goes to stdout (text tables) and to a configurable directory of
.tex fragments suitable for \input{} from the manuscript.

The implementation uses polars in streaming mode (scan_csv + collect with
streaming engine) so that 11M-row CSVs are processed without holding the
whole table in memory. Falls back to pandas chunked reading if polars is
unavailable.
"""

from __future__ import annotations

import argparse
import os
import re
import sys
from collections import Counter
from typing import Any, Iterable

# ── Imports with graceful fallback ────────────────────────────────────────────
try:
    import polars as pl
    _BACKEND = "polars"
except ImportError:
    pl = None
    try:
        import pandas as pd
        _BACKEND = "pandas"
    except ImportError:
        sys.stderr.write("ERROR: requires polars or pandas. Install with:\n")
        sys.stderr.write("    pip install polars\n")
        sys.exit(1)


# ── Constants ─────────────────────────────────────────────────────────────────
TOPOLOGY_LABELS_ORDERED = [
    "STRICT",
    "TAUTOMER_INCHI",
    "TAUTOMER_RDKIT",
    "SKELETON",
    "REARRANGED",
    "COMPOSITION_CHANGED",
    "MISSING",
    "PARSE_ERROR",
]

# matches an element symbol followed by an optional integer count.
# Used to parse Hill-style molecular formulas like "C9H8O4" or "Si(no number)".
_ELEMENT_RE = re.compile(r"([A-Z][a-z]?)(\d*)")

# matches the success placeholder produced by error_row() in extract_csv_tar.py
_ERROR_PREFIX = "ERROR:"

# Redox single-point rows can carry this historical placeholder when
# an energy exists but the upstream success flag is absent.
REDOX_SUCCESS_BUCKETS = {"success", "energy_without_success_flag"}


# ── Helpers ───────────────────────────────────────────────────────────────────
def _percentage(numerator: int, denominator: int) -> str:
    if denominator == 0:
        return "n/a"
    return f"{100.0 * numerator / denominator:.2f}%"


def _percentage_tex(numerator: int, denominator: int) -> str:
    """LaTeX-safe percentage rendering: '%' must be escaped as '\\%'."""
    if denominator == 0:
        return "n/a"
    return f"{100.0 * numerator / denominator:.2f}\\%"


def _format_int(n: int) -> str:
    return f"{n:,}"


def _ensure_outdir(path: str) -> None:
    if path and not os.path.isdir(path):
        os.makedirs(path, exist_ok=True)


def _write_tex(outdir: str | None, name: str, body: str) -> None:
    if not outdir:
        return
    target = os.path.join(outdir, name)
    with open(target, "w", encoding="utf-8") as fh:
        fh.write(body)
    print(f"  -> wrote {target}", file=sys.stderr)


def _imag_zero_expr() -> Any:
    return (pl.col("num_imaginary_frequencies").cast(pl.Int64, strict=False) == 0).fill_null(False)


def _redox_success_expr(column: str) -> Any:
    return pl.col(column).is_in(list(REDOX_SUCCESS_BUCKETS)).fill_null(False)



# ── Polars-based aggregation ──────────────────────────────────────────────────
def _aggregate_polars(csv_path: str) -> dict[str, Any]:
    """Single-pass-friendly aggregation using polars lazy frame."""
    lf = pl.scan_csv(csv_path, infer_schema_length=10_000, low_memory=True)

    # Total row count (this is cheap on lazy frames in polars 1.x).
    total_rows = lf.select(pl.len()).collect(engine="streaming").item()

    # ── A. Topology distribution ──────────────────────────────────────────────
    topology_counts = (
        lf.group_by("topology_match_level")
        .agg(pl.len().alias("count"))
        .collect(engine="streaming")
        .to_dict(as_series=False)
    )

    # ── B. Cation x Anion cross-tabulation ────────────────────────────────────
    redox_cross = (
        lf.select(["cation_calculation_status", "anion_calculation_status"])
        .group_by(["cation_calculation_status", "anion_calculation_status"])
        .agg(pl.len().alias("count"))
        .collect(engine="streaming")
        .to_dict(as_series=False)
    )

    # ── B2. gs_td_min_set cation/anion counts ─────────────────────────────────
    # The manuscript gs_td_min_set is TD-DFT successful plus no imaginary
    # frequencies. Cation/anion/redox_set counts are evaluated within it.
    imag0 = _imag_zero_expr()
    cat_ok = _redox_success_expr("cation_calculation_status")
    an_ok = _redox_success_expr("anion_calculation_status")

    redox_success_cross = (
        lf.filter(imag0)
        .select(["cation_calculation_status", "anion_calculation_status"])
        .group_by(["cation_calculation_status", "anion_calculation_status"])
        .agg(pl.len().alias("count"))
        .collect(engine="streaming")
        .to_dict(as_series=False)
    )

    set_counts = (
        lf.select([
            pl.len().alias("td_successful"),
            imag0.sum().alias("gs_td_min_set"),
            (imag0 & cat_ok).sum().alias("cation_set"),
            (imag0 & an_ok).sum().alias("anion_set"),
            (imag0 & cat_ok & an_ok).sum().alias("redox_set"),
        ])
        .collect(engine="streaming")
        .to_dict(as_series=False)
    )
    set_counts = {k: int(v[0]) for k, v in set_counts.items()}

    # ── C. Imaginary frequency mode count distribution ────────────────────────
    # The CSV stores num_imaginary_frequencies as text ("0", "1", ..., "")
    # because some rows are error rows. We bin into 0, 1, 2-plus, missing.
    imag_dist = (
        lf.select(
            pl.when(pl.col("num_imaginary_frequencies").is_null() |
                    (pl.col("num_imaginary_frequencies").cast(pl.Utf8) == ""))
              .then(pl.lit("missing"))
              .when(pl.col("num_imaginary_frequencies").cast(pl.Int64, strict=False) == 0)
              .then(pl.lit("0"))
              .when(pl.col("num_imaginary_frequencies").cast(pl.Int64, strict=False) == 1)
              .then(pl.lit("1"))
              .when(pl.col("num_imaginary_frequencies").cast(pl.Int64, strict=False) >= 2)
              .then(pl.lit("2+"))
              .otherwise(pl.lit("missing"))
              .alias("imag_bin")
        )
        .group_by("imag_bin")
        .agg(pl.len().alias("count"))
        .collect(engine="streaming")
        .to_dict(as_series=False)
    )

    # ── D. Element occurrence counts ──────────────────────────────────────────
    # Parse formulas in Python because the regex split is awkward in pure SQL/polars.
    # We count molecules containing each element (one increment per molecule, not
    # per atom-of-element). Stream the formula column in batches.
    element_mol_count: Counter[str] = Counter()
    formula_col = (
        lf.select(
            pl.when(pl.col("svp_formula").is_null() |
                    (pl.col("svp_formula").cast(pl.Utf8) == ""))
              .then(pl.col("pubchem_molecular_formula"))
              .otherwise(pl.col("svp_formula"))
              .alias("formula")
        )
        .collect(engine="streaming")
        .get_column("formula")
        .to_list()
    )
    for formula in formula_col:
        if not formula:
            continue
        seen: set[str] = set()
        for symbol, _count in _ELEMENT_RE.findall(str(formula)):
            if symbol:
                seen.add(symbol)
        for symbol in seen:
            element_mol_count[symbol] += 1

    # ── G. Calculation success / failure breakdown ────────────────────────────
    success_dist = (
        lf.select("calculation_success")
        .group_by("calculation_success")
        .agg(pl.len().alias("count"))
        .collect(engine="streaming")
        .to_dict(as_series=False)
    )

    # ── E. Optimization trajectory step-count distribution ───────────────────
    trajectory_dist = None
    if "optimization_trajectory_steps" in lf.collect_schema().names():
        trajectory_dist = (
            lf.select(
                pl.col("optimization_trajectory_steps")
                .cast(pl.Int64, strict=False)
                .alias("steps")
            )
            .filter(pl.col("steps").is_not_null() & (pl.col("steps") > 0))
            .group_by("steps")
            .agg(pl.len().alias("count"))
            .collect(engine="streaming")
            .to_dict(as_series=False)
        )

    # ── H. Excited-state thresholds for SF and TADF screening ─────────────────
    # SF: E(S1) >= 2 * E(T1)
    # TADF: small dE_ST = E(S1) - E(T1)
    sf_tadf = (
        lf.select(
            [
                pl.col("singlet_exc_energy_1_ev").cast(pl.Float64, strict=False).alias("s1"),
                pl.col("triplet_exc_energy_1_ev").cast(pl.Float64, strict=False).alias("t1"),
            ]
        )
        .filter(pl.col("s1").is_not_null() & pl.col("t1").is_not_null())
        .with_columns(
            [
                (pl.col("s1") - pl.col("t1")).alias("dE_ST"),
                (pl.col("s1") - 2.0 * pl.col("t1")).alias("sf_margin"),
            ]
        )
        .select(
            [
                pl.len().alias("n_with_s1_and_t1"),
                (pl.col("sf_margin") >= 0.0).sum().alias("n_sf_thermo"),
                (pl.col("sf_margin") >= 0.1).sum().alias("n_sf_with_margin_100meV"),
                (pl.col("dE_ST").abs() <= 0.05).sum().alias("n_tadf_50meV"),
                (pl.col("dE_ST").abs() <= 0.1).sum().alias("n_tadf_100meV"),
                (pl.col("dE_ST").abs() <= 0.2).sum().alias("n_tadf_200meV"),
                pl.col("dE_ST").mean().alias("dE_ST_mean"),
                pl.col("dE_ST").median().alias("dE_ST_median"),
                pl.col("s1").mean().alias("s1_mean"),
                pl.col("t1").mean().alias("t1_mean"),
            ]
        )
        .collect(engine="streaming")
        .to_dict(as_series=False)
    )

    # ── Molecular weight and atom count distribution ──────────────────────────
    mw_atom = (
        lf.select(
            [
                pl.col("molecular_weight").cast(pl.Float64, strict=False).alias("mw"),
                pl.col("natom").cast(pl.Int64, strict=False).alias("natom"),
                pl.col("heavy_atom_count").cast(pl.Int64, strict=False).alias("heavy"),
            ]
        )
        .select(
            [
                pl.col("mw").mean().alias("mw_mean"),
                pl.col("mw").median().alias("mw_median"),
                pl.col("mw").quantile(0.10).alias("mw_p10"),
                pl.col("mw").quantile(0.90).alias("mw_p90"),
                pl.col("mw").quantile(0.99).alias("mw_p99"),
                pl.col("mw").max().alias("mw_max"),
                pl.col("natom").mean().alias("natom_mean"),
                pl.col("natom").median().alias("natom_median"),
                pl.col("natom").quantile(0.90).alias("natom_p90"),
                pl.col("natom").quantile(0.99).alias("natom_p99"),
                pl.col("natom").max().alias("natom_max"),
                pl.col("heavy").mean().alias("heavy_mean"),
                pl.col("heavy").median().alias("heavy_median"),
                pl.col("heavy").max().alias("heavy_max"),
            ]
        )
        .collect(engine="streaming")
        .to_dict(as_series=False)
    )

    return {
        "total_rows": total_rows,
        "topology": topology_counts,
        "redox": redox_cross,
        "redox_success": redox_success_cross,
        "sets": set_counts,
        "imag": imag_dist,
        "elements": dict(element_mol_count),
        "success": success_dist,
        "trajectory": trajectory_dist,
        "sf_tadf": sf_tadf,
        "mw_atom": mw_atom,
    }


# ── Pandas fallback (chunked) ─────────────────────────────────────────────────
def _aggregate_pandas(csv_path: str, chunksize: int = 500_000) -> dict[str, Any]:
    """Streaming aggregation via pandas read_csv chunked."""
    topology_counter: Counter[str] = Counter()
    redox_counter: Counter[tuple[str, str]] = Counter()
    redox_success_counter: Counter[tuple[str, str]] = Counter()
    set_counter: Counter[str] = Counter()
    imag_counter: Counter[str] = Counter()
    element_counter: Counter[str] = Counter()
    success_counter: Counter[str] = Counter()
    trajectory_counter: Counter[int] = Counter()
    total_rows = 0

    n_with_s1_t1 = 0
    n_sf_thermo = 0
    n_sf_margin = 0
    n_tadf_50 = 0
    n_tadf_100 = 0
    n_tadf_200 = 0
    sum_dE_ST = 0.0
    sum_s1 = 0.0
    sum_t1 = 0.0

    mw_values: list[float] = []
    natom_values: list[int] = []
    heavy_values: list[int] = []

    for chunk in pd.read_csv(csv_path, chunksize=chunksize, dtype=str, na_filter=False):
        total_rows += len(chunk)
        topology_counter.update(chunk["topology_match_level"].fillna("").tolist())
        cation_status = chunk["cation_calculation_status"].fillna("")
        anion_status = chunk["anion_calculation_status"].fillna("")
        for c, a in zip(cation_status, anion_status):
            redox_counter[(c, a)] += 1

        n_imag = pd.to_numeric(chunk["num_imaginary_frequencies"], errors="coerce")
        imag0_mask = n_imag == 0
        cat_ok_mask = cation_status.isin(REDOX_SUCCESS_BUCKETS)
        an_ok_mask = anion_status.isin(REDOX_SUCCESS_BUCKETS)
        set_counter["td_successful"] += len(chunk)
        set_counter["gs_td_min_set"] += int(imag0_mask.sum())
        set_counter["cation_set"] += int((imag0_mask & cat_ok_mask).sum())
        set_counter["anion_set"] += int((imag0_mask & an_ok_mask).sum())
        set_counter["redox_set"] += int((imag0_mask & cat_ok_mask & an_ok_mask).sum())
        for c, a in zip(cation_status[imag0_mask], anion_status[imag0_mask]):
            redox_success_counter[(c, a)] += 1

        for v in chunk["num_imaginary_frequencies"].fillna(""):
            try:
                k = int(v)
                if k == 0:
                    imag_counter["0"] += 1
                elif k == 1:
                    imag_counter["1"] += 1
                else:
                    imag_counter["2+"] += 1
            except ValueError:
                imag_counter["missing"] += 1

        # element parsing
        formulas = chunk["svp_formula"].fillna("")
        for i, formula in enumerate(formulas):
            if not formula:
                formula = chunk["pubchem_molecular_formula"].iloc[i] or ""
            if not formula:
                continue
            seen: set[str] = set()
            for symbol, _ in _ELEMENT_RE.findall(str(formula)):
                if symbol:
                    seen.add(symbol)
            for symbol in seen:
                element_counter[symbol] += 1

        success_counter.update(chunk["calculation_success"].fillna("").tolist())

        if "optimization_trajectory_steps" in chunk.columns:
            steps = pd.to_numeric(chunk["optimization_trajectory_steps"], errors="coerce")
            for value in steps.dropna().astype(int):
                if value > 0:
                    trajectory_counter[int(value)] += 1

        # excited-state aggregation
        s1 = pd.to_numeric(chunk["singlet_exc_energy_1_ev"], errors="coerce")
        t1 = pd.to_numeric(chunk["triplet_exc_energy_1_ev"], errors="coerce")
        mask = s1.notna() & t1.notna()
        if mask.any():
            s1m = s1[mask]
            t1m = t1[mask]
            dst = s1m - t1m
            sf = s1m - 2 * t1m
            n_with_s1_t1 += int(mask.sum())
            n_sf_thermo += int((sf >= 0).sum())
            n_sf_margin += int((sf >= 0.1).sum())
            n_tadf_50 += int((dst.abs() <= 0.05).sum())
            n_tadf_100 += int((dst.abs() <= 0.10).sum())
            n_tadf_200 += int((dst.abs() <= 0.20).sum())
            sum_dE_ST += float(dst.sum())
            sum_s1 += float(s1m.sum())
            sum_t1 += float(t1m.sum())

        # mw / natom
        mw_values.extend(pd.to_numeric(chunk["molecular_weight"], errors="coerce").dropna().tolist())
        natom_values.extend(pd.to_numeric(chunk["natom"], errors="coerce").dropna().astype(int).tolist())
        heavy_values.extend(pd.to_numeric(chunk["heavy_atom_count"], errors="coerce").dropna().astype(int).tolist())

    import statistics as _stats
    sf_tadf = {
        "n_with_s1_and_t1": [n_with_s1_t1],
        "n_sf_thermo": [n_sf_thermo],
        "n_sf_with_margin_100meV": [n_sf_margin],
        "n_tadf_50meV": [n_tadf_50],
        "n_tadf_100meV": [n_tadf_100],
        "n_tadf_200meV": [n_tadf_200],
        "dE_ST_mean": [sum_dE_ST / n_with_s1_t1 if n_with_s1_t1 else None],
        "dE_ST_median": [None],  # exact median requires sorted data
        "s1_mean": [sum_s1 / n_with_s1_t1 if n_with_s1_t1 else None],
        "t1_mean": [sum_t1 / n_with_s1_t1 if n_with_s1_t1 else None],
    }
    mw_atom = {
        "mw_mean":     [_stats.mean(mw_values) if mw_values else None],
        "mw_median":   [_stats.median(mw_values) if mw_values else None],
        "mw_p10":      [_stats.quantiles(mw_values, n=10)[0] if len(mw_values) >= 10 else None],
        "mw_p90":      [_stats.quantiles(mw_values, n=10)[8] if len(mw_values) >= 10 else None],
        "mw_p99":      [_stats.quantiles(mw_values, n=100)[98] if len(mw_values) >= 100 else None],
        "mw_max":      [max(mw_values) if mw_values else None],
        "natom_mean":  [_stats.mean(natom_values) if natom_values else None],
        "natom_median":[_stats.median(natom_values) if natom_values else None],
        "natom_p90":   [_stats.quantiles(natom_values, n=10)[8] if len(natom_values) >= 10 else None],
        "natom_p99":   [_stats.quantiles(natom_values, n=100)[98] if len(natom_values) >= 100 else None],
        "natom_max":   [max(natom_values) if natom_values else None],
        "heavy_mean":  [_stats.mean(heavy_values) if heavy_values else None],
        "heavy_median":[_stats.median(heavy_values) if heavy_values else None],
        "heavy_max":   [max(heavy_values) if heavy_values else None],
    }
    topology = {
        "topology_match_level": list(topology_counter.keys()),
        "count": list(topology_counter.values()),
    }
    redox = {
        "cation_calculation_status": [k[0] for k in redox_counter.keys()],
        "anion_calculation_status":  [k[1] for k in redox_counter.keys()],
        "count": list(redox_counter.values()),
    }
    redox_success = {
        "cation_calculation_status": [k[0] for k in redox_success_counter.keys()],
        "anion_calculation_status":  [k[1] for k in redox_success_counter.keys()],
        "count": list(redox_success_counter.values()),
    }
    imag = {
        "imag_bin": list(imag_counter.keys()),
        "count": list(imag_counter.values()),
    }
    success = {
        "calculation_success": list(success_counter.keys()),
        "count": list(success_counter.values()),
    }
    trajectory = None
    if trajectory_counter:
        trajectory = {
            "steps": list(trajectory_counter.keys()),
            "count": list(trajectory_counter.values()),
        }
    return {
        "total_rows": total_rows,
        "topology": topology,
        "redox": redox,
        "redox_success": redox_success,
        "sets": dict(set_counter),
        "imag": imag,
        "elements": dict(element_counter),
        "trajectory": trajectory,
        "success": success,
        "sf_tadf": sf_tadf,
        "mw_atom": mw_atom,
    }


# ── Table 1: completion tiers ────────────────────────────────────────────────
def render_completion(stats: dict[str, Any], total: int) -> tuple[str, str]:
    completion = stats.get("completion") or {}
    gs_completed = int(completion.get("gs_completed") or 0)
    imag_counts = dict(zip(stats["imag"]["imag_bin"], stats["imag"]["count"]))
    has_imag = int(imag_counts.get("1", 0)) + int(imag_counts.get("2+", 0))
    missing_imag = int(imag_counts.get("missing", 0))

    sets = stats.get("sets") or {}
    td_success = int(sets.get("td_successful") or total)
    gs_td_min_set = int(sets.get("gs_td_min_set") or imag_counts.get("0", 0))
    cation_set = int(sets.get("cation_set") or 0)
    anion_set = int(sets.get("anion_set") or 0)
    redox_set = int(sets.get("redox_set") or 0)

    text_lines = ["── Table 1 completion and set definitions ──"]
    if gs_completed:
        text_lines.append(
            f"  wB97X-D/def2-SVP optimization + freq completed (gs_set): "
            f"{_format_int(gs_completed):>14s}  ground state"
        )
        text_lines.append(
            f"  + TD-DFT successful (gs_td_set)                : "
            f"{_format_int(td_success):>14s}  ({_percentage(td_success, gs_completed)} of gs_set)"
        )
        text_lines.append(
            f"  + no imaginary frequencies (gs_td_min_set)     : "
            f"{_format_int(gs_td_min_set):>14s}  ({_percentage(gs_td_min_set, gs_completed)} of gs_set; "
            f"{_percentage(gs_td_min_set, td_success)} of gs_td_set)"
        )
    else:
        text_lines.append(f"  + TD-DFT successful (gs_td_set)                : {_format_int(td_success):>14s}")
        text_lines.append(
            f"  + no imaginary frequencies (gs_td_min_set)     : "
            f"{_format_int(gs_td_min_set):>14s}  ({_percentage(gs_td_min_set, td_success)} of gs_td_set)"
        )
    text_lines.append(
        f"  gs_td_min_set + cation success (cation_set)    : "
        f"{_format_int(cation_set):>14s}  ({_percentage(cation_set, gs_td_min_set)} of the gs_td_min_set)"
    )
    text_lines.append(
        f"  gs_td_min_set + anion success (anion_set)      : "
        f"{_format_int(anion_set):>14s}  ({_percentage(anion_set, gs_td_min_set)} of the gs_td_min_set)"
    )
    text_lines.append(
        f"  gs_td_min_set + cation + anion (redox_set)     : "
        f"{_format_int(redox_set):>14s}  ({_percentage(redox_set, gs_td_min_set)} of the gs_td_min_set)"
    )
    text_lines.append(
        f"  dropped before gs_td_min_set (imag/missing freq) : "
        f"{_format_int(has_imag + missing_imag):>14s}  ({_percentage(has_imag + missing_imag, td_success)} of gs_td_set)"
    )

    tex = [
        r"% completion tiers and set definitions -- generated by aggregate_csv_stats.py",
        r"\begin{table}[htbp]",
        r"\caption{Sequential completion counts and derived set definitions for the PubChemQC noraneko workflow. "
        r"The \texttt{gs\_set} is defined by completed \wbd/def2-SVP optimization and frequency calculation, "
        r"\texttt{gs\_td\_set} adds successful TD-DFT, and \texttt{gs\_td\_min\_set} further requires no imaginary harmonic "
        r"vibrational modes. The cation and anion sets add the corresponding "
        r"charged-state success criterion; the \texttt{redox\_set} requires both cation and anion success.}",
        r"\label{tab:completion_tiers}",
        r"\centering",
        r"\small",
        r"\begin{tabular}{lrr}",
        r"\toprule",
        r"Criterion & Molecules & Fraction \\",
        r"\midrule",
    ]
    if gs_completed:
        tex.extend([
            rf"\wbd/def2-SVP optimization + frequency completed (\texttt{{gs\_set}}) & {_format_int(gs_completed)} & ground state \\",
            rf"+ TD-DFT successful (\texttt{{gs\_td\_set}}) & {_format_int(td_success)} & {_percentage_tex(td_success, gs_completed)} of \texttt{{gs\_set}} \\",
            f"+ no imaginary frequencies (\\texttt{{gs\\_td\\_min\\_set}}) & {_format_int(gs_td_min_set)} & "
            rf"{_percentage_tex(gs_td_min_set, gs_completed)} of \texttt{{gs\_set}}; {_percentage_tex(gs_td_min_set, td_success)} of \texttt{{gs\_td\_set}} \\",
        ])
    else:
        tex.extend([
            rf"+ TD-DFT successful (\texttt{{gs\_td\_set}}) & {_format_int(td_success)} & -- \\",
            f"+ no imaginary frequencies (\\texttt{{gs\\_td\\_min\\_set}}) & {_format_int(gs_td_min_set)} & "
            rf"{_percentage_tex(gs_td_min_set, td_success)} of \texttt{{gs\_td\_set}} \\",
        ])
    tex.extend([
        f"+ cation success (\\texttt{{cation\\_set}}) & {_format_int(cation_set)} & {_percentage_tex(cation_set, gs_td_min_set)} of \\texttt{{gs\\_td\\_min\\_set}} \\\\",
        f"+ anion success (\\texttt{{anion\\_set}}) & {_format_int(anion_set)} & {_percentage_tex(anion_set, gs_td_min_set)} of \\texttt{{gs\\_td\\_min\\_set}} \\\\",
        f"+ cation and anion success (\\texttt{{redox\\_set}}) & {_format_int(redox_set)} & {_percentage_tex(redox_set, gs_td_min_set)} of \\texttt{{gs\\_td\\_min\\_set}} \\\\",
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{table}",
    ])
    return "\n".join(text_lines), "\n".join(tex)


# ── Section A: Topology distribution ──────────────────────────────────────────
def render_topology(stats: dict[str, Any], total: int) -> tuple[str, str]:
    counts = dict(zip(stats["topology"]["topology_match_level"], stats["topology"]["count"]))
    rows = []
    text_lines = ["── (A) topology_match_level distribution ──"]
    text_lines.append(f"  {'Label':<25s}  {'Count':>14s}  {'Percent':>9s}")
    text_lines.append(f"  {'-'*25}  {'-'*14}  {'-'*9}")
    accounted = 0
    for label in TOPOLOGY_LABELS_ORDERED:
        n = counts.get(label, 0)
        accounted += n
        text_lines.append(f"  {label:<25s}  {_format_int(n):>14s}  {_percentage(n, total):>9s}")
        rows.append((label, n))
    other = total - accounted
    if other > 0:
        text_lines.append(f"  {'(other / unrecognized)':<25s}  {_format_int(other):>14s}  {_percentage(other, total):>9s}")
        rows.append(("(other)", other))
    text_lines.append(f"  {'TOTAL':<25s}  {_format_int(total):>14s}  {_percentage(total, total):>9s}")

    tex = ["% topology_match_level distribution -- generated by aggregate_csv_stats.py",
           r"\begin{table}[htbp]",
           rf"\caption{{Distribution of \texttt{{topology\_match\_level}} across the "
           rf"{_format_int(total)} molecules in the selected set. "
           r"Labels are ordered from strictest equivalence (top) to most divergent "
           r"(bottom); see Section~\ref{sec:dataformat} for definitions.}",
           r"\label{tab:topology_distribution}",
           r"\centering",
           r"\small",
           r"\begin{tabular}{lrr}",
           r"\toprule",
           r"\texttt{topology\_match\_level} & Molecules & Percent \\",
           r"\midrule"]
    for label, n in rows:
        tex_label = label.replace("_", r"\_")
        tex.append(f"\\texttt{{{tex_label}}} & {_format_int(n)} & {_percentage_tex(n, total)} \\\\")
    tex.append(r"\midrule")
    tex.append(f"Total & {_format_int(total)} & 100.00\\% \\\\")
    tex.append(r"\bottomrule")
    tex.append(r"\end{tabular}")
    tex.append(r"\end{table}")
    return "\n".join(text_lines), "\n".join(tex)


# ── Section B: Cation x Anion cross tabulation ────────────────────────────────
def render_redox(stats: dict[str, Any], total: int) -> tuple[str, str]:
    redox_stats = stats.get("redox_success") or stats["redox"]
    cats = redox_stats["cation_calculation_status"]
    ans = redox_stats["anion_calculation_status"]
    cnts = redox_stats["count"]
    cell: dict[tuple[str, str], int] = {}
    for c, a, n in zip(cats, ans, cnts):
        cell[(c or "(absent)", a or "(absent)")] = n

    sets = stats.get("sets") or {}
    gs_td_min_set = int(sets.get("gs_td_min_set") or sum(cell.values()) or total)
    cation_set = int(sets.get("cation_set") or 0)
    anion_set = int(sets.get("anion_set") or 0)
    redox_set = int(sets.get("redox_set") or 0)

    cation_keys = sorted({k[0] for k in cell.keys()})
    anion_keys = sorted({k[1] for k in cell.keys()})

    text_lines = ["── (B) cation x anion success cross-tabulation within the gs_td_min_set ──"]
    header = "  cation \\ anion".ljust(35) + "".join(f"{a:>14s}" for a in anion_keys) + f"{'row total':>14s}"
    text_lines.append(header)
    for c in cation_keys:
        row_total = sum(cell.get((c, a), 0) for a in anion_keys)
        line = f"  {c:<33s}" + "".join(f"{_format_int(cell.get((c, a), 0)):>14s}" for a in anion_keys)
        line += f"{_format_int(row_total):>14s}"
        text_lines.append(line)
    col_totals = [sum(cell.get((c, a), 0) for c in cation_keys) for a in anion_keys]
    text_lines.append("  " + "col total".ljust(33) + "".join(f"{_format_int(t):>14s}" for t in col_totals)
                      + f"{_format_int(sum(col_totals)):>14s}")

    success_buckets = REDOX_SUCCESS_BUCKETS
    both = sum(n for (c, a), n in cell.items() if c in success_buckets and a in success_buckets)
    cat_only = sum(n for (c, a), n in cell.items() if c in success_buckets and a not in success_buckets)
    an_only = sum(n for (c, a), n in cell.items() if c not in success_buckets and a in success_buckets)
    neither = gs_td_min_set - both - cat_only - an_only

    text_lines.append("")
    text_lines.append("  set definitions:")
    text_lines.append(f"    gs_td_min_set         : {_format_int(gs_td_min_set):>14s}  (TD-DFT + no imag freq)")
    text_lines.append(f"    cation set        : {_format_int(cation_set):>14s}  ({_percentage(cation_set, gs_td_min_set)} of the gs_td_min_set)")
    text_lines.append(f"    anion set         : {_format_int(anion_set):>14s}  ({_percentage(anion_set, gs_td_min_set)} of the gs_td_min_set)")
    text_lines.append(f"    redox_set            : {_format_int(redox_set):>14s}  ({_percentage(redox_set, gs_td_min_set)} of the gs_td_min_set)")
    text_lines.append("")
    text_lines.append("  collapsed within the gs_td_min_set:")
    text_lines.append(f"    cation success only  : {_format_int(cat_only):>14s}  ({_percentage(cat_only, gs_td_min_set)})")
    text_lines.append(f"    anion  success only  : {_format_int(an_only):>14s}  ({_percentage(an_only, gs_td_min_set)})")
    text_lines.append(f"    redox_set            : {_format_int(both):>14s}  ({_percentage(both, gs_td_min_set)})")
    text_lines.append(f"    neither redox success: {_format_int(neither):>14s}  ({_percentage(neither, gs_td_min_set)})")

    tex = [
        r"% cation x anion success cross-tab within the gs_td_min_set -- generated by aggregate_csv_stats.py",
        r"\begin{table}[htbp]",
        r"\caption{Cation versus anion success outcomes within the \texttt{gs\_td\_min\_set}. The \texttt{gs\_td\_min\_set} contains molecules with "
        r"completed \wbd/def2-SVP optimization and frequency calculation, successful TD-DFT, and no imaginary frequencies. "
        r"The \texttt{redox\_set} is the intersection with both cation and anion success.}",
        r"\label{tab:redox_cross}",
        r"\centering",
        r"\small",
        r"\begin{tabular}{lrrr}",
        r"\toprule",
        r" & anion success & anion failure & row total \\",
        r"\midrule",
        rf"cation success & {_format_int(both)} & {_format_int(cat_only)} & {_format_int(both + cat_only)} \\",
        rf"cation failure & {_format_int(an_only)} & {_format_int(neither)} & {_format_int(an_only + neither)} \\",
        r"\midrule",
        rf"column total & {_format_int(both + an_only)} & {_format_int(cat_only + neither)} & {_format_int(gs_td_min_set)} \\",
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{table}",
    ]
    return "\n".join(text_lines), "\n".join(tex)


# ── Section C: Imaginary frequency distribution ───────────────────────────────
def render_imag(stats: dict[str, Any], total: int) -> tuple[str, str]:
    counts = dict(zip(stats["imag"]["imag_bin"], stats["imag"]["count"]))
    bins = ["0", "1", "2+", "missing"]

    text_lines = ["── (C) imaginary-mode count distribution ──"]
    for b in bins:
        n = counts.get(b, 0)
        text_lines.append(f"  imag = {b:<8s}  {_format_int(n):>14s}  ({_percentage(n, total)})")

    tex = [
        r"% imaginary-mode count distribution -- generated by aggregate_csv_stats.py",
        r"\begin{table}[htbp]",
        r"\caption{Number of imaginary harmonic vibrational modes after the final "
        r"\wbd/def2-SVP geometry optimization. Molecules with one or more imaginary "
        r"modes were re-optimized; the residual non-zero rows below correspond to "
        r"cases where re-optimization did not reach a true minimum within available "
        r"resources.}",
        r"\label{tab:imag_distribution}",
        r"\centering",
        r"\small",
        r"\begin{tabular}{lrr}",
        r"\toprule",
        r"Imaginary modes & Molecules & Percent \\",
        r"\midrule",
    ]
    label_map = {"0": "0 (true minimum)", "1": "1", "2+": "$\\ge 2$", "missing": "missing / error row"}
    for b in bins:
        n = counts.get(b, 0)
        tex.append(f"{label_map[b]} & {_format_int(n)} & {_percentage_tex(n, total)} \\\\")
    tex.append(r"\bottomrule")
    tex.append(r"\end{tabular}")
    tex.append(r"\end{table}")
    return "\n".join(text_lines), "\n".join(tex)


# ── Section D: Element occurrence ─────────────────────────────────────────────
# Hill-system Z-order tweak so the LaTeX table is in conventional CHNOPS order at top
_PERIODIC_Z = {
    "H":1,"He":2,"Li":3,"Be":4,"B":5,"C":6,"N":7,"O":8,"F":9,"Ne":10,
    "Na":11,"Mg":12,"Al":13,"Si":14,"P":15,"S":16,"Cl":17,"Ar":18,
    "K":19,"Ca":20,"Sc":21,"Ti":22,"V":23,"Cr":24,"Mn":25,"Fe":26,
    "Co":27,"Ni":28,"Cu":29,"Zn":30,"Ga":31,"Ge":32,"As":33,"Se":34,
    "Br":35,"Kr":36,"Rb":37,"Sr":38,"Y":39,"Zr":40,"Nb":41,"Mo":42,
    "Tc":43,"Ru":44,"Rh":45,"Pd":46,"Ag":47,"Cd":48,"In":49,"Sn":50,
    "Sb":51,"Te":52,"I":53,"Xe":54,"Cs":55,"Ba":56,"La":57,
    # rare-earths and heavy metals omitted from PubChemQC chemical space typically
    "Hf":72,"Ta":73,"W":74,"Re":75,"Os":76,"Ir":77,"Pt":78,"Au":79,"Hg":80,
    "Tl":81,"Pb":82,"Bi":83,
}


def render_elements(stats: dict[str, Any], total: int) -> tuple[str, str]:
    elements = stats["elements"]
    sorted_elements = sorted(
        elements.items(),
        key=lambda kv: (_PERIODIC_Z.get(kv[0], 999), kv[0]),
    )

    text_lines = [f"── (D) element occurrence (per-molecule containment, n={len(elements)} elements) ──"]
    text_lines.append(f"  {'Z':>3s}  {'Sym':<3s}  {'Molecules':>14s}  {'Percent':>9s}")
    for sym, n in sorted_elements:
        z = _PERIODIC_Z.get(sym, "?")
        text_lines.append(f"  {str(z):>3s}  {sym:<3s}  {_format_int(n):>14s}  {_percentage(n, total):>9s}")

    tex = [
        r"% element occurrence -- generated by aggregate_csv_stats.py",
        r"\begin{table}[htbp]",
        rf"\caption{{Number of molecules in the selected set containing each element "
        rf"(N={_format_int(total)}). "
        r"One increment per molecule containing the element (regardless of how many "
        r"atoms of that element appear). \PCNumElements{} elements are represented overall.}",
        r"\label{tab:element_distribution}",
        r"\centering",
        r"\small",
        r"\begin{tabular}{rlrr}",
        r"\toprule",
        r"$Z$ & Symbol & Molecules & Percent \\",
        r"\midrule",
    ]
    for sym, n in sorted_elements:
        z = _PERIODIC_Z.get(sym, "?")
        tex.append(f"{z} & {sym} & {_format_int(n)} & {_percentage_tex(n, total)} \\\\")
    tex.append(r"\bottomrule")
    tex.append(r"\end{tabular}")
    tex.append(r"\end{table}")
    return "\n".join(text_lines), "\n".join(tex)


# ── Section G: calculation_success summary ────────────────────────────────────
def render_success(stats: dict[str, Any], total: int) -> tuple[str, str]:
    counts = dict(zip(stats["success"]["calculation_success"], stats["success"]["count"]))

    # Normalize: extractor may emit 'True'/'False' (Python bool repr), 'true'/'false',
    # '1'/'0', or boolean-cast columns; consolidate before bucketing.
    success_truthy = {"true", "True", "TRUE", "1", "yes", "Yes"}
    success_falsy  = {"false", "False", "FALSE", "0", "no", "No"}
    success_n = sum(n for k, n in counts.items() if str(k) in success_truthy)
    failure_n = sum(n for k, n in counts.items() if str(k) in success_falsy)
    error_keys = [k for k in counts if isinstance(k, str) and k.startswith(_ERROR_PREFIX)]
    error_n = sum(counts[k] for k in error_keys)
    other = total - success_n - failure_n - error_n

    text_lines = ["── (G) calculation_success summary ──"]
    text_lines.append(f"  true                 : {_format_int(success_n):>14s}  ({_percentage(success_n, total)})")
    text_lines.append(f"  false                : {_format_int(failure_n):>14s}  ({_percentage(failure_n, total)})")
    text_lines.append(f"  ERROR:* (extractor)  : {_format_int(error_n):>14s}  ({_percentage(error_n, total)})")
    text_lines.append(f"  empty / other        : {_format_int(other):>14s}  ({_percentage(other, total)})")

    if error_keys:
        text_lines.append("")
        text_lines.append("  ERROR breakdown (top entries):")
        for k in sorted(error_keys, key=lambda x: counts[x], reverse=True)[:15]:
            text_lines.append(f"    {k}: {_format_int(counts[k])}")

    tex = [
        r"% calculation_success summary -- generated by aggregate_csv_stats.py",
        r"%(this is a sanity check rather than a paper table; insert if needed)",
    ]
    return "\n".join(text_lines), "\n".join(tex)


# ── Section H: Singlet fission and TADF screening counts ──────────────────────
def render_sf_tadf(stats: dict[str, Any], total: int) -> tuple[str, str]:
    s = stats["sf_tadf"]
    n_es = s["n_with_s1_and_t1"][0]

    def _val(key: str) -> int:
        return int(s[key][0]) if s[key][0] is not None else 0

    text_lines = ["── (H) excited-state screening counts ──"]
    text_lines.append(f"  molecules with both S1 and T1 available     : {_format_int(n_es):>14s}")
    text_lines.append(f"  E(S1) >= 2 E(T1)               (SF thermo)  : {_format_int(_val('n_sf_thermo')):>14s}  ({_percentage(_val('n_sf_thermo'), n_es)})")
    text_lines.append(f"  E(S1) >= 2 E(T1) + 0.1 eV      (SF margin)  : {_format_int(_val('n_sf_with_margin_100meV')):>14s}  ({_percentage(_val('n_sf_with_margin_100meV'), n_es)})")
    text_lines.append(f"  |dE_ST| <= 0.05 eV             (TADF tight) : {_format_int(_val('n_tadf_50meV')):>14s}  ({_percentage(_val('n_tadf_50meV'), n_es)})")
    text_lines.append(f"  |dE_ST| <= 0.10 eV             (TADF)       : {_format_int(_val('n_tadf_100meV')):>14s}  ({_percentage(_val('n_tadf_100meV'), n_es)})")
    text_lines.append(f"  |dE_ST| <= 0.20 eV             (TADF loose) : {_format_int(_val('n_tadf_200meV')):>14s}  ({_percentage(_val('n_tadf_200meV'), n_es)})")
    text_lines.append("")
    text_lines.append(f"  mean S1 (eV)        : {s['s1_mean'][0]}")
    text_lines.append(f"  mean T1 (eV)        : {s['t1_mean'][0]}")
    text_lines.append(f"  mean dE_ST (eV)     : {s['dE_ST_mean'][0]}")
    if s.get("dE_ST_median", [None])[0] is not None:
        text_lines.append(f"  median dE_ST (eV)   : {s['dE_ST_median'][0]}")

    tex = [
        r"% SF/TADF screening counts -- generated by aggregate_csv_stats.py",
        r"\begin{table}[htbp]",
        r"\caption{Counts of singlet-fission (SF) and thermally-activated-delayed-"
        r"fluorescence (TADF) candidate molecules under standard thresholds, "
        r"computed from \wbd/def2-SVP(D) TD-DFT excitation energies. "
        rf"Denominator is the {_format_int(total)} molecules in the selected set.}}",
        r"\label{tab:sf_tadf_counts}",
        r"\centering",
        r"\small",
        r"\begin{tabular}{lrr}",
        r"\toprule",
        r"Criterion & Molecules & Percent \\",
        r"\midrule",
        f"$E(\\mathrm{{S}}_1) \\ge 2 E(\\mathrm{{T}}_1)$ (SF, thermodynamic) & "
        f"{_format_int(_val('n_sf_thermo'))} & {_percentage_tex(_val('n_sf_thermo'), n_es)} \\\\",
        f"$E(\\mathrm{{S}}_1) \\ge 2 E(\\mathrm{{T}}_1) + 0.1$~eV (SF, with margin) & "
        f"{_format_int(_val('n_sf_with_margin_100meV'))} & {_percentage_tex(_val('n_sf_with_margin_100meV'), n_es)} \\\\",
        f"$|\\Delta E_{{\\mathrm{{ST}}}}| \\le 0.05$~eV (TADF, tight) & "
        f"{_format_int(_val('n_tadf_50meV'))} & {_percentage_tex(_val('n_tadf_50meV'), n_es)} \\\\",
        f"$|\\Delta E_{{\\mathrm{{ST}}}}| \\le 0.10$~eV (TADF) & "
        f"{_format_int(_val('n_tadf_100meV'))} & {_percentage_tex(_val('n_tadf_100meV'), n_es)} \\\\",
        f"$|\\Delta E_{{\\mathrm{{ST}}}}| \\le 0.20$~eV (TADF, loose) & "
        f"{_format_int(_val('n_tadf_200meV'))} & {_percentage_tex(_val('n_tadf_200meV'), n_es)} \\\\",
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{table}",
    ]
    return "\n".join(text_lines), "\n".join(tex)



# ── Section E: Optimization trajectory step-count distribution ────────────────
def render_trajectory(stats: dict[str, Any], total: int) -> tuple[str, str]:
    trajectory = stats.get("trajectory")
    if not trajectory:
        return (
            "── (E) optimization trajectory step-count distribution ──\n"
            "  optimization_trajectory_steps column not present; skipped.",
            "",
        )

    step_counts = {
        int(step): int(count)
        for step, count in zip(trajectory.get("steps", []), trajectory.get("count", []))
        if step is not None and int(step) > 0
    }
    bins = [
        ("1--5", lambda k: 1 <= k <= 5),
        ("6--10", lambda k: 6 <= k <= 10),
        ("11--20", lambda k: 11 <= k <= 20),
        ("21--40", lambda k: 21 <= k <= 40),
        ("41--80", lambda k: 41 <= k <= 80),
        ("81--160", lambda k: 81 <= k <= 160),
        ("$>$160", lambda k: k > 160),
    ]
    bin_counts = [(label, sum(c for k, c in step_counts.items() if pred(k)))
                  for label, pred in bins]
    available = sum(step_counts.values())
    unavailable = max(total - available, 0)

    def _percentile(q: float) -> int | None:
        if available == 0:
            return None
        threshold = q * available
        running = 0
        for step in sorted(step_counts):
            running += step_counts[step]
            if running >= threshold:
                return step
        return max(step_counts) if step_counts else None

    p50 = _percentile(0.50)
    p90 = _percentile(0.90)
    p99 = _percentile(0.99)
    pmax = max(step_counts) if step_counts else None

    text_lines = ["── (E) optimization trajectory step-count distribution ──"]
    for label, count in bin_counts:
        text_lines.append(
            f"  steps = {label:<8s}  {_format_int(count):>14s}  ({_percentage(count, total)})"
        )
    if unavailable:
        text_lines.append(
            f"  not available / unreadable  {_format_int(unavailable):>14s}  ({_percentage(unavailable, total)})"
        )
    text_lines.append(f"  total                  {_format_int(total):>14s}  (100.00%)")

    tex = [
        r"% optimization trajectory step-count distribution -- generated by aggregate_csv_stats.py",
        r"\begin{table}[htbp]",
        r"\caption{Distribution of \wbd/def2-SVP optimization trajectory step counts per molecule, computed across the "
        f"{_format_int(total)} molecules with completed ground-state and TD-DFT calculations. "
        r"Rows where the trajectory step count could not be read from the source JSON are reported explicitly. "
        r"The trajectory begins at the CREST-derived initial geometry; each readable step contributes one geometry--energy--force triple to the dataset's "
        r"$\sim\PCConformers$ DFT structure records.}",
        r"\label{tab:trajectory_length}",
        r"\centering",
        r"\small",
        r"\begin{tabular}{lrr}",
        r"\toprule",
        r"Steps per molecule & Molecules & Percent \\",
        r"\midrule",
    ]
    for label, count in bin_counts:
        tex.append(f"{label} & {_format_int(count)} & {_percentage_tex(count, total)} " + r"\\")
    if unavailable:
        tex.append(
            f"not available / unreadable & {_format_int(unavailable)} & {_percentage_tex(unavailable, total)} " + r"\\")
    tex.extend([
        r"\midrule",
        f"Total & {_format_int(total)} & 100.00\\% " + r"\\",
        r"\midrule",
        f"median & \\multicolumn{{2}}{{r}}{{{p50}}} " + r"\\",
        f"90th percentile & \\multicolumn{{2}}{{r}}{{{p90}}} " + r"\\",
        f"99th percentile & \\multicolumn{{2}}{{r}}{{{p99}}} " + r"\\",
        f"maximum & \\multicolumn{{2}}{{r}}{{{pmax}}} " + r"\\",
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{table}",
    ])
    return "\n".join(text_lines), "\n".join(tex)

# ── Misc: MW and atom-count percentiles ───────────────────────────────────────
def render_mw_atom(stats: dict[str, Any]) -> str:
    m = stats["mw_atom"]
    lines = ["── molecular-weight and atom-count percentiles ──"]
    lines.append("  molecular_weight (Da):")
    lines.append(f"    mean   = {m['mw_mean'][0]}")
    lines.append(f"    median = {m['mw_median'][0]}")
    if "mw_p10" in m: lines.append(f"    p10    = {m['mw_p10'][0]}")
    if "mw_p90" in m: lines.append(f"    p90    = {m['mw_p90'][0]}")
    if "mw_p99" in m: lines.append(f"    p99    = {m['mw_p99'][0]}")
    lines.append(f"    max    = {m['mw_max'][0]}")
    lines.append("  natom (total atoms incl. H):")
    lines.append(f"    mean   = {m['natom_mean'][0]}")
    lines.append(f"    median = {m['natom_median'][0]}")
    if "natom_p90" in m: lines.append(f"    p90    = {m['natom_p90'][0]}")
    if "natom_p99" in m: lines.append(f"    p99    = {m['natom_p99'][0]}")
    lines.append(f"    max    = {m['natom_max'][0]}")
    lines.append("  heavy_atom_count:")
    lines.append(f"    mean   = {m['heavy_mean'][0]}")
    lines.append(f"    median = {m['heavy_median'][0]}")
    lines.append(f"    max    = {m['heavy_max'][0]}")
    return "\n".join(lines)


# ── Main ──────────────────────────────────────────────────────────────────────
def main() -> None:
    parser = argparse.ArgumentParser(
        description="Aggregate per-molecule CSV statistics for the PubChemQC paper.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("csv_path", help="Path to CSV produced by extract_csv_tar.py")
    parser.add_argument(
        "--tex-outdir",
        default=None,
        help="Optional directory to write LaTeX-fragment .tex files (one per table)",
    )
    parser.add_argument(
        "--gs-completed",
        type=int,
        default=0,
        help="Independently verified optimization+frequency count; 0 omits the unverified neutral-only denominator",
    )
    parser.add_argument(
        "--chunksize",
        type=int,
        default=500_000,
        help="Pandas chunksize (only used when polars is unavailable)",
    )
    args = parser.parse_args()

    if not os.path.isfile(args.csv_path):
        print(f"ERROR: CSV not found: {args.csv_path}", file=sys.stderr)
        sys.exit(1)

    print(f"[main] backend         : {_BACKEND}", file=sys.stderr)
    print(f"[main] csv_path        : {args.csv_path}", file=sys.stderr)
    print(f"[main] csv size        : {os.path.getsize(args.csv_path) / 1024**3:.2f} GiB", file=sys.stderr)
    if args.tex_outdir:
        _ensure_outdir(args.tex_outdir)
        print(f"[main] tex_outdir      : {args.tex_outdir}", file=sys.stderr)

    if _BACKEND == "polars":
        stats = _aggregate_polars(args.csv_path)
    else:
        stats = _aggregate_pandas(args.csv_path, chunksize=args.chunksize)

    stats["completion"] = {"gs_completed": args.gs_completed}

    total = stats["total_rows"]
    print(f"[main] total rows      : {_format_int(total)}", file=sys.stderr)
    print("", file=sys.stderr)

    sections = [
        ("completion", render_completion(stats, total)),
        ("topology",   render_topology(stats, total)),
        ("redox",      render_redox(stats, total)),
        ("imag",      render_imag(stats, total)),
        ("elements",  render_elements(stats, total)),
        ("success",   render_success(stats, total)),
        ("sf_tadf",   render_sf_tadf(stats, total)),
        ("trajectory_length", render_trajectory(stats, total)),
    ]

    for name, (text, tex) in sections:
        print(text)
        print()
        if tex.strip():
            _write_tex(args.tex_outdir, f"tab_{name}.tex", tex + "\n")

    print(render_mw_atom(stats))
    print()

    print("── notes ──", file=sys.stderr)
    print("(E) optimization-step distribution uses optimization_trajectory_steps when present.", file=sys.stderr)
    print("(F) CREST conformer-count distribution requires the CREST stage output;", file=sys.stderr)
    print("    not present in the current CSV.", file=sys.stderr)


if __name__ == "__main__":
    main()
