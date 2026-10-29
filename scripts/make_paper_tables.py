#!/usr/bin/env python3
"""Build manuscript LaTeX tables with fixed per-table source CSVs.

This wrapper prevents a common mistake in the PubChemQC noraneko paper
workflow: not every table uses the same CSV.  The raw TD-DFT-success CSV keeps
both true minima and residual imaginary-frequency cases; the gs_td_min_set CSV
contains only the local-minimum subset used for topology, composition, and
application-screening tables.
"""

from __future__ import annotations

import argparse
import lzma
import os
import shutil
import subprocess
import sys
import tempfile
from collections.abc import Callable
from pathlib import Path
from typing import Any

import aggregate_csv_stats as agg


SCRIPT_DIR = Path(__file__).resolve().parent
CSV_DIR = SCRIPT_DIR / "csvs"
TABLES_DIR = SCRIPT_DIR / "tables"

BASE_CSV = CSV_DIR / (
    "PubChemQC_wb97xd_def2svp__wb97xd_def2svpd."
    "1.0.0.c51f37be660f81b2256b14f52f851c23.csv.xz"
)
GS_TD_MIN_CSV = CSV_DIR / (
    "PubChemQC_wb97xd_def2svp__wb97xd_def2svpd_gs_td_min_set."
    "1.0.0.1f34a5b642a41f43538c7f95c6351670.csv.xz"
)

EXPECTED_BASE_ROWS = 11_398_933
EXPECTED_GS_TD_MIN_ROWS = 11_297_779
# The wider neutral-only count cannot be inferred from the TD-success CSV.
# Supply it only after independently auditing the neutral calculation manifest.
DEFAULT_GS_COMPLETED = 0

Renderer = Callable[[dict[str, Any], int], tuple[str, str]]

TABLE_PLAN: tuple[tuple[str, str, Renderer], ...] = (
    ("completion", "base", agg.render_completion),
    ("imag", "base", agg.render_imag),
    ("success", "base", agg.render_success),
    ("trajectory_length", "base", agg.render_trajectory),
    ("topology", "gs_td_min", agg.render_topology),
    ("redox", "gs_td_min", agg.render_redox),
    ("elements", "gs_td_min", agg.render_elements),
    ("sf_tadf", "gs_td_min", agg.render_sf_tadf),
)


def _resolve_path(value: str | Path) -> Path:
    path = Path(value)
    if path.is_absolute():
        return path
    cwd_path = Path.cwd() / path
    if cwd_path.exists():
        return cwd_path.resolve()
    script_path = SCRIPT_DIR / path
    if script_path.exists():
        return script_path.resolve()
    return cwd_path.resolve()


def _materialize_csv_if_needed(path: Path, cache_dir: Path) -> Path:
    if not path.name.endswith(".xz"):
        return path

    cache_dir.mkdir(parents=True, exist_ok=True)
    target = cache_dir / path.name[:-3]
    if (
        target.exists()
        and target.stat().st_size > 0
        and target.stat().st_mtime >= path.stat().st_mtime
    ):
        print(f"[cache] using {target}", file=sys.stderr)
        return target

    tmp = target.with_name(f".{target.name}.{os.getpid()}.tmp")
    print(f"[cache] decompressing {path} -> {target}", file=sys.stderr)
    try:
        with tmp.open("wb") as out:
            try:
                subprocess.run(["xz", "-dc", str(path)], stdout=out, check=True)
            except FileNotFoundError:
                with lzma.open(path, "rb") as src:
                    shutil.copyfileobj(src, out, length=1024 * 1024)
        os.replace(tmp, target)
    except Exception:
        tmp.unlink(missing_ok=True)
        raise
    return target


def _aggregate_csv(label: str, csv_path: Path, cache_dir: Path, gs_completed: int) -> tuple[dict[str, Any], int]:
    work_csv = _materialize_csv_if_needed(csv_path, cache_dir)
    print(f"[aggregate] {label}: {work_csv}", file=sys.stderr)
    if agg._BACKEND == "polars":
        stats = agg._aggregate_polars(str(work_csv))
    else:
        stats = agg._aggregate_pandas(str(work_csv))
    stats["completion"] = {"gs_completed": gs_completed}
    total = int(stats["total_rows"])
    print(f"[aggregate] {label}: {total:,} rows", file=sys.stderr)
    return stats, total


def _check_total(label: str, actual: int, expected: int, enabled: bool) -> None:
    if not enabled:
        return
    if actual != expected:
        raise SystemExit(
            f"ERROR: {label} row count mismatch: got {actual:,}, expected {expected:,}"
        )


def _selected_tables(value: str) -> set[str]:
    names = {name for name, _, _ in TABLE_PLAN}
    if value == "all":
        return names
    selected = {item.strip() for item in value.split(",") if item.strip()}
    unknown = sorted(selected - names)
    if unknown:
        raise SystemExit(f"ERROR: unknown table name(s): {', '.join(unknown)}")
    return selected


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Build PubChemQC paper tables with fixed per-table CSV provenance.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--base-csv",
        default=str(BASE_CSV),
        help="TD-DFT-success CSV containing minima and residual imaginary-frequency cases",
    )
    parser.add_argument(
        "--gs-td-min-csv",
        default=str(GS_TD_MIN_CSV),
        help="TD-DFT-success + no-imaginary-frequency local-minimum CSV",
    )
    parser.add_argument("--tex-outdir", default=str(TABLES_DIR),
                        help="Directory to write tab_*.tex fragments")
    parser.add_argument(
        "--cache-dir",
        default=os.environ.get("PAPER_TABLES_CACHE_DIR", tempfile.gettempdir()),
        help="Directory for decompressed .csv.xz caches",
    )
    parser.add_argument("--tables", default="all",
                        help="Comma-separated table names, or all")
    parser.add_argument(
        "--gs-completed",
        type=int,
        default=DEFAULT_GS_COMPLETED,
        help="Independently verified optimization+frequency count; 0 omits the unverified neutral-only total",
    )
    parser.add_argument(
        "--skip-row-check",
        action="store_true",
        help="Do not enforce expected row counts for the two canonical CSVs",
    )
    args = parser.parse_args()

    selected = _selected_tables(args.tables)
    base_csv = _resolve_path(args.base_csv)
    gs_td_min_csv = _resolve_path(args.gs_td_min_csv)
    tex_outdir = _resolve_path(args.tex_outdir)
    cache_dir = _resolve_path(args.cache_dir)

    needs_base = any(source == "base" for name, source, _ in TABLE_PLAN if name in selected)
    needs_gs = any(source == "gs_td_min" for name, source, _ in TABLE_PLAN if name in selected)
    if needs_base and not base_csv.is_file():
        raise SystemExit(f"ERROR: base CSV not found: {base_csv}")
    if needs_gs and not gs_td_min_csv.is_file():
        raise SystemExit(f"ERROR: gs_td_min CSV not found: {gs_td_min_csv}")

    print("[sources]", file=sys.stderr)
    print(f"  base      : {base_csv}", file=sys.stderr)
    print(f"  gs_td_min : {gs_td_min_csv}", file=sys.stderr)
    print(f"  tex_outdir: {tex_outdir}", file=sys.stderr)

    aggregated: dict[str, tuple[dict[str, Any], int]] = {}
    if needs_base:
        aggregated["base"] = _aggregate_csv("base", base_csv, cache_dir, args.gs_completed)
        _check_total("base", aggregated["base"][1], EXPECTED_BASE_ROWS, not args.skip_row_check)
    if needs_gs:
        aggregated["gs_td_min"] = _aggregate_csv("gs_td_min", gs_td_min_csv, cache_dir, args.gs_completed)
        _check_total("gs_td_min", aggregated["gs_td_min"][1], EXPECTED_GS_TD_MIN_ROWS, not args.skip_row_check)

    agg._ensure_outdir(str(tex_outdir))
    for name, source, renderer in TABLE_PLAN:
        if name not in selected:
            continue
        stats, total = aggregated[source]
        _, tex = renderer(stats, total)
        agg._write_tex(str(tex_outdir), f"tab_{name}.tex", tex + "\n")
        print(f"[table] tab_{name}.tex <- {source} ({total:,} rows)", file=sys.stderr)


if __name__ == "__main__":
    main()
