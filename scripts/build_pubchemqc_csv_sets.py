#!/usr/bin/env python3
"""Build canonical PubChemQC noraneko CSV set files from the base CSV.

The base CSV is produced by extract_csv_tar_inchi_smiles.py. This script keeps
its full schema, writes the derived set CSVs with streaming filters, compresses
all requested outputs with xz, and inserts the compressed-file md5 into each
filename.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import lzma
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Iterable, TextIO

PREFIX = "PubChemQC_wb97xd_def2svp__wb97xd_def2svpd"
VERSION = "1.0.0"
REDOX_SUCCESS_BUCKETS = {"success", "energy_without_success_flag"}


def _open_text(path: Path) -> TextIO:
    if path.name.endswith(".xz"):
        return lzma.open(path, "rt", encoding="utf-8", newline="")
    return path.open("r", encoding="utf-8", newline="")


def _imag0(row: dict[str, str]) -> bool:
    try:
        return int(row.get("num_imaginary_frequencies", "")) == 0
    except ValueError:
        return False


def _cat_ok(row: dict[str, str]) -> bool:
    return row.get("cation_calculation_status", "") in REDOX_SUCCESS_BUCKETS


def _an_ok(row: dict[str, str]) -> bool:
    return row.get("anion_calculation_status", "") in REDOX_SUCCESS_BUCKETS


def _stem(set_name: str | None, version: str) -> str:
    if set_name:
        return f"{PREFIX}_{set_name}.{version}"
    return f"{PREFIX}.{version}"


def _md5_file(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _compress_with_md5(src_csv: Path, outdir: Path, stem: str, preset: str, replace: bool) -> Path:
    tmp_xz = outdir / f"{stem}.csv.xz.tmp"
    if tmp_xz.exists():
        if replace:
            tmp_xz.unlink()
        else:
            raise FileExistsError(f"temporary output exists: {tmp_xz}")

    cmd = ["xz", f"-T0", preset, "-c", str(src_csv)]
    print(f"[compress] {' '.join(cmd)}", file=sys.stderr)
    with tmp_xz.open("wb") as out:
        subprocess.run(cmd, check=True, stdout=out)

    md5 = _md5_file(tmp_xz)
    final = outdir / f"{stem}.{md5}.csv.xz"
    if final.exists():
        if replace:
            final.unlink()
        else:
            tmp_xz.unlink(missing_ok=True)
            raise FileExistsError(f"output exists: {final}")
    tmp_xz.replace(final)
    print(f"[compress] wrote {final.name}", file=sys.stderr)
    return final


def _remove_old_outputs(outdir: Path, stems: Iterable[str]) -> None:
    for stem in stems:
        for path in outdir.glob(f"{stem}.*.csv.xz"):
            print(f"[replace] removing old {path.name}", file=sys.stderr)
            path.unlink()


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Build base and derived PubChemQC CSV.xz set files with md5 filenames.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("base_csv", help="Uncompressed or .xz base TD-DFT-success CSV")
    parser.add_argument("--outdir", default="csvs", help="Output directory")
    parser.add_argument("--version", default=VERSION, help="Dataset version string")
    parser.add_argument("--xz-preset", default="-9", help="xz preset passed to xz, e.g. -6 or -9")
    parser.add_argument("--replace", action="store_true", help="Remove existing matching md5-named outputs first")
    parser.add_argument("--keep-derived-csv", action="store_true", help="Keep temporary uncompressed derived CSVs")
    parser.add_argument("--skip-base-compress", action="store_true", help="Do not compress/copy the input base CSV")
    args = parser.parse_args()

    base_csv = Path(args.base_csv).resolve()
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    if not base_csv.is_file():
        raise SystemExit(f"ERROR: base CSV not found: {base_csv}")

    required = [
        "num_imaginary_frequencies",
        "cation_calculation_status",
        "anion_calculation_status",
        "optimization_trajectory_steps",
    ]
    set_names = ["gs_td_min_set", "cation_set", "anion_set", "redox_set"]
    stems = [_stem(None, args.version)] + [_stem(name, args.version) for name in set_names]
    if args.replace:
        _remove_old_outputs(outdir, stems)

    derived_paths = {name: outdir / f"{_stem(name, args.version)}.csv" for name in set_names}
    for path in derived_paths.values():
        if path.exists() and not args.replace:
            raise FileExistsError(f"temporary derived CSV exists: {path}")

    counts = {"base": 0, **{name: 0 for name in set_names}}
    with _open_text(base_csv) as src:
        reader = csv.DictReader(src)
        if reader.fieldnames is None:
            raise SystemExit("ERROR: input CSV has no header")
        missing = [name for name in required if name not in reader.fieldnames]
        if missing:
            raise SystemExit(f"ERROR: missing required column(s): {missing}")

        files: dict[str, TextIO] = {}
        writers: dict[str, csv.DictWriter] = {}
        try:
            for name, path in derived_paths.items():
                fh = path.open("w", encoding="utf-8", newline="")
                files[name] = fh
                writer = csv.DictWriter(fh, fieldnames=reader.fieldnames)
                writer.writeheader()
                writers[name] = writer

            for row in reader:
                counts["base"] += 1
                imag0 = _imag0(row)
                cat_ok = _cat_ok(row)
                an_ok = _an_ok(row)
                if imag0:
                    writers["gs_td_min_set"].writerow(row)
                    counts["gs_td_min_set"] += 1
                    if cat_ok:
                        writers["cation_set"].writerow(row)
                        counts["cation_set"] += 1
                    if an_ok:
                        writers["anion_set"].writerow(row)
                        counts["anion_set"] += 1
                    if cat_ok and an_ok:
                        writers["redox_set"].writerow(row)
                        counts["redox_set"] += 1
        finally:
            for fh in files.values():
                fh.close()

    print("[counts]", file=sys.stderr)
    for name, count in counts.items():
        print(f"  {name:16s} {count:,}", file=sys.stderr)

    outputs: list[Path] = []
    if not args.skip_base_compress:
        if base_csv.name.endswith(".xz"):
            plain_base = outdir / f"{_stem(None, args.version)}.csv"
            print(f"[base] materializing {base_csv.name} -> {plain_base.name}", file=sys.stderr)
            with lzma.open(base_csv, "rb") as src, plain_base.open("wb") as dst:
                shutil.copyfileobj(src, dst, length=1024 * 1024)
            base_for_compress = plain_base
        else:
            base_for_compress = base_csv
        outputs.append(_compress_with_md5(base_for_compress, outdir, _stem(None, args.version), args.xz_preset, args.replace))

    for name, path in derived_paths.items():
        outputs.append(_compress_with_md5(path, outdir, _stem(name, args.version), args.xz_preset, args.replace))
        if not args.keep_derived_csv:
            path.unlink(missing_ok=True)

    print("[outputs]", file=sys.stderr)
    for output in outputs:
        print(f"  {output}", file=sys.stderr)


if __name__ == "__main__":
    main()
