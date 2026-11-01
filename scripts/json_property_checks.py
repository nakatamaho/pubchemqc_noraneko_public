#!/usr/bin/env python3
"""Per-property availability in the per-molecule JSON records.

For every record in the JSON tar files, each property is classified as
present (key exists), finite (all values finite) and complete (expected
array length):

  vibfreqs, vibirs, vibramans  length 3N-6 (3N-5 for linear molecules) and equal
  hessian                      3N x 3N
  excited states               20 entries in etenergies, etsyms, etoscs
  trajectory                   at least one step with coordinates, energy, forces
  cation, anion                finite SCF energy

Usage:
    python3 json_property_checks.py <json_tars_dir> --workers 48 > json_property_checks.json
"""
import argparse
import glob
import json
import lzma
import math
import os
import sys
import tarfile
from collections import Counter
from multiprocessing import Pool

PROPS = ("vibfreqs", "vibirs", "vibramans", "hessian", "excited", "trajectory", "cation", "anion")


def finite(x):
    if isinstance(x, (int, float)):
        return math.isfinite(x)
    if isinstance(x, list):
        return all(finite(v) for v in x)
    return False


def check_record(rec):
    out = {}
    svp = rec.get("wB97X-D_def2-SVP", {}).get("neutral", {})
    svpd_block = rec.get("wB97X-D_def2-SVPD", {})
    svpd = svpd_block.get("neutral", {})
    n = len(svp.get("atomnos", []))
    nvib = {3 * n - 6, 3 * n - 5} if n > 2 else {3 * n - 5}
    lens = {}
    for k in ("vibfreqs", "vibirs", "vibramans"):
        v = svp.get(k)
        present = isinstance(v, list) and len(v) > 0
        fin = present and finite(v)
        lens[k] = len(v) if present else -1
        out[k] = (present, fin, fin and len(v) in nvib)
    if out["vibfreqs"][2]:
        for k in ("vibirs", "vibramans"):
            out[k] = (out[k][0], out[k][1], out[k][2] and lens[k] == lens["vibfreqs"])
    h = svp.get("hessian")
    present = isinstance(h, list) and len(h) > 0
    fin = present and finite(h)
    out["hessian"] = (present, fin, fin and len(h) == 3 * n and all(len(r) == 3 * n for r in h))
    e, sy, os_ = svpd.get("etenergies"), svpd.get("etsyms"), svpd.get("etoscs")
    present = isinstance(e, list) and len(e) > 0
    fin = present and finite(e) and isinstance(os_, list) and finite(os_)
    out["excited"] = (present, fin, fin and len(e) == 20 and isinstance(sy, list) and len(sy) == 20 and len(os_) == 20)
    traj = svp.get("trajectory", {})
    steps = [traj[k] for k in traj if str(k).isdigit()] if isinstance(traj, dict) else []
    present = len(steps) > 0
    fin = present and all(finite(s.get("atomic coordinates")) and finite(s.get("force"))
                          and math.isfinite(float(s.get("total energy"))) for s in steps)
    out["trajectory"] = (present, fin, fin)
    for ion in ("cation", "anion"):
        blk = svpd_block.get(ion)
        present = isinstance(blk, dict) and "scfenergies" in blk
        fin = present and finite(blk["scfenergies"])
        out[ion] = (present, fin, fin)
    return out


def process_tar(path):
    c = Counter()
    with tarfile.open(path, "r:") as tf:
        for m in tf:
            if not m.name.endswith(".gas.json.xz"):
                continue
            cid = m.name.rsplit("/", 1)[-1].split(".")[0]
            rec = json.loads(lzma.decompress(tf.extractfile(m).read()))[cid]
            c["records"] += 1
            for prop, (p, f, comp) in check_record(rec).items():
                c[f"{prop}.present"] += p
                c[f"{prop}.finite"] += f
                c[f"{prop}.complete"] += comp
    return c


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("json_tars_dir")
    ap.add_argument("--workers", type=int, default=48)
    args = ap.parse_args()
    tars = sorted(glob.glob(os.path.join(args.json_tars_dir, "Compound_*.tar")))
    total = Counter()
    with Pool(args.workers) as pool:
        for i, c in enumerate(pool.imap_unordered(process_tar, tars), 1):
            total.update(c)
            if i % 100 == 0:
                print(f"[{i}/{len(tars)}] records {total['records']}", file=sys.stderr, flush=True)
    json.dump(dict(sorted(total.items())), sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    main()
