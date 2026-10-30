#!/usr/bin/env python3
"""Build a small self-contained sample of release 1.0.0.

For the requested CIDs of one 25,000-CID block, the bundle holds the JSON
record, the MessagePack record, all raw files (Gaussian inputs, outputs and
formatted checkpoint files, and the CREST-selected starting geometry), the
JSON Schema and the reader scripts.

Usage:
    python3 build_sample_bundle.py <raw_block.tar.xz> <json_tars_dir> <msgpack_block_dir> \
        <outdir> --cids 962,348,... [--first N]
"""
import argparse
import glob
import os
import re
import shutil
import subprocess
import tarfile

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("raw_block")
    ap.add_argument("json_tars_dir")
    ap.add_argument("msgpack_dir")
    ap.add_argument("outdir")
    ap.add_argument("--cids", default="")
    ap.add_argument("--first", type=int, default=0, help="also take the first N complete molecules of the raw block")
    args = ap.parse_args()

    want = {c.zfill(12) for c in args.cids.split(",") if c}
    block = re.search(r"(Compound_\d+_\d+)", os.path.basename(args.raw_block)).group(1)
    os.makedirs(args.outdir, exist_ok=True)

    taken, firsts = set(), []
    proc = subprocess.Popen(["xz", "-dc", args.raw_block], stdout=subprocess.PIPE)
    with tarfile.open(fileobj=proc.stdout, mode="r|") as tf:
        for m in tf:
            parts = m.name.split("/")
            if len(parts) < 3 or not m.isfile() or parts[-1].startswith("."):
                continue
            cid = parts[-2]
            if cid not in want:
                if len(firsts) < args.first and cid not in firsts:
                    firsts.append(cid)
                if cid not in firsts:
                    if want <= taken and len(firsts) >= args.first:
                        break
                    continue
            dest = os.path.join(args.outdir, cid, "raw")
            os.makedirs(dest, exist_ok=True)
            with open(os.path.join(dest, parts[-1]), "wb") as fh:
                shutil.copyfileobj(tf.extractfile(m), fh)
            taken.add(cid)
    proc.kill()

    cids = sorted(taken)
    jtar = glob.glob(os.path.join(args.json_tars_dir, block + ".*.tar"))[0]
    with tarfile.open(jtar, "r:") as tf:
        for m in tf:
            cid = m.name.rsplit("/", 1)[-1].split(".")[0]
            if cid in taken:
                with open(os.path.join(args.outdir, cid, f"{cid}.gas.json.xz"), "wb") as fh:
                    shutil.copyfileobj(tf.extractfile(m), fh)
    for cid in cids:
        src = os.path.join(args.msgpack_dir, f"{cid}.gas.msgpack.xz")
        if os.path.exists(src):
            shutil.copy(src, os.path.join(args.outdir, cid))
    for f in ("read_record.py", "read_msgpack_record.py", "fchk_hyperpolarizability.py"):
        shutil.copy(os.path.join(HERE, f), args.outdir)
    shutil.copy(os.path.join(HERE, "..", "schema", "record.schema.json"), args.outdir)
    print(" ".join(c.lstrip("0") for c in cids))


if __name__ == "__main__":
    main()
