#!/usr/bin/env python3
"""Upload the per-molecule JSON archive of release 1.0.0 to the Internet Archive.

The 25,000-CID block tars are bundled, without further compression (the
records inside are already XZ-compressed), into one tar per million CIDs, and
the bundles are added to the item that holds the CSV tables (created by
ia_upload_csv.sh). Each bundle is built, uploaded with its MD5 checked by the
server, recorded in <work_dir>/md5sums.txt and deleted before the next one, so
the working directory needs room for one bundle only (at most about 45 GB).
A failed upload (for example, when the server reports that it is overloaded)
is retried after a pause until it succeeds. Bundles already in the item are
skipped, and a bundle left in the working directory is reused, so the script
can be rerun after an interruption.

Requires the internetarchive package and credentials from `ia configure`.

Usage:
    python3 ia_upload_json.py <json_tars_dir> <work_dir> [--dry-run]
"""
import argparse
import glob
import hashlib
import os
import re
import subprocess
import sys
import time
from collections import defaultdict

IDENTIFIER = "pubchemqc-wb97xd_def2svpd_wb97xd_def2svp"
BLOCK = re.compile(r"Compound_(\d{12})_(\d{12})\.[0-9a-f]{32}\.tar$")


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 24), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("json_tars_dir")
    ap.add_argument("work_dir")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    bundles = defaultdict(list)
    for path in sorted(glob.glob(os.path.join(args.json_tars_dir, "Compound_*.tar"))):
        start = int(BLOCK.search(os.path.basename(path)).group(1))
        bundles[(start - 1) // 1_000_000].append(path)

    have = set()
    if not args.dry_run:
        import internetarchive as ia
        item = ia.get_item(IDENTIFIER)
        if not item.exists:
            sys.exit(f"{IDENTIFIER} does not exist; run ia_upload_csv.sh first")
        have = {f["name"] for f in item.files}
        os.makedirs(args.work_dir, exist_ok=True)
        # uploads can take hours to appear in the item's file list
        done = os.path.join(args.work_dir, "md5sums.txt")
        if os.path.exists(done):
            with open(done) as fh:
                have |= {line.split()[1] for line in fh if line.strip()}
    for b in sorted(bundles):
        members = bundles[b]
        name = f"Compound_{b * 1_000_000 + 1:012d}_{(b + 1) * 1_000_000:012d}.json.tar"
        size = sum(os.path.getsize(p) for p in members)
        if name in have:
            print(f"skip {name} (already uploaded)", flush=True)
            continue
        print(f"{name}: {len(members)} blocks, {size / 1e9:.1f} GB", flush=True)
        if args.dry_run:
            continue
        path = os.path.join(args.work_dir, name)
        if not os.path.exists(path):
            subprocess.run(["tar", "-cf", path + ".part", "-C", args.json_tars_dir]
                           + [os.path.basename(p) for p in members], check=True)
            os.rename(path + ".part", path)
        digest = md5(path)
        while True:
            try:
                responses = ia.upload(IDENTIFIER, {name: path}, verify=True,
                                      retries=60, retries_sleep=300, verbose=True)
                if responses and all(r.status_code == 200 for r in responses):
                    break
                print(f"upload of {name} failed; retrying in 15 min", flush=True)
            except Exception as exc:
                print(f"upload of {name} failed ({exc}); retrying in 15 min", flush=True)
            time.sleep(900)
        with open(os.path.join(args.work_dir, "md5sums.txt"), "a") as fh:
            fh.write(f"{digest}  {name}\n")
        os.remove(path)


if __name__ == "__main__":
    main()
