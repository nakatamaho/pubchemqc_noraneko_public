#!/usr/bin/env python3
"""Compare final geometries with the PubChemQC PM6 (version 2.0.0) S0 geometries.

25,000-CID blocks of the present dataset are taken in random order until the
requested number of molecules has been read. For each block, the PM6 neutral
singlet (state 'S0') records of the same CIDs are fetched from the PostgreSQL
database of the PM6 release (table pm6opt, primary key (cid, state), JSON in
column data). Pairs are kept only when the PubChem InChI recorded in the two
datasets is identical, and the heavy-atom RMSD is computed directly and
against the mirrored PM6 geometry, as in compare_b3lyp2017_geometries.py.

Usage:
    python3 compare_pm6_geometries.py <json_tars_dir> --target 1000000 --seed 2 \
        --host 172.17.0.1 --password ... --done-log done.txt >> pairs.tsv

Output columns: cid, heavy_atoms, status, rmsd_heavy_angstrom,
rmsd_heavy_mirrored_angstrom, pubchem_isomeric_smiles
status: ok | inchi_differs | no_pm6_s0 | element_mismatch | no_graph_match | error
Requires: numpy, rdkit, pg8000.
"""
import argparse
import glob
import json
import lzma
import os
import random
import sys
import tarfile
from multiprocessing import Pool

import numpy as np
import pg8000.native as pg

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_b3lyp2017_geometries import rmsd_pair  # noqa: E402

QUERY = """select cid, data->'pubchem'->>'InChI',
                  data->'pubchem'->'PM6'->'atoms'->'elements'->'number',
                  data->'pubchem'->'PM6'->'atoms'->'coords'->'3d'
           from pm6opt where state = 'S0' and cid = any(:cids)"""


def fetch_pm6(conn, cids):
    out = {}
    for i in range(0, len(cids), 5000):
        for cid, inchi, z, x in conn.run(QUERY, cids=cids[i:i + 5000]):
            z = json.loads(z) if isinstance(z, str) else z
            x = json.loads(x) if isinstance(x, str) else x
            out[cid] = (inchi or "", z, np.reshape(x, (-1, 3)))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("json_tars_dir")
    ap.add_argument("--target", type=int, default=1_000_000)
    ap.add_argument("--seed", type=int, default=2)
    ap.add_argument("--workers", type=int, default=32)
    ap.add_argument("--host", default="172.17.0.1")
    ap.add_argument("--port", type=int, default=5432)
    ap.add_argument("--user", default="pgrest")
    ap.add_argument("--password", required=True)
    ap.add_argument("--database", default="db")
    ap.add_argument("--done-log", default=None)
    args = ap.parse_args()

    tars = sorted(glob.glob(os.path.join(args.json_tars_dir, "Compound_*.tar")))
    random.Random(args.seed).shuffle(tars)
    done = {}
    if args.done_log and os.path.exists(args.done_log):
        for line in open(args.done_log):
            name, n = line.split()
            done[name] = int(n)
    conn = pg.Connection(user=args.user, password=args.password, host=args.host,
                         port=args.port, database=args.database, timeout=600)
    counts = {"ours": sum(done.values()), "no_pm6_s0": 0, "inchi_differs": 0, "pairs": 0}
    with Pool(args.workers) as pool:
        for t in tars:
            if counts["ours"] >= args.target:
                break
            name = os.path.basename(t)
            if name in done:
                continue
            records = {}
            with tarfile.open(t, "r:") as tf:
                for m in tf:
                    if not m.name.endswith(".gas.json.xz"):
                        continue
                    cid = int(m.name.rsplit("/", 1)[-1].split(".")[0])
                    records[cid] = json.loads(lzma.decompress(tf.extractfile(m).read()))[str(cid).zfill(12)]
            counts["ours"] += len(records)
            pm6 = fetch_pm6(conn, sorted(records))
            out, jobs = [], []
            for cid, rec in records.items():
                smiles = rec["pubchem"].get("PUBCHEM_OPENEYE_ISO_SMILES", "")
                if cid not in pm6:
                    counts["no_pm6_s0"] += 1
                    continue
                inchi_pm6, z_pm6, x_pm6 = pm6[cid]
                if rec["pubchem"].get("PUBCHEM_IUPAC_INCHI", "") != inchi_pm6:
                    counts["inchi_differs"] += 1
                    out.append((cid, "", "inchi_differs", "", "", smiles))
                    continue
                svp = rec["wB97X-D_def2-SVP"]["neutral"]
                x_ours = np.reshape(svp["atomcoords"], (-1, len(svp["atomnos"]), 3))[-1]
                jobs.append((cid, list(svp["atomnos"]), x_ours, list(z_pm6), x_pm6, smiles))
            out.extend(pool.map(rmsd_pair, jobs, chunksize=64))
            counts["pairs"] += len(jobs)
            sys.stdout.write("".join("\t".join(str(x) for x in row) + "\n" for row in out))
            sys.stdout.flush()
            if args.done_log:
                with open(args.done_log, "a") as fh:
                    fh.write(f"{name} {len(records)}\n")
            print(f"[block] {name} done; {counts}", file=sys.stderr, flush=True)
    print(f"[done] {counts}", file=sys.stderr)


if __name__ == "__main__":
    main()
