#!/usr/bin/env python3
"""Compare final geometries with the 2017 PubChemQC B3LYP/6-31G* geometries.

For a random set of 25,000-CID blocks, molecules present in both datasets are
paired by CID and kept only when the PubChem InChI recorded in each dataset is
identical (CIDs whose PubChem record changed between the two snapshots are
excluded). Atom orders differ between the datasets, so the heavy-atom RMSD is
computed after mapping atoms through the molecular graph (connectivity
perceived from each geometry), taking symmetry-equivalent mappings into
account (RDKit GetBestRMS).

Usage:
    python3 compare_b3lyp2017_geometries.py <b3lyp_jsons.tar.gz> <json_tars_dir> \
        --blocks 40 --seed 1 --workers 32 > pairs.tsv
    # every shared block, resumable:
    python3 compare_b3lyp2017_geometries.py <b3lyp_jsons.tar.gz> <json_tars_dir> \
        --blocks 0 --done-log done.txt >> pairs_all.tsv

Output columns: cid, heavy_atoms, status, rmsd_heavy_angstrom,
rmsd_heavy_mirrored_angstrom, pubchem_isomeric_smiles
The mirrored RMSD uses the reflected 2017 geometry; a small mirrored RMSD with
a large direct RMSD indicates an enantiomeric geometry rather than a
different conformer.
status: ok | inchi_differs | element_mismatch | no_graph_match | error
Requires: numpy, rdkit.
"""
import argparse
import glob
import io
import json
import lzma
import os
import random
import re
import sys
import tarfile
from multiprocessing import Pool

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdDetermineBonds, rdMolAlign

RDLogger.DisableLog("rdApp.*")
BLOCK_RE = re.compile(r"Compound_0*(\d+)_0*(\d+)")


def heavy_mol(numbers, coords):
    """Heavy-atom molecule with connectivity perceived from all-atom coordinates."""
    rw = Chem.RWMol()
    conf = Chem.Conformer(len(numbers))
    for i, (z, xyz) in enumerate(zip(numbers, coords)):
        rw.AddAtom(Chem.Atom(int(z)))
        conf.SetAtomPosition(i, [float(c) for c in xyz])
    rw.AddConformer(conf, assignId=True)
    mol = rw.GetMol()
    rdDetermineBonds.DetermineConnectivity(mol)
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    em = Chem.RWMol(mol)
    for idx in sorted((a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 1), reverse=True):
        em.RemoveAtom(idx)
    out = em.GetMol()
    out.UpdatePropertyCache(strict=False)
    return out, len(heavy)


def rmsd_pair(args):
    cid, z_ours, x_ours, z_b3, x_b3, smiles = args
    nh = sum(z > 1 for z in z_ours)
    try:
        if sorted(z_ours) != sorted(z_b3):
            return cid, nh, "element_mismatch", "", "", smiles
        ref, nheavy = heavy_mol(z_ours, x_ours)
        prb, _ = heavy_mol(z_b3, x_b3)
        if nheavy < 2:
            return cid, nheavy, "ok", "0.0000", "0.0000", smiles
        if not prb.HasSubstructMatch(ref) or not ref.HasSubstructMatch(prb):
            return cid, nheavy, "no_graph_match", "", "", smiles
        rmsd = rdMolAlign.GetBestRMS(prb, ref, maxMatches=2000)
        mir, _ = heavy_mol(z_b3, np.asarray(x_b3) * np.array([-1.0, 1.0, 1.0]))
        rmsd_mir = rdMolAlign.GetBestRMS(mir, ref, maxMatches=2000)
        return cid, nheavy, "ok", f"{rmsd:.4f}", f"{rmsd_mir:.4f}", smiles
    except Exception:
        return cid, nh, "error", "", "", smiles


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("b3lyp_tar")
    ap.add_argument("json_tars_dir")
    ap.add_argument("--blocks", type=int, default=40,
                    help="number of random blocks; 0 compares every block present in both datasets")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--workers", type=int, default=32)
    ap.add_argument("--done-log", default=None,
                    help="file listing finished blocks; finished blocks are skipped on rerun")
    args = ap.parse_args()

    tars = sorted(glob.glob(os.path.join(args.json_tars_dir, "Compound_*.tar")))
    key = lambda t: tuple(map(int, BLOCK_RE.search(os.path.basename(t)).groups()))
    if args.blocks > 0:
        tars = sorted(random.Random(args.seed).sample(tars, args.blocks))
    wanted = {key(t) for t in tars}

    # One sequential pass over the 2017 archive, keeping only the wanted ranges.
    b3, b3_blocks = {}, set()
    with tarfile.open(args.b3lyp_tar, "r|gz") as outer:
        for m in outer:
            mt = BLOCK_RE.search(m.name)
            if not (m.name.endswith(".tar.gz") and mt):
                continue
            rng = tuple(map(int, mt.groups()))
            if rng not in wanted:
                continue
            b3_blocks.add(rng)
            inner = tarfile.open(fileobj=io.BytesIO(outer.extractfile(m).read()), mode="r:gz")
            for im in inner:
                f = inner.extractfile(im)
                if f is None:
                    continue
                d = json.load(f)
                b3[int(d["pubchemcid"])] = (d.get("pubcheminchi", ""),
                                            np.asarray(d["atoms"]["elements"]["number"], dtype=np.int16),
                                            np.reshape(d["atoms"]["coords"]["3d"], (-1, 3)))
    tars = [t for t in tars if key(t) in b3_blocks]
    print(f"[b3lyp] {len(b3)} records; {len(tars)} blocks present in both", file=sys.stderr)

    done = set()
    if args.done_log and os.path.exists(args.done_log):
        done = set(open(args.done_log).read().split())
    counts = {"ours": 0, "shared": 0, "inchi_differs": 0, "pairs": 0}
    with Pool(args.workers) as pool:
        # One sequential pass over each block of the present dataset.
        for t in tars:
            name = os.path.basename(t)
            if name in done:
                continue
            jobs, out = [], []
            with tarfile.open(t, "r:") as tf:
                for m in tf:
                    if not m.name.endswith(".gas.json.xz"):
                        continue
                    counts["ours"] += 1
                    cid = int(m.name.rsplit("/", 1)[-1].split(".")[0])
                    if cid not in b3:
                        continue
                    counts["shared"] += 1
                    rec = json.loads(lzma.decompress(tf.extractfile(m).read()))[str(cid).zfill(12)]
                    inchi_b3, z_b3, x_b3 = b3[cid]
                    smiles = rec["pubchem"].get("PUBCHEM_OPENEYE_ISO_SMILES", "")
                    if rec["pubchem"].get("PUBCHEM_IUPAC_INCHI", "") != inchi_b3:
                        counts["inchi_differs"] += 1
                        out.append((cid, "", "inchi_differs", "", "", smiles))
                        continue
                    svp = rec["wB97X-D_def2-SVP"]["neutral"]
                    x_ours = np.reshape(svp["atomcoords"], (-1, len(svp["atomnos"]), 3))[-1]
                    jobs.append((cid, list(svp["atomnos"]), x_ours, z_b3.tolist(), x_b3, smiles))
            out.extend(pool.map(rmsd_pair, jobs, chunksize=64))
            counts["pairs"] += len(jobs)
            sys.stdout.write("".join("\t".join(str(x) for x in row) + "\n" for row in out))
            sys.stdout.flush()
            if args.done_log:
                with open(args.done_log, "a") as fh:
                    fh.write(name + "\n")
            print(f"[ours] {name} done; {counts}", file=sys.stderr, flush=True)
    print(f"[done] {counts}", file=sys.stderr)


if __name__ == "__main__":
    main()
