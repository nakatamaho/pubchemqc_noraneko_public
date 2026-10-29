#!/usr/bin/env python3
"""Internal consistency checks of the stored DFT optimization histories.

For every molecule in a random set of 25,000-CID blocks, the trajectory in
wB97X-D_def2-SVP/neutral is checked step by step:

  enn_rel   relative difference between the stored nuclear repulsion energy
            and the value recomputed from the stored coordinates and atomic
            numbers (tests coordinates, units and atom order);
  e_last    difference between the last trajectory energy and the final SCF
            energy (hartree);
  fmax_last largest force component at the last step (hartree/bohr);
  fsum      largest component of the summed force vector (should vanish);
  de_rel    for consecutive steps, |dE - dE_pred| / |dE|, where
            dE_pred = -0.5 (F_k + F_k+1) . (x_k+1 - x_k), using forces as the
            negative gradient (tests force sign and units); only steps with
            |dE| > 1e-5 hartree are used.

Usage:
    python3 check_optimization_histories.py <json_tars_dir> --blocks 40 --seed 1 > checks.tsv
Output columns: cid, nsteps, enn_rel_max, e_last_diff, fmax_last, fsum_max,
de_rel_median, de_sign_agree_fraction
"""
import argparse
import glob
import json
import lzma
import os
import random
import sys
import tarfile

import numpy as np

BOHR_PER_ANGSTROM = 1.0 / 0.529177210903


def nuclear_repulsion(z, x_ang):
    x = np.asarray(x_ang) * BOHR_PER_ANGSTROM
    z = np.asarray(z, dtype=float)
    d = np.linalg.norm(x[:, None, :] - x[None, :, :], axis=-1)
    iu = np.triu_indices(len(z), 1)
    return float(np.sum(z[iu[0]] * z[iu[1]] / d[iu]))


def check(svp):
    traj = svp["trajectory"]
    steps = sorted((k for k in traj if k.isdigit()), key=int)
    if not steps:
        return None
    xs, fs, es, enn_rel = [], [], [], []
    for k in steps:
        s = traj[k]
        z = s["atomic numbers"]
        x = np.asarray(s["atomic coordinates"], dtype=float)
        enn = float(s["nuclear repulsion energy"])
        if len(z) > 1:
            enn_rel.append(abs(nuclear_repulsion(z, x) - enn) / abs(enn))
        xs.append(x * BOHR_PER_ANGSTROM)
        fs.append(np.asarray(s["force"], dtype=float))
        es.append(float(s["total energy"]))
    e_final = float(np.ravel(svp["scfenergies"])[-1])
    rel, agree, used = [], 0, 0
    for i in range(len(steps) - 1):
        de = es[i + 1] - es[i]
        if abs(de) <= 1e-5:
            continue
        pred = -0.5 * float(np.sum((fs[i] + fs[i + 1]) * (xs[i + 1] - xs[i])))
        rel.append(abs(de - pred) / abs(de))
        agree += np.sign(de) == np.sign(pred)
        used += 1
    return (len(steps), max(enn_rel) if enn_rel else 0.0, es[-1] - e_final,
            float(np.max(np.abs(fs[-1]))), float(np.max(np.abs(fs[-1].sum(axis=0)))),
            float(np.median(rel)) if rel else float("nan"),
            agree / used if used else float("nan"))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("json_tars_dir")
    ap.add_argument("--blocks", type=int, default=40)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    tars = sorted(glob.glob(os.path.join(args.json_tars_dir, "Compound_*.tar")))
    tars = sorted(random.Random(args.seed).sample(tars, args.blocks))
    for t in tars:
        with tarfile.open(t, "r:") as tf:
            for m in tf:
                if not m.name.endswith(".gas.json.xz"):
                    continue
                cid = m.name.rsplit("/", 1)[-1].split(".")[0]
                try:
                    rec = json.loads(lzma.decompress(tf.extractfile(m).read()))[cid]
                    r = check(rec["wB97X-D_def2-SVP"]["neutral"])
                except Exception as exc:
                    print(f"{cid}\terror\t{type(exc).__name__}")
                    continue
                if r is not None:
                    print(cid + "\t" + "\t".join(f"{v:.6g}" for v in r))
        print(f"[block] {os.path.basename(t)} done", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
