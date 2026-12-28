#!/usr/bin/env python3
"""Per-molecule recheck of the optimization histories (standard library only).

Uses the same random blocks as check_optimization_histories.py (--blocks 40
--seed 1) and adds, for every record: the numbers of eligible and
sign-agreeing step pairs, so that agreement can be pooled over all pairs; the
net force at the last step and its maximum over all steps; the N x 3 shape,
finiteness and atomic-number sequence of every step; the step numbering; the
lengths of the vibrational arrays with a linearity measure of the final
geometry; and the numbers of singlet and triplet labels.

Usage:
    python3 recheck_optimization_histories.py <json_tars_dir> --blocks 40 --seed 1 > recheck.tsv
    python3 recheck_optimization_histories.py --summarize recheck.tsv > ../data/optimization_history_recheck.json

Columns: cid, natom, steps, linearity (largest distance of an atom from the
axis through the first atom and the atom farthest from it, divided by the
length of that axis; 0 for diatomic molecules), lengths of vibfreqs, vibirs
and vibramans, singlets, triplets, step arrays valid, steps consecutive,
eligible pairs (|dE| > 1e-5 hartree), pairs of equal sign, median
|dE - dE_pred| / |dE|, net force at the last step, largest net force of all
steps, largest force component at the last step (hartree/bohr).
"""
import argparse
import glob
import json
import lzma
import math
import os
import random
import sys
import tarfile
from multiprocessing import Pool

B = 1.0 / 0.529177210903


def med(v):
    v=sorted(v); n=len(v); return v[n//2] if n%2 else 0.5*(v[n//2-1]+v[n//2])
def linear(x):
    n=len(x)
    if n<3: return 0.0
    a=x[0]; r=[[p[i]-a[i] for i in range(3)] for p in x[1:]]
    u=max(r,key=lambda q:sum(c*c for c in q)); L=sum(c*c for c in u)
    m=0.0
    for q in r:
        c=(u[1]*q[2]-u[2]*q[1],u[2]*q[0]-u[0]*q[2],u[0]*q[1]-u[1]*q[0]); m=max(m,sum(e*e for e in c))
    return math.sqrt(m)/L   # largest distance from the axis / longest vector
def mol(rec):
    svp=rec["wB97X-D_def2-SVP"]["neutral"]; svpd=rec["wB97X-D_def2-SVPD"]["neutral"]
    zf=svp["atomnos"]; n=len(zf); xf=svp["atomcoords"]
    if len(xf)!=n: xf=xf[-1]
    lin=0.0 if n<3 else linear(xf)
    lv=[len(svp.get(k) or []) for k in ("vibfreqs","vibirs","vibramans")]
    sy=svpd["etsyms"]; ns=sum(s.startswith("Singlet") for s in sy); nt=sum(s.startswith("Triplet") for s in sy)
    tr=svp.get("trajectory") or {}; ks=sorted((k for k in tr if k.isdigit()),key=int)
    ok=1; X=[];F=[];Es=[];fall=0.0;flast=0.0
    for k in ks:
        s=tr[k]; x=s["atomic coordinates"]; f=s["force"]
        if not(len(x)==len(f)==n and all(len(a)==3 for a in x) and all(len(a)==3 for a in f) and list(s["atomic numbers"])==list(zf) and all(map(math.isfinite,(c for a in x for c in a))) and all(map(math.isfinite,(c for a in f for c in a))) and math.isfinite(float(s["total energy"]))): ok=0
        flast=max(abs(sum(a[i] for a in f)) for i in range(3)); fall=max(fall,flast)
        X.append([c for a in x for c in a]);F.append([c for a in f for c in a]);Es.append(float(s["total energy"]))
    cons=int([int(k) for k in ks]==list(range(int(ks[0]),int(ks[0])+len(ks)))) if ks else 1
    rel=[];ag=0
    for i in range(len(ks)-1):
        d=Es[i+1]-Es[i]
        if abs(d)<=1e-5: continue
        p=-0.5*B*sum((a+b)*(d2-c) for a,b,c,d2 in zip(F[i],F[i+1],X[i],X[i+1]))
        rel.append(abs(d-p)/abs(d)); ag+=(d>0)==(p>0) and p!=0
    fm=max(map(abs,F[-1])) if F else float("nan")
    return (n,len(ks),lin,*lv,ns,nt,ok,cons,len(rel),ag,med(rel) if rel else float("nan"),flast,fall,fm)
def job(path):
    out = []
    with tarfile.open(path, "r:") as tf:
        for m in tf:
            if not m.name.endswith(".gas.json.xz"):
                continue
            cid = m.name.rsplit("/", 1)[-1].split(".")[0]
            try:
                rec = json.loads(lzma.decompress(tf.extractfile(m).read()))[cid]
                out.append(cid + "\t" + "\t".join("%.6g" % v for v in mol(rec)))
            except Exception as exc:
                out.append(f"{cid}\terror\t{type(exc).__name__}")
    return out


def summarize(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path)]
    errors = sum(r[1] == "error" for r in rows)
    rows = [[float(v) for v in r[1:]] for r in rows if r[1] != "error"]
    hist = [r for r in rows if r[1] > 0]
    elig = [r for r in hist if r[10] > 0]
    vib = [r for r in rows if r[3] > 0]
    pairs, agree = sum(r[10] for r in elig), sum(r[11] for r in elig)

    def nvib(r):
        return 3 * r[0] - (5 if r[0] < 3 or r[2] < 1e-3 else 6)
    return {
        "records": len(rows), "errors": errors,
        "molecules_with_history": len(hist), "steps": int(sum(r[1] for r in hist)),
        "molecules_with_eligible_pairs": len(elig),
        "eligible_pairs": int(pairs), "agreeing_pairs": int(agree),
        "sign_agreement_pooled": agree / pairs,
        "sign_agreement_mean_of_molecules": sum(r[11] / r[10] for r in elig) / len(elig),
        "de_rel_median_of_molecule_medians": med([r[12] for r in elig]),
        "net_force_last_step_max": max(r[13] for r in hist),
        "net_force_all_steps_max": max(r[14] for r in hist),
        "fmax_last_median": med([r[15] for r in hist]),
        "n_fmax_last_gt_1.5e-5": sum(r[15] > 1.5e-5 for r in hist),
        "histories_with_valid_arrays": int(sum(r[8] for r in hist)),
        "histories_with_consecutive_steps": int(sum(r[9] for r in hist)),
        "records_with_vibrations": len(vib),
        "vibration_lengths_match_linearity": sum(r[3] == r[4] == r[5] == nvib(r) for r in vib),
        "records_with_10_singlets_10_triplets": sum(r[6] == r[7] == 10 for r in rows),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("json_tars_dir", nargs="?")
    ap.add_argument("--blocks", type=int, default=40)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--workers", type=int, default=9)
    ap.add_argument("--summarize", metavar="TSV")
    args = ap.parse_args()
    if args.summarize:
        json.dump(summarize(args.summarize), sys.stdout, indent=1)
        print()
        return
    if not args.json_tars_dir:
        ap.error("json_tars_dir is required")
    tars = sorted(glob.glob(os.path.join(args.json_tars_dir, "Compound_*.tar")))
    tars = random.Random(args.seed).sample(tars, args.blocks)
    with Pool(args.workers) as pool:
        for out in pool.imap_unordered(job, tars, chunksize=1):
            print("\n".join(out), flush=True)


if __name__ == "__main__":
    main()
