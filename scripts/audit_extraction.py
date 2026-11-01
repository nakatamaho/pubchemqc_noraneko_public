#!/usr/bin/env python3
"""Audit the extracted JSON records against the raw Gaussian outputs.

For the first molecules of a raw-output block (tar.xz of per-molecule
directories), the raw files are parsed with independent regular expressions
(not cclib) and compared with the JSON record of the same CID:

  freq     harmonic frequencies, IR intensities and Raman activities
           (opt_freq log) against vibfreqs, vibirs, vibramans;
  hessian  fchk "Cartesian Force Constants" against hessian, and frequencies
           recomputed from it with the fchk atomic masses (translations and
           rotations projected out) against vibfreqs;
  excited  excitation energies (eV), spin labels and oscillator strengths
           (tddft log) against etenergies (hartree), etsyms, etoscs;
  traj     per optimization step, input-orientation coordinates, SCF energy
           and forces (opt_freq log) against the trajectory block;
  ions     charge and multiplicity, SCF energy and geometry of the cation and
           anion logs against the cation and anion blocks, and the vertical IE
           and EA recomputed from the raw energies (neutral energy from the
           tddft log) against the values stored in the neutral SVPD block.

A molecule is audited only if the final SCF energy of the raw output equals
the JSON value (same calculation); otherwise it is reported as 'other_run'.

Usage:
    python3 audit_extraction.py <raw_block.tar.xz> <json_tars_dir> --molecules 100 > audit.tsv
    python3 audit_extraction.py --sample-dir <unpacked sample bundle> > audit.tsv
"""
import argparse
import glob
import json
import lzma
import os
import re
import subprocess
import sys
import tarfile

import numpy as np

HARTREE_EV = 27.211386245988
FREQ_CONV = 5140.4871  # cm^-1 per sqrt(hartree / (bohr^2 amu))
NUM = r"[-+]?\d+\.\d+(?:[EeDd][-+]?\d+)?"


def fchk_block(text, name):
    m = re.search(r"^" + re.escape(name) + r"\s+[IR]\s+N=\s*(\d+)\n", text, re.M)
    if not m:
        return None
    n = int(m.group(1))
    vals = re.findall(r"\S+", text[m.end():m.end() + 30 * n + 200])[:n]
    return np.array([float(v.replace("D", "E")) for v in vals])


def log_freqs(log):
    f = [float(x) for line in re.findall(r"^\s+Frequencies --(.*)$", log, re.M) for x in line.split()]
    ir = [float(x) for line in re.findall(r"^\s+IR Inten\s+--(.*)$", log, re.M) for x in line.split()]
    ra = [float(x) for line in re.findall(r"^\s+Raman Activ\s+--(.*)$", log, re.M) for x in line.split()]
    return np.array(f), np.array(ir), np.array(ra)


def log_excited(log):
    pat = re.compile(r"Excited State\s+\d+:\s+(\w+)-\S*\s+(" + NUM + r") eV\s+\S+ nm\s+f=(" + NUM + ")")
    rows = pat.findall(log)
    return [r[0] for r in rows], np.array([float(r[1]) for r in rows]), np.array([float(r[2]) for r in rows])


def log_steps(log, natom):
    """(coords, energy, forces) for each SCF+force evaluation, in log order."""
    steps, coords, energy = [], None, None
    lines = log.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        if "Input orientation:" in line:
            coords = np.array([[float(x) for x in lines[i + 5 + k].split()[3:6]] for k in range(natom)])
            i += 5 + natom
            continue
        m = re.match(r"\s*SCF Done:\s+E\(\S+\)\s+=\s+(" + NUM + ")", line)
        if m:
            energy = float(m.group(1))
        if "Forces (Hartrees/Bohr)" in line:
            forces = np.array([[float(x) for x in lines[i + 3 + k].split()[2:5]] for k in range(natom)])
            steps.append((coords, energy, forces))
            i += 3 + natom
            continue
        i += 1
    return steps


def log_ion(log, natom):
    """(charge, multiplicity, last SCF energy, input-orientation coordinates)."""
    m = re.search(r"Charge =\s*(-?\d+)\s+Multiplicity =\s*(\d+)", log)
    e = re.findall(r"SCF Done:\s+E\(\S+\)\s+=\s+(" + NUM + ")", log)
    lines = log.splitlines()
    coords = None
    for i, line in enumerate(lines):
        if "Input orientation:" in line:
            coords = np.array([[float(x) for x in lines[i + 5 + k].split()[3:6]] for k in range(natom)])
    return (int(m.group(1)), int(m.group(2))) if m else (None, None), float(e[-1]) if e else None, coords


def kabsch_rmsd(a, b):
    a = a - a.mean(axis=0)
    b = b - b.mean(axis=0)
    u, _, vt = np.linalg.svd(a.T @ b)
    d = np.sign(np.linalg.det(u @ vt))
    r = u @ np.diag([1, 1, d]) @ vt
    return float(np.sqrt(np.mean(np.sum((a @ r - b) ** 2, axis=1))))


def freqs_from_hessian(hess, masses, coords_bohr):
    """Harmonic frequencies (cm^-1) after projecting out translations and rotations."""
    n = len(masses)
    sm = np.sqrt(np.repeat(masses, 3))
    hmw = hess / np.outer(sm, sm)
    x = coords_bohr - np.average(coords_bohr, axis=0, weights=masses)
    vecs = []
    for k in range(3):
        t = np.zeros((n, 3))
        t[:, k] = 1.0
        vecs.append((t * np.sqrt(masses)[:, None]).ravel())
    for k in range(3):
        axis = np.zeros(3)
        axis[k] = 1.0
        vecs.append((np.cross(axis, x) * np.sqrt(masses)[:, None]).ravel())
    q, rr = np.linalg.qr(np.array(vecs).T)
    q = q[:, np.abs(np.diag(rr)) > 1e-6]
    proj = np.eye(3 * n) - q @ q.T
    ev = np.linalg.eigvalsh(proj @ hmw @ proj)
    ev = np.sort(ev)
    keep = np.argsort(np.abs(ev))[q.shape[1]:]
    ev = np.sort(ev[keep])
    return np.sign(ev) * np.sqrt(np.abs(ev)) * FREQ_CONV


def audit(cid, r, rec):
    """Return the output row for one molecule (r: raw texts, rec: JSON record)."""
    svp = rec["wB97X-D_def2-SVP"]["neutral"]
    svpd = rec["wB97X-D_def2-SVPD"]["neutral"]
    logo, fchk, logt = r["opt_freq.log.xz"], r["opt_freq.fchk.xz"], r["tddft.log.xz"]
    m = re.search(r"^Total Energy\s+R\s+(\S+)", fchk, re.M)
    if not m or abs(float(m.group(1)) - float(np.ravel(svp["scfenergies"])[-1])) > 1e-6:
        return f"{cid}\tother_run" + "\t" * 20
    natom = len(svp["atomnos"])
    f, ir, ra = log_freqs(logo)
    jf, jir, jra = (np.array(svp[k]) for k in ("vibfreqs", "vibirs", "vibramans"))
    n = len(jf)
    res = [np.max(np.abs(f[:n] - jf)), np.max(np.abs(ir[:n] - jir)), np.max(np.abs(ra[:n] - jra))]
    lt = fchk_block(fchk, "Cartesian Force Constants")
    h = np.zeros((3 * natom, 3 * natom))
    h[np.tril_indices(3 * natom)] = lt
    h = h + h.T - np.diag(np.diag(h))
    res.append(np.max(np.abs(h - np.array(svp["hessian"]))))
    xyz = fchk_block(fchk, "Current cartesian coordinates").reshape(-1, 3)
    hf = freqs_from_hessian(h, fchk_block(fchk, "Real atomic weights"), xyz)[-n:]
    res.append(np.max(np.abs(hf - np.sort(jf))))
    spins, ee, osc = log_excited(logt)
    je = np.array(svpd["etenergies"]) * HARTREE_EV
    res.append(np.max(np.abs(ee - je)) if len(ee) == len(je) else float("nan"))
    res.append(int(spins == [s.split("-")[0] for s in svpd["etsyms"]]))
    res.append(np.max(np.abs(osc - np.array(svpd["etoscs"]))) if len(osc) == len(je) else float("nan"))
    traj = svp["trajectory"]
    keys = sorted((k for k in traj if k.isdigit()), key=int)
    steps = log_steps(logo, natom)
    dc = de = dfm = 0.0
    for k, (c, e, fo) in zip(keys, steps):
        t = traj[k]
        dc = max(dc, np.max(np.abs(np.array(t["atomic coordinates"]) - c)))
        de = max(de, abs(float(t["total energy"]) - e))
        dfm = max(dfm, np.max(np.abs(np.array(t["force"]) - fo)))
    res += [f"{len(keys)}/{len(steps)}", dc, de, dfm]
    e_neu = re.findall(r"SCF Done:\s+E\(\S+\)\s+=\s+(" + NUM + ")", logt)
    e_neu = float(e_neu[0]) if e_neu else None
    x_opt = np.reshape(svp["atomcoords"], (-1, natom, 3))[-1]
    props = svpd.get("properties", {}).get("energy", {})
    for ion, want, key, sign in (("cation", (1, 2), "ionization potential", 1),
                                 ("anion", (-1, 2), "electron affinity", -1)):
        log = r.get(f"{ion}.log.xz")
        blk = rec["wB97X-D_def2-SVPD"].get(ion)
        if log is None or blk is None:
            res += ["absent", "", "", ""]
            continue
        (ch, mu), e_ion, x_ion = log_ion(log, natom)
        ok = int((ch, mu) == want and blk.get("charge") == want[0] and blk.get("mult") == want[1])
        de_ion = abs(e_ion - float(np.ravel(blk["scfenergies"])[-1]))
        rms = kabsch_rmsd(x_ion, x_opt)
        raw = sign * (e_ion - e_neu)
        dval = abs(raw - float(props[key])) if key in props else float("nan")
        res += [ok, de_ion, rms, dval]
    return cid + "\tok\t" + "\t".join(x if isinstance(x, str) else f"{x:.3g}" for x in res)


HEADER = ("cid\tstatus\tfreq_max\tir_max\traman_max\thess_max\thessfreq_max\texc_max_ev\t"
          "spin_ok\tosc_max\ttraj_steps\ttraj_coord_max\ttraj_e_max\ttraj_f_max\t"
          "cation_charge_mult_ok\tcation_e_diff\tcation_geom_rmsd\tie_diff\t"
          "anion_charge_mult_ok\tanion_e_diff\tanion_geom_rmsd\tea_diff")
RAW_KEYS = ("opt_freq.log.xz", "opt_freq.fchk.xz", "tddft.log.xz")
ION_KEYS = ("cation.log.xz", "anion.log.xz")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("raw_block", nargs="?")
    ap.add_argument("json_tars_dir", nargs="?")
    ap.add_argument("--molecules", type=int, default=100)
    ap.add_argument("--sample-dir", default=None, help="unpacked sample bundle: <CID>/raw/ and <CID>/<CID>.gas.json.xz")
    args = ap.parse_args()
    print(HEADER)

    if args.sample_dir:
        for d in sorted(glob.glob(os.path.join(args.sample_dir, "[0-9]" * 12))):
            cid = os.path.basename(d)
            r = {k: lzma.open(os.path.join(d, "raw", f"{cid}.gas.{k}"), "rt", errors="replace").read()
                 for k in RAW_KEYS + ION_KEYS if os.path.exists(os.path.join(d, "raw", f"{cid}.gas.{k}"))}
            rec = json.loads(lzma.open(os.path.join(d, f"{cid}.gas.json.xz")).read())[cid]
            print(audit(cid, r, rec))
        return

    block = re.search(r"(Compound_\d+_\d+)", os.path.basename(args.raw_block)).group(1)
    jtar = glob.glob(os.path.join(args.json_tars_dir, block + ".*.tar"))[0]
    raw, order = {}, []
    proc = subprocess.Popen(["xz", "-dc", args.raw_block], stdout=subprocess.PIPE)
    with tarfile.open(fileobj=proc.stdout, mode="r|") as tf:
        for m in tf:
            parts = m.name.split("/")
            if len(parts) < 3 or not m.isfile():
                continue
            cid, fname = parts[-2], parts[-1]
            if fname not in (f"{cid}.gas.{k}" for k in RAW_KEYS + ION_KEYS):
                continue
            if cid not in raw:
                if len([c for c in order if all(k in raw[c] for k in RAW_KEYS)]) >= args.molecules * 2:
                    break
                raw[cid] = {}
                order.append(cid)
            raw[cid][fname.split(".", 2)[2]] = lzma.decompress(tf.extractfile(m).read()).decode(errors="replace")
    proc.kill()
    want = {c for c in order if all(k in raw[c] for k in RAW_KEYS)}
    records = {}
    with tarfile.open(jtar, "r:") as tf:
        for m in tf:
            cid = m.name.rsplit("/", 1)[-1].split(".")[0]
            if cid in want:
                records[cid] = json.loads(lzma.decompress(tf.extractfile(m).read()))[cid]
    done = 0
    for cid in order:
        if done >= args.molecules:
            break
        if cid in want and cid in records:
            row = audit(cid, raw[cid], records[cid])
            print(row)
            done += row.split("\t")[1] == "ok"


if __name__ == "__main__":
    main()
