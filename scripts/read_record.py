#!/usr/bin/env python3
"""Read a PubChemQC wB97X-D record (JSON or MessagePack) with known issues corrected.

Use this reader instead of loading the files directly. It returns
{CID: record} and applies the corrections for release 1.0.0:

- polarizabilities: only the first element (the 3x3 static polarizability) is
  kept. The second element of the stored list is a parser artefact (the first
  ten values of the fchk "Polarizability Derivatives" block read as a 4x4
  matrix) and is removed.
- MessagePack files: floating-point arrays stored as extension types 42/43
  are decoded and reshaped (atomcoords, hessian, mocoeffs, aooverlaps).

Usage:
    python3 read_record.py 000000000962.gas.json.xz
    python3 read_record.py 000000000962.gas.msgpack.xz

As a module:
    from read_record import load_record
    data = load_record(path)
"""
import json
import lzma
import sys

import numpy as np

FLOAT32_EXT_TYPE = 42
FLOAT64_EXT_TYPE = 43


def _ext_hook(code, data):
    import msgpack
    if code == FLOAT32_EXT_TYPE:
        return np.frombuffer(data, dtype="<f4")
    if code == FLOAT64_EXT_TYPE:
        return np.frombuffer(data, dtype="<f8")
    return msgpack.ExtType(code, data)


def _fix_calculation(calc):
    if not isinstance(calc, dict):
        return
    pol = calc.get("polarizabilities")
    if isinstance(pol, list) and pol:
        calc["polarizabilities"] = [np.asarray(pol[0], dtype=float).reshape(3, 3)]
    natom, nbasis, nmo = calc.get("natom"), calc.get("nbasis"), calc.get("nmo")
    if isinstance(calc.get("atomcoords"), np.ndarray) and natom:
        calc["atomcoords"] = calc["atomcoords"].reshape(-1, natom, 3)
    if isinstance(calc.get("hessian"), np.ndarray) and natom:
        calc["hessian"] = calc["hessian"].reshape(3 * natom, 3 * natom)
    if "mocoeffs" in calc and nbasis and nmo:
        calc["mocoeffs"] = [np.asarray(c).reshape(nmo, nbasis) for c in calc["mocoeffs"]]
    if "aooverlaps" in calc:
        calc["aooverlaps"] = np.vstack([np.asarray(row) for row in calc["aooverlaps"]])


def load_record(path):
    """Return {CID: record} from a .gas.json.xz or .gas.msgpack.xz file, corrected."""
    with lzma.open(path, "rb") as fh:
        raw = fh.read()
    if ".msgpack" in path:
        import msgpack
        data = msgpack.unpackb(raw, raw=False, strict_map_key=False, ext_hook=_ext_hook)
    else:
        data = json.loads(raw)
    for record in data.values():
        for level in ("wB97X-D_def2-SVP", "wB97X-D_def2-SVPD"):
            for calc in record.get(level, {}).values():
                _fix_calculation(calc)
    return data


def main():
    for cid, record in load_record(sys.argv[1]).items():
        svp = record["wB97X-D_def2-SVP"]["neutral"]
        print(f"CID {cid}: natom={svp['natom']}, "
              f"static polarizability (a.u.) =\n{svp['polarizabilities'][0]}")


if __name__ == "__main__":
    main()
