#!/usr/bin/env python3
"""Read one PubChemQC wB97X-D MessagePack record and restore array shapes.

Floating-point arrays are stored as MessagePack extension types 42 (float32)
and 43 (float64) holding raw little-endian data without a shape. This script
decodes them to flat numpy arrays and reshapes the common fields using
natom, nbasis and nmo.

Usage:
    python3 read_msgpack_record.py 000000000962.gas.msgpack.xz

Requires: msgpack, numpy.
"""
import argparse
import lzma

import msgpack
import numpy as np

FLOAT32_EXT_TYPE = 42
FLOAT64_EXT_TYPE = 43


def _ext_hook(code, data):
    if code == FLOAT32_EXT_TYPE:
        return np.frombuffer(data, dtype="<f4")
    if code == FLOAT64_EXT_TYPE:
        return np.frombuffer(data, dtype="<f8")
    return msgpack.ExtType(code, data)


def load(path):
    """Return {CID: record} with extension arrays decoded to flat numpy arrays."""
    with lzma.open(path, "rb") as fh:
        return msgpack.unpackb(fh.read(), raw=False, strict_map_key=False,
                               ext_hook=_ext_hook)


def reshape_calculation(calc):
    """Reshape the arrays of one calculation block in place."""
    natom, nbasis, nmo = calc.get("natom"), calc.get("nbasis"), calc.get("nmo")
    if "mocoeffs" in calc and nbasis and nmo:
        calc["mocoeffs"] = [np.asarray(c).reshape(nmo, nbasis) for c in calc["mocoeffs"]]
    if "aooverlaps" in calc:
        calc["aooverlaps"] = np.vstack([np.asarray(row) for row in calc["aooverlaps"]])
    if isinstance(calc.get("atomcoords"), np.ndarray) and natom:
        calc["atomcoords"] = calc["atomcoords"].reshape(-1, natom, 3)
    if isinstance(calc.get("hessian"), np.ndarray) and natom:
        calc["hessian"] = calc["hessian"].reshape(3 * natom, 3 * natom)
    return calc


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("path", help="<CID>.gas.msgpack.xz file")
    args = parser.parse_args()

    for cid, record in load(args.path).items():
        print(f"CID {cid}")
        for level in ("wB97X-D_def2-SVP", "wB97X-D_def2-SVPD"):
            for state, calc in record.get(level, {}).items():
                reshape_calculation(calc)
                shapes = {k: np.shape(calc[k]) for k in ("atomcoords", "hessian", "aooverlaps")
                          if k in calc}
                if "mocoeffs" in calc:
                    shapes["mocoeffs"] = [c.shape for c in calc["mocoeffs"]]
                print(f"  {level}/{state}: natom={calc.get('natom')} "
                      f"nbasis={calc.get('nbasis')} nmo={calc.get('nmo')} {shapes}")


if __name__ == "__main__":
    main()
