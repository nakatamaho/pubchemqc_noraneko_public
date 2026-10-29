#!/usr/bin/env python3
"""Infer a JSON Schema for the per-molecule JSON records from sample records.

The structure (keys, nesting and value types) is taken from the records read;
units and descriptions are added for the fields documented in the manuscript.
Keys seen in only some records are not marked as required.

Usage:
    python3 make_json_schema.py <Compound_*.tar> --max-records 500 > record.schema.json
"""
import argparse
import json
import lzma
import sys
import tarfile

DOC = {
    "pubchem": "PubChem metadata and identifiers of the source record (6 November 2020 snapshot).",
    "wB97X-D_def2-SVP": "Neutral geometry optimization and harmonic vibrational analysis at wB97X-D/def2-SVP.",
    "wB97X-D_def2-SVPD": "Calculations at wB97X-D/def2-SVPD on the optimized neutral geometry.",
    "neutral": "Closed-shell singlet neutral molecule.",
    "cation": "Unrestricted doublet cation at the neutral geometry (single point).",
    "anion": "Unrestricted doublet anion at the neutral geometry (single point).",
    "trajectory": "Optimization history; keys '1', '2', ... are steps in order.",
    "atomic coordinates": "Cartesian coordinates of this step, angstrom (input orientation).",
    "force": "Atomic forces (negative energy gradient) of this step, hartree/bohr.",
    "total energy": "Total electronic energy of this step, hartree.",
    "nuclear repulsion energy": "Nuclear repulsion energy of this step, hartree.",
    "number of conformers": "Number of stored optimization steps (legacy name; not CREST conformers).",
    "atomcoords": "Cartesian coordinates, angstrom (standard orientation).",
    "atomnos": "Atomic numbers.",
    "scfenergies": "SCF total energies, hartree.",
    "moenergies": "Molecular orbital energies per spin, hartree.",
    "homos": "Zero-based index of the highest occupied orbital per spin.",
    "etenergies": "Excitation energies, hartree (singlets and triplets interleaved by energy).",
    "etsyms": "Spin and symmetry label of each excited state; use to select singlets or triplets.",
    "etoscs": "Oscillator strengths of the excited states.",
    "etsecs": "Excitation coefficients (contributions down to 0.01 printed by Gaussian).",
    "vibfreqs": "Harmonic vibrational frequencies, cm^-1 (negative values are imaginary).",
    "vibirs": "Infrared intensities, km/mol.",
    "vibramans": "Raman activities, angstrom^4/amu.",
    "hessian": "Cartesian energy Hessian without mass weighting.",
    "rotconsts": "Rotational constants, GHz.",
    "atomspins": "Atomic spin populations (Mulliken).",
    "polarizabilities": "Element 0: static polarizability tensor (3x3, atomic units). Element 1: parser artefact (first ten values of the fchk polarizability-derivative block read as a 4x4 matrix); do not use.",
}


def merge(schema, value, key=None):
    """Merge the type of value into schema (a dict) and return it."""
    if key in DOC and "description" not in schema:
        schema["description"] = DOC[key]
    if isinstance(value, dict):
        schema.setdefault("type", "object")
        props = schema.setdefault("properties", {})
        seen = schema.setdefault("_seen", {})
        schema["_count"] = schema.get("_count", 0) + 1
        for k, v in value.items():
            if key == "trajectory" and k.isdigit():
                pat = schema.setdefault("patternProperties", {})
                pat["^[0-9]+$"] = merge(pat.get("^[0-9]+$", {}), v)
                continue
            props[k] = merge(props.get(k, {}), v, k)
            seen[k] = seen.get(k, 0) + 1
    elif isinstance(value, list):
        schema.setdefault("type", "array")
        if value:
            items = schema.get("items", {})
            for v in value[:50]:
                items = merge(items, v)
            schema["items"] = items
    else:
        t = {bool: "boolean", int: "integer", float: "number", str: "string", type(None): "null"}[type(value)]
        types = set(schema["type"]) if isinstance(schema.get("type"), list) else (
            {schema["type"]} if "type" in schema else set())
        types.add(t)
        if {"integer", "number"} <= types:
            types.discard("integer")
        schema["type"] = sorted(types)[0] if len(types) == 1 else sorted(types)
    return schema


def finalize(schema):
    if schema.get("type") == "object":
        count, seen = schema.pop("_count", 0), schema.pop("_seen", {})
        req = sorted(k for k, n in seen.items() if n == count)
        if req:
            schema["required"] = req
        for v in list(schema.get("properties", {}).values()) + list(schema.get("patternProperties", {}).values()):
            finalize(v)
    if "items" in schema:
        finalize(schema["items"])
    return schema


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("tar")
    ap.add_argument("--max-records", type=int, default=500)
    args = ap.parse_args()
    record_schema, n = {}, 0
    with tarfile.open(args.tar, "r|") as tf:
        for m in tf:
            if not m.name.endswith(".gas.json.xz"):
                continue
            data = json.loads(lzma.decompress(tf.extractfile(m).read()))
            for rec in data.values():
                record_schema = merge(record_schema, rec)
            n += 1
            if n >= args.max_records:
                break
    schema = {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "title": "PubChemQC wB97X-D per-molecule record",
        "description": (f"Inferred from {n} records. Each file holds one object keyed by the "
                        "12-digit zero-padded PubChem CID; its value follows this schema. "
                        "A missing key means the quantity was not available."),
        "type": "object",
        "additionalProperties": finalize(record_schema),
    }
    json.dump(schema, sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    main()
