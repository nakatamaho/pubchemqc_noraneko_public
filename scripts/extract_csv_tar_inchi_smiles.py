#!/usr/bin/env python3
"""
Extract ML-ready scalar properties from PubChemQC Compound_*.tar files.

Each input .tar is expected to contain one or more .gas.json.xz files.  The
script extracts identifiers, PubChem metadata, SVP/SVPD quantum-chemical scalar
properties, TD-DFT excited-state targets, and simple convergence diagnostics.

Design choice:
  - wB97X-D_def2-SVPD / neutral is the primary source for frontier orbitals,
    total energy, dipole moment, TD-DFT excitation energies, nbasis, and nmo.
  - wB97X-D_def2-SVP / neutral is the primary source for optimized-structure
    metadata, thermochemistry, vibrations, polarizability, and force diagnostics.
  - PubChem is used for stable identifiers and 2D metadata.

The output is one row per molecule.

python extract_csv_tar_inchi_smiles.py json_tars  molecules_all.csv   --workers 32   --queue-size 4   --sort-tars
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import lzma
import math
import multiprocessing as mp
import os
import queue as _queue
import re
import sys
import tarfile
import threading
import time
from collections import defaultdict
from decimal import Decimal, InvalidOperation
from typing import Any

# RDKit is optional. When available it powers the TAUTOMER_RDKIT classification
# tier; when absent the tier is silently skipped and the remaining tiers still
# produce a meaningful label. Workers initialize the TautomerEnumerator lazily.
try:
    from rdkit import Chem as _RD_Chem
    from rdkit.Chem.MolStandardize import rdMolStandardize as _RD_Std
    from rdkit import RDLogger as _RD_Logger

    _RD_Logger.DisableLog("rdApp.*")  # silence parser warnings on the 11M scale
    _RDKIT_AVAILABLE = True
except ImportError:
    _RD_Chem = None
    _RD_Std = None
    _RDKIT_AVAILABLE = False

_TAUTOMER_ENUMERATOR: Any = None  # per-process lazy singleton

# ── Constants ──────────────────────────────────────────────────────────────────
PUBCHEM_KEY = "pubchem"
PUBCHEM_CID_KEY = "PUBCHEM_COMPOUND_CID"
PUBCHEM_FORMULA_KEY = "PUBCHEM_MOLECULAR_FORMULA"
PUBCHEM_SMILES_KEY = "PUBCHEM_OPENEYE_CAN_SMILES"
PUBCHEM_INCHI_KEY = "PUBCHEM_IUPAC_INCHI"
PUBCHEM_INCHIKEY_KEY = "PUBCHEM_IUPAC_INCHIKEY"
PUBCHEM_MW_KEY = "PUBCHEM_MOLECULAR_WEIGHT"
PUBCHEM_EXACT_MASS_KEY = "PUBCHEM_EXACT_MASS"
PUBCHEM_HEAVY_ATOM_COUNT_KEY = "PUBCHEM_HEAVY_ATOM_COUNT"

METHOD_KEY_SVP = "wB97X-D_def2-SVP"
METHOD_KEY_SVPD = "wB97X-D_def2-SVPD"
PRIMARY_BASIS = "def2-SVPD"
THERMOCHEM_BASIS = "def2-SVP"

NEUTRAL_KEY = "neutral"
CATION_KEY = "cation"
ANION_KEY = "anion"

PROPERTIES_KEY = "properties"
ENERGY_KEY = "energy"
ALPHA_KEY = "alpha"
BETA_KEY = "beta"
HOMO_KEY = "homo"
GAP_KEY = "gap"
TOTAL_KEY = "total"
IP_KEY = "ionization potential"
EA_KEY = "electron affinity"

ETSYMS_KEY = "etsyms"
ETENERGIES_KEY = "etenergies"
ETOSCS_KEY = "etoscs"

N_EXCITED = 10
PREFETCH_AHEAD = 3
HARTREE_TO_EV = 27.211386245988
EV_NM = 1239.8419843320026

# Topology-match classification labels. The column value is the strictest tier
# that succeeds; consumers can write a one-line filter such as
#     df[df.topology_match_level.isin(["STRICT","TAUTOMER_INCHI","TAUTOMER_RDKIT"])]
# to keep only molecules whose computed structure is equivalent (up to standard
# tautomer rules) to the original PubChem record.
TOPOLOGY_STRICT = "STRICT"                          # full InChIKey match
TOPOLOGY_TAUTOMER_INCHI = "TAUTOMER_INCHI"          # InChIKey block1 (first 14 chars) match
TOPOLOGY_TAUTOMER_RDKIT = "TAUTOMER_RDKIT"          # RDKit canonical-tautomer SMILES match
TOPOLOGY_SKELETON = "SKELETON"                      # heavy-atom connectivity preserved
TOPOLOGY_REARRANGED = "REARRANGED"                  # heavy-atom composition same, connectivity changed
TOPOLOGY_COMPOSITION_CHANGED = "COMPOSITION_CHANGED"  # heavy-atom composition itself changed
TOPOLOGY_MISSING = "MISSING"                        # one or more identifiers absent
TOPOLOGY_PARSE_ERROR = "PARSE_ERROR"                # InChI/SMILES parsing failed when needed

_FORMULA_H_RE = re.compile(r"H\d*")  # matches H, H2, H10, ... in a Hill formula

_WORKER_SENTINEL = None
_TAG_FILE = "F"
_TAG_ROW = "R"
_TAG_DONE = "D"

CSV_HEADER = [
    "compound_id",
    "pubchem_molecular_formula",
    "pubchem_smiles",
    "pubchem_inchi",
    "pubchem_inchikey",
    "svp_formula",
    "svp_inchi",
    "svp_inchikey",
    "svp_canonical_smiles",
    "topology_match_level",
    "molecular_weight",
    "exact_mass",
    "natom",
    "heavy_atom_count",
    "charge",
    "multiplicity",
    "total_energy_hartree",
    "alpha_homo_hartree",
    "alpha_lumo_hartree",
    "alpha_gap_hartree",
    "beta_homo_hartree",
    "beta_lumo_hartree",
    "beta_gap_hartree",
    "total_dipole_moment_debye",
    "isotropic_polarizability_au",
    "rotational_constant_A_ghz",
    "rotational_constant_B_ghz",
    "rotational_constant_C_ghz",
    "zpve_hartree",
    "enthalpy_298K_hartree",
    "free_energy_298K_hartree",
    "entropy_298K_hartree_per_K",
    "ionization_potential_hartree",
    "electron_affinity_hartree",
    "cation_calculation_status",
    "cation_total_energy_hartree",
    "anion_calculation_status",
    "anion_total_energy_hartree",
    "lowest_vib_frequency_cm-1",
    "num_imaginary_frequencies",
    "max_abs_force_final_hartree_per_bohr",
    "rms_force_final_hartree_per_bohr",
    "optimization_trajectory_steps",
    *[f"singlet_exc_energy_{i}_ev" for i in range(1, N_EXCITED + 1)],
    *[f"singlet_wavelength_{i}_nm" for i in range(1, N_EXCITED + 1)],
    *[f"singlet_osc_strength_{i}" for i in range(1, N_EXCITED + 1)],
    *[f"triplet_exc_energy_{i}_ev" for i in range(1, N_EXCITED + 1)],
    *[f"triplet_wavelength_{i}_nm" for i in range(1, N_EXCITED + 1)],
    "calculation_success",
    "functional",
    "basis",
    "nbasis",
    "nmo",
]

HEADER_INDEX = {name: idx for idx, name in enumerate(CSV_HEADER)}


# ── Generic helpers ────────────────────────────────────────────────────────────
def _is_missing(value: Any) -> bool:
    return value is None or (isinstance(value, str) and value == "")


def _first_present(*values: Any) -> Any:
    for value in values:
        if not _is_missing(value):
            return value
    return ""


def _to_string(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


def _format_float(value: float | None) -> str:
    if value is None or not math.isfinite(value):
        return ""
    return format(value, ".15g")


def _to_float(value: Any) -> float | None:
    if value is None or value == "":
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _decimal_add_to_string(lhs: Any, rhs: Any) -> str:
    if _is_missing(lhs) or _is_missing(rhs):
        return ""
    try:
        return str(Decimal(str(lhs)) + Decimal(str(rhs)))
    except (InvalidOperation, ValueError):
        return ""


def _decimal_sub_to_string(lhs: Any, rhs: Any) -> str:
    if _is_missing(lhs) or _is_missing(rhs):
        return ""
    try:
        return str(Decimal(str(lhs)) - Decimal(str(rhs)))
    except (InvalidOperation, ValueError):
        return ""


def _hartree_to_ev_string(value: Any) -> str:
    number = _to_float(value)
    if number is None:
        return ""
    return _format_float(number * HARTREE_TO_EV)


def _wavelength_nm_from_ev_string(value_ev: Any) -> str:
    number = _to_float(value_ev)
    if number is None or number <= 0.0:
        return ""
    return _format_float(EV_NM / number)


def _nested_get(mapping: dict[str, Any], *keys: str) -> Any:
    cur: Any = mapping
    for key in keys:
        if not isinstance(cur, dict):
            return ""
        cur = cur.get(key, "")
    return cur


def _energy_block(neutral: dict[str, Any]) -> dict[str, Any]:
    energy = _nested_get(neutral, PROPERTIES_KEY, ENERGY_KEY)
    return energy if isinstance(energy, dict) else {}


def _spin_value(energy: dict[str, Any], spin: str, key: str) -> Any:
    spin_block = energy.get(spin, {})
    if not isinstance(spin_block, dict):
        return ""
    return spin_block.get(key, "")


def _mo_value(neutral: dict[str, Any], spin_index: int, orbital_index: int) -> Any:
    moenergies = neutral.get("moenergies", [])
    if not isinstance(moenergies, list) or not moenergies:
        return ""

    # Closed-shell outputs often have only one spin channel.  Reuse it for beta.
    channel_index = spin_index if spin_index < len(moenergies) else 0
    if channel_index >= len(moenergies):
        return ""

    channel = moenergies[channel_index]
    if not isinstance(channel, list):
        return ""
    if orbital_index < 0 or orbital_index >= len(channel):
        return ""
    return channel[orbital_index]


def _homo_from_mo(neutral: dict[str, Any], spin_index: int) -> Any:
    homos = neutral.get("homos", [])
    if not isinstance(homos, list) or not homos:
        return ""
    homo_index = homos[spin_index] if spin_index < len(homos) else homos[0]
    if not isinstance(homo_index, int):
        return ""
    return _mo_value(neutral, spin_index, homo_index)


def _lumo_from_mo(neutral: dict[str, Any], spin_index: int) -> Any:
    homos = neutral.get("homos", [])
    if not isinstance(homos, list) or not homos:
        return ""
    homo_index = homos[spin_index] if spin_index < len(homos) else homos[0]
    if not isinstance(homo_index, int):
        return ""
    return _mo_value(neutral, spin_index, homo_index + 1)


def _frontier_orbitals(neutral: dict[str, Any], spin: str, spin_index: int) -> tuple[str, str, str]:
    energy = _energy_block(neutral)

    homo = _first_present(_spin_value(energy, spin, HOMO_KEY), _homo_from_mo(neutral, spin_index))
    gap = _spin_value(energy, spin, GAP_KEY)
    lumo = _decimal_add_to_string(homo, gap)

    if _is_missing(lumo):
        lumo = _lumo_from_mo(neutral, spin_index)
    if _is_missing(gap) and not _is_missing(homo) and not _is_missing(lumo):
        gap = _decimal_sub_to_string(lumo, homo)

    return _to_string(homo), _to_string(lumo), _to_string(gap)


def _total_energy(neutral: dict[str, Any]) -> Any:
    energy = _energy_block(neutral)
    total = energy.get(TOTAL_KEY, "")
    if not _is_missing(total):
        return total
    scfenergies = neutral.get("scfenergies", [])
    if isinstance(scfenergies, list) and scfenergies:
        return scfenergies[-1]
    return ""


def _energy_difference(lhs: Any, rhs: Any) -> str:
    return _decimal_sub_to_string(lhs, rhs)


def _charged_species_summary(method: dict[str, Any], species: str) -> tuple[str, str]:
    species_block = method.get(species, {})
    if not isinstance(species_block, dict) or not species_block:
        return "absent", ""

    metadata = species_block.get("metadata", {})
    success: Any = None
    if isinstance(metadata, dict) and "success" in metadata:
        success = bool(metadata["success"])

    total_energy = _to_string(_total_energy(species_block))
    has_energy = not _is_missing(total_energy)

    if success is False:
        return "failed", total_energy
    if success is True and has_energy:
        return "success", total_energy
    if success is True and not has_energy:
        return "incomplete", ""
    if success is None and has_energy:
        return "energy_without_success_flag", total_energy
    return "present_unknown", ""


def _charged_species_energy_is_usable(status: str) -> bool:
    return status in {"success", "energy_without_success_flag"}


def _ionization_potential(svpd: dict[str, Any], neutral_energy: Any) -> str:
    cation_status, cation_energy = _charged_species_summary(svpd, CATION_KEY)
    if not _charged_species_energy_is_usable(cation_status):
        return ""

    neutral = svpd.get(NEUTRAL_KEY, {})
    if not isinstance(neutral, dict):
        neutral = {}
    energy = _energy_block(neutral)
    direct = energy.get(IP_KEY, "")
    if not _is_missing(direct):
        return _to_string(direct)

    return _energy_difference(cation_energy, neutral_energy)


def _electron_affinity(svpd: dict[str, Any], neutral_energy: Any) -> str:
    anion_status, anion_energy = _charged_species_summary(svpd, ANION_KEY)
    if not _charged_species_energy_is_usable(anion_status):
        return ""

    neutral = svpd.get(NEUTRAL_KEY, {})
    if not isinstance(neutral, dict):
        neutral = {}
    energy = _energy_block(neutral)
    direct = energy.get(EA_KEY, "")
    if not _is_missing(direct):
        return _to_string(direct)

    return _energy_difference(neutral_energy, anion_energy)


def _last_vector3(value: Any) -> tuple[str, str, str]:
    if not isinstance(value, list) or not value:
        return "", "", ""

    vector = value[-1]
    if isinstance(vector, list) and len(vector) == 3 and not any(isinstance(x, list) for x in vector):
        return _to_string(vector[0]), _to_string(vector[1]), _to_string(vector[2])

    if len(value) == 3 and not any(isinstance(x, list) for x in value):
        return _to_string(value[0]), _to_string(value[1]), _to_string(value[2])

    return "", "", ""


def _rotational_constants(svpd_neutral: dict[str, Any], svp_neutral: dict[str, Any]) -> tuple[str, str, str]:
    values = _last_vector3(svpd_neutral.get("rotconsts"))
    if any(values):
        return values
    return _last_vector3(svp_neutral.get("rotconsts"))


def _isotropic_polarizability(neutral: dict[str, Any]) -> str:
    polarizabilities = neutral.get("polarizabilities", "")
    if _is_missing(polarizabilities):
        return ""

    tensor = polarizabilities
    if isinstance(polarizabilities, list) and polarizabilities:
        tensor = polarizabilities[0]

    # Common cclib-style 3x3 tensor.
    if (
        isinstance(tensor, list)
        and len(tensor) >= 3
        and all(isinstance(row, list) and len(row) >= 3 for row in tensor[:3])
    ):
        xx = _to_float(tensor[0][0])
        yy = _to_float(tensor[1][1])
        zz = _to_float(tensor[2][2])
        if xx is not None and yy is not None and zz is not None:
            return _format_float((xx + yy + zz) / 3.0)

    # Fallback for flattened symmetric tensor order: xx, xy, yy, xz, yz, zz.
    if isinstance(tensor, list) and len(tensor) >= 6:
        xx = _to_float(tensor[0])
        yy = _to_float(tensor[2])
        zz = _to_float(tensor[5])
        if xx is not None and yy is not None and zz is not None:
            return _format_float((xx + yy + zz) / 3.0)

    return ""


def _vibration_summary(neutral: dict[str, Any]) -> tuple[str, str]:
    values = neutral.get("vibfreqs", [])
    if not isinstance(values, list) or not values:
        return "", ""

    numbers = [x for x in (_to_float(v) for v in values) if x is not None]
    if not numbers:
        return "", ""

    lowest = min(numbers)
    n_imaginary = sum(1 for x in numbers if x < 0.0)
    return _format_float(lowest), str(n_imaginary)


def _numeric_trajectory_keys(trajectory: dict[str, Any]) -> list[int]:
    keys: list[int] = []
    for key in trajectory.keys():
        try:
            keys.append(int(key))
        except (TypeError, ValueError):
            continue
    keys.sort()
    return keys


def _trajectory_step_count(neutral: dict[str, Any]) -> str:
    trajectory = neutral.get("trajectory", {})
    if not isinstance(trajectory, dict):
        return ""
    try:
        value = int(trajectory.get("number of conformers"))
    except (TypeError, ValueError):
        return ""
    return str(value) if value > 0 else ""


def _final_force_summary(neutral: dict[str, Any]) -> tuple[str, str]:
    trajectory = neutral.get("trajectory", {})
    if not isinstance(trajectory, dict) or not trajectory:
        return "", ""

    numeric_keys = _numeric_trajectory_keys(trajectory)
    if not numeric_keys:
        return "", ""

    final_step = trajectory.get(str(numeric_keys[-1]), {})
    if not isinstance(final_step, dict):
        return "", ""

    forces = final_step.get("force", [])
    if not isinstance(forces, list) or not forces:
        return "", ""

    components: list[float] = []
    for vector in forces:
        if not isinstance(vector, list):
            continue
        for component in vector:
            number = _to_float(component)
            if number is not None:
                components.append(number)

    if not components:
        return "", ""

    max_abs = max(abs(x) for x in components)
    rms = math.sqrt(sum(x * x for x in components) / len(components))
    return _format_float(max_abs), _format_float(rms)


def _calculation_success(*neutrals: dict[str, Any]) -> str:
    values: list[bool] = []
    for neutral in neutrals:
        if not isinstance(neutral, dict):
            continue
        metadata = neutral.get("metadata", {})
        if not isinstance(metadata, dict):
            continue
        if "success" in metadata:
            values.append(bool(metadata["success"]))
    if not values:
        return ""
    return "true" if all(values) else "false"


def _functional(*neutrals: dict[str, Any]) -> str:
    for neutral in neutrals:
        if not isinstance(neutral, dict):
            continue
        metadata = neutral.get("metadata", {})
        if isinstance(metadata, dict):
            value = metadata.get("functional", "")
            if not _is_missing(value):
                return _to_string(value)
    return "wB97X-D"


def _excited_state_columns(neutral: dict[str, Any]) -> tuple[list[str], list[str], list[str], list[str], list[str]]:
    etsyms = neutral.get(ETSYMS_KEY, [])
    etenergies = neutral.get(ETENERGIES_KEY, [])
    etoscs = neutral.get(ETOSCS_KEY, [])

    if not isinstance(etsyms, list):
        etsyms = []
    if not isinstance(etenergies, list):
        etenergies = []
    if not isinstance(etoscs, list):
        etoscs = []

    singlet_energy_ev: list[str] = []
    singlet_wavelength_nm: list[str] = []
    singlet_osc_strength: list[str] = []
    triplet_energy_ev: list[str] = []
    triplet_wavelength_nm: list[str] = []

    for idx, sym in enumerate(etsyms):
        label = str(sym).strip().lower()
        energy_hartree = etenergies[idx] if idx < len(etenergies) else ""
        energy_ev = _hartree_to_ev_string(energy_hartree)
        wavelength_nm = _wavelength_nm_from_ev_string(energy_ev)
        osc = _to_string(etoscs[idx]) if idx < len(etoscs) else ""

        if label.startswith("singlet"):
            if len(singlet_energy_ev) < N_EXCITED:
                singlet_energy_ev.append(energy_ev)
                singlet_wavelength_nm.append(wavelength_nm)
                singlet_osc_strength.append(osc)
        elif label.startswith("triplet"):
            if len(triplet_energy_ev) < N_EXCITED:
                triplet_energy_ev.append(energy_ev)
                triplet_wavelength_nm.append(wavelength_nm)

    def pad(values: list[str]) -> list[str]:
        return values + [""] * (N_EXCITED - len(values))

    return (
        pad(singlet_energy_ev),
        pad(singlet_wavelength_nm),
        pad(singlet_osc_strength),
        pad(triplet_energy_ev),
        pad(triplet_wavelength_nm),
    )


def _cid_block(data: dict[str, Any], cid: str) -> dict[str, Any]:
    block = data.get(cid, {})
    if isinstance(block, dict) and block:
        return block
    if len(data) == 1:
        only_value = next(iter(data.values()))
        if isinstance(only_value, dict):
            return only_value
    return {}


# ── Topology-match classification ─────────────────────────────────────────────
def _strip_h_from_formula(formula: str) -> str:
    """Remove all H counts from a Hill-system formula. e.g. 'C9H8O4' -> 'C9O4'.

    Only the explicit 'H<count>' segment is removed; element symbols starting
    with 'H' (He, Hf, Hg, Ho, Hs) are unaffected because the regex requires the
    H to be followed by digits or a position where H-as-a-count is unambiguous.
    The Hill convention places H immediately after C (or first if no C) without
    a following uppercase letter, so 'H\\d*' matches the H-count segment safely.
    """
    return _FORMULA_H_RE.sub("", formula)


def _inchi_layers(inchi: str) -> dict[str, str]:
    """Parse an InChI string into its layer dict.

    Returns a dict whose keys are layer prefix characters ('formula' for the
    chemical formula layer, 'c' for connectivity, 'h' for hydrogen, 'q' for
    charge, 'p' for protonation, 't','m','s','b' for stereo, 'i' for isotope).
    Missing layers map to absent keys; layers with no body map to empty
    strings. Returns an empty dict if the input does not look like an InChI.
    """
    if not inchi or not inchi.startswith("InChI="):
        return {}
    parts = inchi.split("/")
    if len(parts) < 2:
        return {}
    out: dict[str, str] = {"formula": parts[1]}
    for part in parts[2:]:
        if not part:
            continue
        out[part[0]] = part[1:] if len(part) > 1 else ""
    return out


def _heavy_atom_skeleton_key(inchi: str) -> tuple[str, str] | None:
    """Return (formula-without-H, c-layer) tuple, or None on parse failure.

    Two molecules with the same skeleton key share heavy-atom composition and
    heavy-atom connectivity, regardless of where the hydrogens sit or what
    formal charges are assigned. Single-atom molecules have an empty c-layer.
    """
    layers = _inchi_layers(inchi)
    formula = layers.get("formula")
    if not formula:
        return None
    return (_strip_h_from_formula(formula), layers.get("c", ""))


def _get_tautomer_enumerator() -> Any:
    """Return a per-process RDKit TautomerEnumerator singleton, or None."""
    global _TAUTOMER_ENUMERATOR
    if _TAUTOMER_ENUMERATOR is None and _RDKIT_AVAILABLE:
        _TAUTOMER_ENUMERATOR = _RD_Std.TautomerEnumerator()
    return _TAUTOMER_ENUMERATOR


def _rdkit_canonical_tautomer_smiles(smiles: str) -> str | None:
    """Return RDKit canonical-tautomer SMILES, or None on any failure.

    A None return value can mean: RDKit unavailable, empty input, parser
    rejected the SMILES, tautomer enumeration failed, or the molecule
    contains atoms RDKit cannot handle. Callers should treat None as
    'cannot decide' rather than 'definitely different'.
    """
    if not _RDKIT_AVAILABLE or not smiles:
        return None
    try:
        mol = _RD_Chem.MolFromSmiles(smiles)
        if mol is None:
            return None
        enum = _get_tautomer_enumerator()
        if enum is None:
            return None
        canon = enum.Canonicalize(mol)
        if canon is None:
            return None
        return _RD_Chem.MolToSmiles(canon)
    except Exception:
        return None


def _classify_topology_match(
    pubchem_inchi: str,
    pubchem_inchikey: str,
    pubchem_smiles: str,
    svp_inchi: str,
    svp_inchikey: str,
    svp_smiles: str,
) -> str:
    """Classify whether the SVP-regenerated identifiers describe the same
    chemical species as the original PubChem identifiers.

    Tier ladder, from strictest to loosest:

      STRICT              full InChIKey match (incl. stereo, isotope, charge)
      TAUTOMER_INCHI      InChIKey first-block match (mobile-H normalized
                          by standard InChI rules)
      TAUTOMER_RDKIT      RDKit canonical-tautomer SMILES match (catches H
                          positions that standard InChI does not absorb;
                          requires RDKit, otherwise this tier is skipped)
      SKELETON            heavy-atom composition + connectivity preserved,
                          but H positions or charges differ beyond what the
                          previous tiers absorb (zwitterion formation,
                          unusual prototropy, etc.)
      REARRANGED          heavy-atom composition preserved, connectivity
                          changed (ring opening/closure, sigmatropic shift,
                          bond formation/breaking)
      COMPOSITION_CHANGED heavy-atom composition itself changed (very rare;
                          usually indicates a serious problem such as atom
                          loss during optimization)
      MISSING             one or more identifiers absent, cannot classify
      PARSE_ERROR         RDKit was needed but parsing or canonicalization
                          failed (we still attempt SKELETON before falling
                          back to PARSE_ERROR)
    """
    # MISSING: cannot reach any conclusion without both InChIKeys.
    if not pubchem_inchikey or not svp_inchikey:
        return TOPOLOGY_MISSING

    # Tier 1: full InChIKey identity.
    if pubchem_inchikey == svp_inchikey:
        return TOPOLOGY_STRICT

    # Tier 2: first-block (skeleton + mobile-H) identity.
    # Block 1 (first 14 chars) hashes formula + c-layer + h-layer.
    if len(pubchem_inchikey) >= 14 and len(svp_inchikey) >= 14:
        if pubchem_inchikey[:14] == svp_inchikey[:14]:
            return TOPOLOGY_TAUTOMER_INCHI

    # Tier 3: RDKit canonical-tautomer SMILES match (optional). Only attempted
    # when RDKit is available and both SMILES are present. Failure here is not
    # fatal — we still try the skeleton tiers below.
    rdkit_used_but_failed = False
    if _RDKIT_AVAILABLE and pubchem_smiles and svp_smiles:
        canon_p = _rdkit_canonical_tautomer_smiles(pubchem_smiles)
        canon_s = _rdkit_canonical_tautomer_smiles(svp_smiles)
        if canon_p is not None and canon_s is not None:
            if canon_p == canon_s:
                return TOPOLOGY_TAUTOMER_RDKIT
        else:
            rdkit_used_but_failed = True

    # Tier 4 / 5 / 6: heavy-atom skeleton comparison via InChI layer parsing.
    p_skel = _heavy_atom_skeleton_key(pubchem_inchi)
    s_skel = _heavy_atom_skeleton_key(svp_inchi)
    if p_skel is not None and s_skel is not None:
        if p_skel == s_skel:
            return TOPOLOGY_SKELETON
        if p_skel[0] == s_skel[0]:
            return TOPOLOGY_REARRANGED
        return TOPOLOGY_COMPOSITION_CHANGED

    # Could not parse one or both InChIs to do a skeleton comparison.
    if rdkit_used_but_failed:
        return TOPOLOGY_PARSE_ERROR
    return TOPOLOGY_MISSING


# ── Row extraction ─────────────────────────────────────────────────────────────
def extract_row(cid: str, data: dict[str, Any]) -> list[str]:
    cid_block = _cid_block(data, cid)

    pubchem = cid_block.get(PUBCHEM_KEY, {})
    if not isinstance(pubchem, dict):
        pubchem = {}

    svp_method = cid_block.get(METHOD_KEY_SVP, {})
    svpd_method = cid_block.get(METHOD_KEY_SVPD, {})
    if not isinstance(svp_method, dict):
        svp_method = {}
    if not isinstance(svpd_method, dict):
        svpd_method = {}

    svp_neutral = svp_method.get(NEUTRAL_KEY, {})
    svpd_neutral = svpd_method.get(NEUTRAL_KEY, {})
    if not isinstance(svp_neutral, dict):
        svp_neutral = {}
    if not isinstance(svpd_neutral, dict):
        svpd_neutral = {}

    neutral_energy = _total_energy(svpd_neutral)
    if _is_missing(neutral_energy):
        neutral_energy = _total_energy(svp_neutral)

    alpha_homo, alpha_lumo, alpha_gap = _frontier_orbitals(svpd_neutral, ALPHA_KEY, 0)
    beta_homo, beta_lumo, beta_gap = _frontier_orbitals(svpd_neutral, BETA_KEY, 1)

    rot_a, rot_b, rot_c = _rotational_constants(svpd_neutral, svp_neutral)
    lowest_vib, n_imaginary = _vibration_summary(svp_neutral)
    max_force, rms_force = _final_force_summary(svp_neutral)
    trajectory_steps = _trajectory_step_count(svp_neutral)
    cation_status, cation_energy = _charged_species_summary(svpd_method, CATION_KEY)
    anion_status, anion_energy = _charged_species_summary(svpd_method, ANION_KEY)

    (
        singlet_energy_ev,
        singlet_wavelength_nm,
        singlet_osc_strength,
        triplet_energy_ev,
        triplet_wavelength_nm,
    ) = _excited_state_columns(svpd_neutral)

    pubchem_smiles_value = _to_string(pubchem.get(PUBCHEM_SMILES_KEY, ""))
    pubchem_inchi_value = _to_string(pubchem.get(PUBCHEM_INCHI_KEY, ""))
    pubchem_inchikey_value = _to_string(pubchem.get(PUBCHEM_INCHIKEY_KEY, ""))
    svp_inchi_value = _to_string(svp_neutral.get("inchi", ""))
    svp_inchikey_value = _to_string(svp_neutral.get("inchikey", ""))
    svp_canonical_smiles_value = _to_string(svp_neutral.get("canonical smiles", ""))

    topology_match_level = _classify_topology_match(
        pubchem_inchi_value,
        pubchem_inchikey_value,
        pubchem_smiles_value,
        svp_inchi_value,
        svp_inchikey_value,
        svp_canonical_smiles_value,
    )

    row = [
        cid,
        _to_string(pubchem.get(PUBCHEM_FORMULA_KEY, "")),
        pubchem_smiles_value,
        pubchem_inchi_value,
        pubchem_inchikey_value,
        _to_string(svp_neutral.get("formula", "")),
        svp_inchi_value,
        svp_inchikey_value,
        svp_canonical_smiles_value,
        topology_match_level,
        _to_string(_first_present(svp_neutral.get("molecular weight", ""), pubchem.get(PUBCHEM_MW_KEY, ""))),
        _to_string(_first_present(svp_neutral.get("exactmass", ""), pubchem.get(PUBCHEM_EXACT_MASS_KEY, ""))),
        _to_string(_first_present(svpd_neutral.get("natom", ""), svp_neutral.get("natom", ""))),
        _to_string(pubchem.get(PUBCHEM_HEAVY_ATOM_COUNT_KEY, "")),
        _to_string(_first_present(svpd_neutral.get("charge", ""), svp_neutral.get("charge", ""))),
        _to_string(_first_present(svpd_neutral.get("mult", ""), svp_neutral.get("mult", ""))),
        _to_string(neutral_energy),
        alpha_homo,
        alpha_lumo,
        alpha_gap,
        beta_homo,
        beta_lumo,
        beta_gap,
        _to_string(_first_present(svpd_neutral.get("total dipole moment", ""), svp_neutral.get("total dipole moment", ""))),
        _isotropic_polarizability(svp_neutral),
        rot_a,
        rot_b,
        rot_c,
        _to_string(svp_neutral.get("zpve", "")),
        _to_string(svp_neutral.get("enthalpy", "")),
        _to_string(svp_neutral.get("freeenergy", "")),
        _to_string(svp_neutral.get("entropy", "")),
        _ionization_potential(svpd_method, neutral_energy),
        _electron_affinity(svpd_method, neutral_energy),
        cation_status,
        cation_energy,
        anion_status,
        anion_energy,
        lowest_vib,
        n_imaginary,
        max_force,
        rms_force,
        trajectory_steps,
        *singlet_energy_ev,
        *singlet_wavelength_nm,
        *singlet_osc_strength,
        *triplet_energy_ev,
        *triplet_wavelength_nm,
        _calculation_success(svp_neutral, svpd_neutral),
        _functional(svpd_neutral, svp_neutral),
        PRIMARY_BASIS,
        _to_string(_first_present(svpd_neutral.get("nbasis", ""), svp_neutral.get("nbasis", ""))),
        _to_string(_first_present(svpd_neutral.get("nmo", ""), svp_neutral.get("nmo", ""))),
    ]

    if len(row) != len(CSV_HEADER):
        raise RuntimeError(f"internal column mismatch: row={len(row)} header={len(CSV_HEADER)}")
    return row


def error_row(cid: str, err: str) -> list[str]:
    row = [""] * len(CSV_HEADER)
    row[HEADER_INDEX["compound_id"]] = cid
    row[HEADER_INDEX["calculation_success"]] = err
    return row


# ── Prefetch thread ────────────────────────────────────────────────────────────
def prefetcher_fn(prefetch_q: _queue.Queue, done_event: threading.Event) -> None:
    """Warm the OS page cache by reading each .tar as raw bytes and discarding."""
    while not done_event.is_set():
        try:
            tar_path = prefetch_q.get(timeout=1.0)
        except _queue.Empty:
            continue
        if tar_path is None:
            return
        try:
            with open(tar_path, "rb") as fh:
                fh.read()
        except OSError:
            pass


# ── Worker process ─────────────────────────────────────────────────────────────
def worker_fn(work_q: mp.Queue, result_q: mp.Queue) -> None:
    """
    Receive (_TAG_FILE, tar_path, tar_bytes | Exception).
    Open tar in memory, iterate .gas.json.xz members, and send CSV rows.
    """
    while True:
        item = work_q.get()

        if item is _WORKER_SENTINEL:
            result_q.put(_WORKER_SENTINEL)
            return

        tag = item[0]
        if tag == _TAG_DONE:
            result_q.put(item)
            continue

        _, tar_path, payload = item

        if isinstance(payload, BaseException):
            err = f"ERROR:{type(payload).__name__}:{payload}"
            result_q.put((_TAG_ROW, tar_path, error_row("", err)))
            result_q.put((_TAG_DONE, tar_path, 1))
            continue

        n_rows = 0
        try:
            with tarfile.open(fileobj=io.BytesIO(payload), mode="r:") as tf:
                for member in tf.getmembers():
                    if not member.name.endswith(".gas.json.xz"):
                        continue
                    cid = os.path.basename(member.name).split(".", 1)[0]
                    try:
                        extracted = tf.extractfile(member)
                        if extracted is None:
                            raise OSError(f"could not extract member: {member.name}")
                        raw_xz = extracted.read()
                        data = json.loads(lzma.decompress(raw_xz))
                        row = extract_row(cid, data)
                        result_q.put((_TAG_ROW, tar_path, row))
                    except lzma.LZMAError as exc:
                        result_q.put((_TAG_ROW, tar_path, error_row(cid, f"ERROR:LZMAError:{exc}")))
                    except json.JSONDecodeError as exc:
                        result_q.put((_TAG_ROW, tar_path, error_row(cid, f"ERROR:JSONDecodeError:{exc}")))
                    except Exception as exc:  # noqa: BLE001
                        result_q.put((_TAG_ROW, tar_path, error_row(cid, f"ERROR:{type(exc).__name__}:{exc}")))
                    n_rows += 1
        except tarfile.TarError as exc:
            result_q.put((_TAG_ROW, tar_path, error_row("", f"ERROR:TarError:{exc}")))
            n_rows = 1
        except Exception as exc:  # noqa: BLE001
            result_q.put((_TAG_ROW, tar_path, error_row("", f"ERROR:{type(exc).__name__}:{exc}")))
            n_rows = 1

        result_q.put((_TAG_DONE, tar_path, n_rows))


# ── Shared progress state ──────────────────────────────────────────────────────
class ProgressState:
    def __init__(self) -> None:
        self._lock = threading.Lock()
        self.written = 0
        self.errors = 0
        self.missing = 0
        self.filtered = 0

    def record_filtered(self) -> None:
        with self._lock:
            self.filtered += 1

    def record(self, row: list[str]) -> None:
        with self._lock:
            self.written += 1
            success = row[HEADER_INDEX["calculation_success"]]
            if success.startswith("ERROR:"):
                self.errors += 1
                return

            total_energy = row[HEADER_INDEX["total_energy_hartree"]]
            alpha_homo = row[HEADER_INDEX["alpha_homo_hartree"]]
            alpha_gap = row[HEADER_INDEX["alpha_gap_hartree"]]
            if total_energy == "" and alpha_homo == "" and alpha_gap == "":
                self.missing += 1

    def snapshot(self) -> tuple[int, int, int, int]:
        with self._lock:
            return self.written, self.errors, self.missing, self.filtered


# ── Filename canonicalization ──────────────────────────────────────────────────
def tar_key(path: str) -> str:
    """
    Return the canonical Compound_* key for checkpointing.

    Handles both:
      Compound_000000000001_000000025000.tar
      Compound_000000000001_000000025000.<hash>.tar
    """
    name = os.path.basename(path)
    if name.endswith(".tar"):
        name = name[:-4]
    return name.split(".", 1)[0]


# ── Checkpoint helpers ─────────────────────────────────────────────────────────
def load_checkpoint(ckpt_path: str) -> set[str]:
    completed: set[str] = set()
    if not os.path.exists(ckpt_path):
        return completed
    try:
        with open(ckpt_path, "r", encoding="utf-8") as fh:
            for line in fh:
                line = line.rstrip("\n").strip()
                if line:
                    completed.add(tar_key(line))
        print(
            f"[checkpoint] Loaded {len(completed):,} completed tars from {ckpt_path}",
            file=sys.stderr,
        )
    except OSError as exc:
        print(f"[checkpoint] WARNING: could not read {ckpt_path}: {exc}", file=sys.stderr)
    return completed


def validate_existing_output(output_csv: str, append_anyway: bool) -> None:
    if not os.path.exists(output_csv) or os.path.getsize(output_csv) == 0:
        return
    if append_anyway:
        return

    try:
        with open(output_csv, "r", newline="", encoding="utf-8") as fh:
            reader = csv.reader(fh)
            existing_header = next(reader, None)
    except OSError as exc:
        print(f"ERROR: cannot read existing output CSV: {output_csv}: {exc}", file=sys.stderr)
        sys.exit(1)

    if existing_header != CSV_HEADER:
        print(
            "ERROR: existing output CSV header does not match this script.\n"
            f"       output_csv        : {output_csv}\n"
            f"       existing columns  : {len(existing_header) if existing_header else 0}\n"
            f"       expected columns  : {len(CSV_HEADER)}\n"
            "       Use a new output path, delete the old CSV, or pass --append-anyway if you really want mixed schemas.",
            file=sys.stderr,
        )
        sys.exit(1)


# ── Writer thread ──────────────────────────────────────────────────────────────
def writer_fn(
    result_q: mp.Queue,
    output_csv: str,
    ckpt_path: str,
    n_workers: int,
    progress: ProgressState,
    done_event: threading.Event,
    require_real_frequencies: bool = False,
) -> None:
    sentinels = 0
    tar_consumed: dict[str, int] = defaultdict(int)
    tar_expected: dict[str, int] = {}
    is_new_file = not os.path.exists(output_csv) or os.path.getsize(output_csv) == 0
    checkpointed: set[str] = set()

    def maybe_checkpoint(ckpt_fh, tar_path: str) -> None:
        expected = tar_expected.get(tar_path)
        if expected is None:
            return
        if tar_consumed[tar_path] != expected:
            return
        key = tar_key(tar_path)
        if key in checkpointed:
            return
        ckpt_fh.write(key + "\n")
        ckpt_fh.flush()
        os.fsync(ckpt_fh.fileno())
        checkpointed.add(key)
        print(f"[checkpoint] Recorded: {key} ({expected:,} rows)", file=sys.stderr, flush=True)

    try:
        ckpt_fh = open(ckpt_path, "a", encoding="utf-8")
    except OSError as exc:
        print(f"[writer] FATAL: cannot open {ckpt_path}: {exc}", file=sys.stderr)
        done_event.set()
        return

    try:
        with open(output_csv, "a", newline="", encoding="utf-8") as csv_fh:
            writer = csv.writer(csv_fh)
            if is_new_file:
                writer.writerow(CSV_HEADER)

            while sentinels < n_workers:
                item = result_q.get()

                if item is _WORKER_SENTINEL:
                    sentinels += 1
                    continue

                tag = item[0]

                if tag == _TAG_DONE:
                    _, tar_path, n_rows = item
                    tar_expected[tar_path] = n_rows
                    maybe_checkpoint(ckpt_fh, tar_path)
                    continue

                if tag != _TAG_ROW:
                    continue

                _, tar_path, row = item
                tar_consumed[tar_path] += 1
                if (require_real_frequencies and
                        row[HEADER_INDEX["num_imaginary_frequencies"]] != "0"):
                    progress.record_filtered()
                    maybe_checkpoint(ckpt_fh, tar_path)
                    continue

                writer.writerow(row)
                progress.record(row)
                maybe_checkpoint(ckpt_fh, tar_path)
    finally:
        ckpt_fh.close()

    done_event.set()


# ── Progress printer thread ────────────────────────────────────────────────────
def progress_printer_fn(
    progress: ProgressState,
    reader_state: dict[str, Any],
    reader_lock: threading.Lock,
    start_time: float,
    interval_sec: float,
    done_event: threading.Event,
) -> None:
    prev_written = 0
    prev_bytes = 0
    prev_time = start_time

    while not done_event.wait(timeout=interval_sec):
        now = time.monotonic()
        elapsed = now - start_time

        written, errors, missing, filtered = progress.snapshot()

        with reader_lock:
            current_tar = reader_state.get("current_tar", "—")
            queued = reader_state.get("queued", 0)
            bytes_read = reader_state.get("bytes_read", 0)
            skipped_tars = reader_state.get("skipped_tars", 0)
            prefetch_tar = reader_state.get("prefetch_tar", "")

        delta_written = written - prev_written
        delta_bytes = bytes_read - prev_bytes
        delta_time = now - prev_time

        mol_per_min = delta_written / delta_time * 60.0 if delta_time > 0 else 0.0
        mb_per_sec = delta_bytes / delta_time / 1_048_576 if delta_time > 0 else 0.0

        prev_written = written
        prev_bytes = bytes_read
        prev_time = now

        skip_info = f"  skipped={skipped_tars:,}" if skipped_tars > 0 else ""
        prefetch_info = f"  prefetch: {tar_key(prefetch_tar)}" if prefetch_tar else ""

        print(
            f"[{_fmt_elapsed(elapsed)}] "
            f"READING: {tar_key(current_tar):<36s} | "
            f"queued={queued:>6,d}  written={written:>9,d}  "
            f"errors={errors:>5,d}  missing={missing:>6,d}  filtered={filtered:>6,d} | "
            f"{mol_per_min:>9,.0f} mol/min  {mb_per_sec:>6.1f} MB/s"
            f"{skip_info}{prefetch_info}",
            file=sys.stderr,
            flush=True,
        )


def _fmt_elapsed(sec: float) -> str:
    h = int(sec) // 3600
    m = (int(sec) % 3600) // 60
    s = int(sec) % 60
    return f"{h:02d}:{m:02d}:{s:02d}"


# ── Reader ─────────────────────────────────────────────────────────────────────
def run_reader(
    input_root: str,
    sort_tars: bool,
    work_q: mp.Queue,
    n_workers: int,
    reader_state: dict[str, Any],
    reader_lock: threading.Lock,
    completed_set: set[str],
    prefetch_q: _queue.Queue,
    prefetch_ahead: int,
) -> int:
    n_queued = 0

    with os.scandir(input_root) as it:
        tar_paths = [
            entry.path
            for entry in it
            if entry.is_file() and entry.name.startswith("Compound_") and entry.name.endswith(".tar")
        ]
    if sort_tars:
        tar_paths.sort()

    pending = [path for path in tar_paths if tar_key(path) not in completed_set]
    n_skipped = len(tar_paths) - len(pending)
    with reader_lock:
        reader_state["skipped_tars"] = n_skipped

    for path in pending[:prefetch_ahead]:
        prefetch_q.put(path)
        with reader_lock:
            reader_state["prefetch_tar"] = path

    for idx, tar_path in enumerate(pending):
        next_idx = idx + prefetch_ahead
        if next_idx < len(pending):
            next_tar = pending[next_idx]
            prefetch_q.put(next_tar)
            with reader_lock:
                reader_state["prefetch_tar"] = next_tar

        with reader_lock:
            reader_state["current_tar"] = tar_path

        try:
            with open(tar_path, "rb") as fh:
                tar_bytes = fh.read()
            work_q.put((_TAG_FILE, tar_path, tar_bytes))
            n_queued += 1
            with reader_lock:
                reader_state["queued"] = n_queued
                reader_state["bytes_read"] += len(tar_bytes)
        except OSError as exc:
            work_q.put((_TAG_FILE, tar_path, exc))
            n_queued += 1
            with reader_lock:
                reader_state["queued"] = n_queued

    for _ in range(n_workers):
        work_q.put(_WORKER_SENTINEL)

    with reader_lock:
        reader_state["current_tar"] = "(reader finished)"
        reader_state["prefetch_tar"] = ""
        reader_state["queued"] = n_queued

    print(f"[reader] Done. queued={n_queued:,}  skipped_tars={n_skipped:,}", file=sys.stderr, flush=True)
    return n_queued


# ── CLI ────────────────────────────────────────────────────────────────────────
def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Extract ML-ready PubChemQC scalar properties from Compound_*.tar files.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("input_root", help="Directory containing Compound_*.tar files")
    parser.add_argument("output_csv", help="Output CSV path")
    parser.add_argument(
        "--workers",
        type=int,
        default=max(1, (os.cpu_count() or 4) - 1),
        help="Worker processes for tarfile + lzma + json extraction",
    )
    parser.add_argument(
        "--queue-size",
        type=int,
        default=8,
        help="Max tar files buffered in the work queue; each can be large",
    )
    parser.add_argument(
        "--progress-interval",
        type=float,
        default=10.0,
        help="Progress print interval in seconds",
    )
    parser.add_argument(
        "--sort-tars",
        action="store_true",
        help="Process Compound_*.tar files in lexicographic order",
    )
    parser.add_argument(
        "--prefetch-ahead",
        type=int,
        default=PREFETCH_AHEAD,
        help="Number of .tar files to prefetch into the page cache ahead of the reader",
    )
    parser.add_argument(
        "--checkpoint",
        type=str,
        default=None,
        help="Checkpoint file path; default is <output_csv>.ckpt",
    )
    parser.add_argument(
        "--ignore-checkpoint",
        action="store_true",
        help="Ignore existing checkpoint and process all tars from scratch",
    )
    parser.add_argument(
        "--append-anyway",
        action="store_true",
        help="Append even if the existing CSV header differs; normally this should not be used",
    )
    parser.add_argument(
        "--require-real-frequencies",
        action="store_true",
        help="Write only rows with num_imaginary_frequencies == 0, i.e. optimized local minima",
    )
    return parser


# ── Main ───────────────────────────────────────────────────────────────────────
def main() -> None:
    args = build_parser().parse_args()
    input_root = os.path.abspath(args.input_root)
    output_csv = os.path.abspath(args.output_csv)
    ckpt_path = os.path.abspath(args.checkpoint if args.checkpoint else output_csv + ".ckpt")

    if not os.path.isdir(input_root):
        print(f"ERROR: not a directory: {input_root}", file=sys.stderr)
        sys.exit(1)

    out_parent = os.path.dirname(output_csv)
    if out_parent and not os.path.isdir(out_parent):
        print(f"ERROR: output parent dir does not exist: {out_parent}", file=sys.stderr)
        sys.exit(1)

    validate_existing_output(output_csv, args.append_anyway)

    if args.ignore_checkpoint:
        completed_set: set[str] = set()
        print("[checkpoint] --ignore-checkpoint: starting from scratch.", file=sys.stderr)
    else:
        completed_set = load_checkpoint(ckpt_path)

    n_workers = args.workers
    if n_workers < 1:
        print("ERROR: --workers must be >= 1", file=sys.stderr)
        sys.exit(1)

    prefetch_ahead = max(0, args.prefetch_ahead)

    print(
        f"[main] input_root        : {input_root}\n"
        f"[main] output_csv        : {output_csv}\n"
        f"[main] checkpoint        : {ckpt_path}\n"
        f"[main] already_completed : {len(completed_set):,} tars\n"
        f"[main] workers           : {n_workers}\n"
        f"[main] queue_size        : {args.queue_size} tars\n"
        f"[main] prefetch_ahead    : {prefetch_ahead}\n"
        f"[main] progress_interval : {args.progress_interval}s\n"
        f"[main] sort_tars         : {args.sort_tars}\n"
        f"[main] real_freq_only    : {args.require_real_frequencies}\n"
        f"[main] output columns    : {len(CSV_HEADER)}\n"
        f"[main] primary basis     : {PRIMARY_BASIS}\n"
        f"[main] thermochem basis  : {THERMOCHEM_BASIS}\n"
        f"[main] rdkit             : {'available (TAUTOMER_RDKIT enabled)' if _RDKIT_AVAILABLE else 'absent (TAUTOMER_RDKIT skipped)'}",
        file=sys.stderr,
    )

    available_methods = mp.get_all_start_methods()
    start_method = "fork" if "fork" in available_methods else available_methods[0]
    ctx = mp.get_context(start_method)

    work_q = ctx.Queue(maxsize=args.queue_size)
    result_q = ctx.Queue(maxsize=max(1000, args.queue_size * 200))

    progress = ProgressState()
    done_event = threading.Event()
    reader_lock = threading.Lock()
    reader_state: dict[str, Any] = {
        "current_tar": "(not started)",
        "prefetch_tar": "",
        "queued": 0,
        "bytes_read": 0,
        "skipped_tars": len(completed_set),
    }

    prefetch_q = _queue.Queue(maxsize=prefetch_ahead + 2)
    prefetch_done = threading.Event()
    prefetch_thread = threading.Thread(
        target=prefetcher_fn,
        args=(prefetch_q, prefetch_done),
        daemon=True,
    )
    prefetch_thread.start()

    workers: list[mp.Process] = []
    for _ in range(n_workers):
        proc = ctx.Process(target=worker_fn, args=(work_q, result_q), daemon=True)
        proc.start()
        workers.append(proc)

    writer_thread = threading.Thread(
        target=writer_fn,
        args=(result_q, output_csv, ckpt_path, n_workers, progress, done_event, args.require_real_frequencies),
        daemon=True,
    )
    writer_thread.start()

    start_time = time.monotonic()
    printer_thread = threading.Thread(
        target=progress_printer_fn,
        args=(progress, reader_state, reader_lock, start_time, args.progress_interval, done_event),
        daemon=True,
    )
    printer_thread.start()

    n_queued = run_reader(
        input_root,
        args.sort_tars,
        work_q,
        n_workers,
        reader_state,
        reader_lock,
        completed_set,
        prefetch_q,
        prefetch_ahead,
    )

    prefetch_q.put(None)
    prefetch_done.set()
    prefetch_thread.join()

    for proc in workers:
        proc.join()

    writer_thread.join()
    printer_thread.join()

    elapsed = time.monotonic() - start_time
    written, errors, missing, filtered = progress.snapshot()
    with reader_lock:
        total_bytes = reader_state.get("bytes_read", 0)
        skipped_tars = reader_state.get("skipped_tars", 0)

    mol_per_min = written / elapsed * 60.0 if elapsed > 0 else 0.0
    avg_mb_per_s = total_bytes / elapsed / 1_048_576 if elapsed > 0 else 0.0

    print(
        f"\n[main] ── Final Summary ────────────────────────\n"
        f"[main] elapsed       : {_fmt_elapsed(elapsed)} ({elapsed:.1f}s)\n"
        f"[main] skipped_tars  : {skipped_tars:>12,}  (from checkpoint)\n"
        f"[main] queued        : {n_queued:>12,}\n"
        f"[main] written       : {written:>12,}\n"
        f"[main] errors        : {errors:>12,}\n"
        f"[main] missing       : {missing:>12,}\n"        f"[main] filtered      : {filtered:>12,}\n"

        f"[main] bytes_read    : {total_bytes:>12,}  ({total_bytes / 1_073_741_824:.2f} GB)\n"
        f"[main] avg speed     : {mol_per_min:>12,.0f} mol/min  {avg_mb_per_s:.1f} MB/s\n"
        f"[main] checkpoint    : {ckpt_path}\n"
        f"[main] output        : {output_csv}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
