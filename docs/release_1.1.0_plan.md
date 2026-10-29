# Release 1.1.0 plan: polarizability fix and first hyperpolarizability

Release 1.0.0 is published with the note in Data Records that only the first
element of `polarizabilities` is valid.

## Problem in 1.0.0

Checked on CID 16292 (raw `000000016292.gas.opt_freq.fchk`, 2026-10-28):

- `polarizabilities[0]` (3x3) equals the fchk `Polarizability` block: correct.
- `polarizabilities[1]` (4x4) equals the first ten values of the fchk
  `Polarizability Derivatives` block. cclib 1.8 `fchkparser.py` matches any line
  starting with `Polarizability`, requests 6 values, and reads two full lines
  (5 values each), giving 10 values that `block_to_matrix` turns into a 4x4
  matrix. The same code is in upstream cclib.
- The fchk `HyperPolarizability` block (10 values) is never parsed.

## Changes for 1.1.0

1. Apply `patches/cclib-1.8-fchk-polarizability.patch` to the cclib used by
   `extract_new.py`. With the patch, `polarizabilities` holds only the 3x3
   static polarizability (tested on CID 16292).
2. Read the first hyperpolarizability with
   `scripts/fchk_hyperpolarizability.py` from each `gas.opt_freq.fchk` and
   store it in a separate field, `hyperpolarizability` (10 values, atomic
   units), in `wB97X-D_def2-SVP/neutral`, rather than as a second element of
   `polarizabilities`. Confirm the component order against the Gaussian
   documentation before release (expected: xxx, xxy, xyy, yyy, xxz, xyz, yyz,
   xzz, yzz, zzz).
3. Add orientation-independent scalars to the CSV tables, because the opt_freq
   jobs ran without `nosymm` and the tensor components refer to Gaussian's
   standard orientation:
   - `beta_vec_au`: norm of the vector part, |beta_i| with
     beta_i = (1/3) sum_j (beta_ijj + beta_jij + beta_jji);
   - `beta_hrs_au`: hyper-Rayleigh scattering invariant,
     sqrt(<beta_ZZZ^2> + <beta_XZZ^2>), from the full tensor.
   Define both formulas, the unit (atomic units) and the reconstruction of the
   full tensor from the 10 components in the release notes, and test them on
   a molecule with a published static beta at a known level.

## Limitations to state in the 1.1.0 documentation

- The hyperpolarizability comes from the wB97X-D/def2-SVP frequency job.
  def2-SVP has no diffuse functions, which beta needs; absolute values are
  expected to be too small and can be unreliable, even in sign, for small
  molecules.
- Values are static (zero frequency), electronic only (no vibrational
  contribution) and gas phase, so they are not directly comparable with
  EFISH or HRS measurements at optical frequencies in solution.
- wB97X-D is a long-range corrected functional, which avoids the large
  overestimation of beta by global hybrids such as B3LYP, but its fixed
  range-separation parameter is not tuned per molecule.
- Recommended use: relative ranking and pre-screening of molecules, and
  features for machine learning; candidates should be recomputed with a
  basis set containing diffuse functions. If possible, report a check on a
  few hundred molecules recomputed with such a basis set (deviation and rank
  correlation).
4. Re-extract the JSON and MessagePack records from the raw outputs, rebuild
   the CSV tables with `build_pubchemqc_csv_sets.py`, and update the JSON
   Schema (`scripts/make_json_schema.py`).
5. Report the parser bug to upstream cclib.

Only the `gas.opt_freq.fchk` files are needed for steps 1 and 2; failed
calculations were not kept, so the molecule set is unchanged.
