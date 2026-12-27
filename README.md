# PubChemQC wB97X-D dataset: calculation, extraction and validation code

Code for the PubChemQC wB97X-D/def2-SVPD//wB97X-D/def2-SVP dataset, release
1.0.0: optimized geometries, harmonic vibrational spectra (infrared and Raman),
the ten lowest singlet and triplet excitations, and vertical ionization
energies and electron affinities of 11,398,933 neutral closed-shell PubChem
molecules, with about 278 million optimization steps carrying energies and
atomic forces.

- CSV tables: Zenodo, https://doi.org/10.5281/zenodo.23749554
- Per-molecule JSON records: Internet Archive, in two items (MD5 checksums in
  `data/ia_json_bundle_md5sums.txt`)
  - CIDs up to 132,000,000, with a MessagePack sample and a copy of the CSV
    tables: https://archive.org/details/pubchemqc-wb97xd_def2svpd_wb97xd_def2svp
  - CIDs from 132,000,001, with an 18-molecule sample bundle:
    https://archive.org/details/pubchemqc-wb97xd_def2svpd_wb97xd_def2svp-part2
- Project page: https://nakatamaho.github.io/pubchemqc.riken.jp/
- Data Descriptor: in preparation for Scientific Data

## Contents

| Directory | Contents |
|---|---|
| `calculation/` | Gaussian 16 job scripts (optimization and frequencies, cation, anion, TD-DFT) |
| `extraction/` | `extract_new.py`: Gaussian outputs to per-molecule MessagePack and JSON records |
| `cclib/` | Patch to upstream cclib used for extraction, and the polarizability fix for release 1.1.0 |
| `scripts/` | Building the CSV tables, checks, figures and numbers of the Data Descriptor (see `scripts/README.md`) |
| `schema/` | JSON Schema of the per-molecule JSON records, with units |
| `data/` | Summary files of the checks reported in the Data Descriptor |
| `docs/` | Plan for release 1.1.0 |

## Workflow

1. Input: PubChem Compound snapshot of 6 November 2020; neutral records with
   an even number of electrons.
2. Initial 3D structures: one from the isomeric SMILES with Open Babel (version
   not recorded) and, where available, the PubChem3D conformer; the one of
   lower GFN2-xTB energy is used.
3. Conformer search with CREST 2.10.2 (xtb 6.3.3) or CREST 2.11 (xtb 6.4.0)
   and GFN2-xTB (`-quick -prop ohess`); the lowest-energy conformer is passed on.
4. Gaussian 16 Rev. C.02 jobs (`calculation/`).
5. Extraction to records (`extraction/`, cclib in `cclib/`).
6. CSV tables and checks (`scripts/`).

## Known issue in release 1.0.0

Only the first element of `polarizabilities` (the 3x3 static polarizability)
is valid; the second element is a parser artefact. The first
hyperpolarizability is not included. See `cclib/README.md` and
`docs/release_1.1.0_plan.md`.

## License

BSD 2-Clause License (see `LICENSE`). cclib is distributed under its own
BSD 3-Clause License. The data are released under CC BY 4.0.

## Credits

- Maho Nakata (RIKEN Cluster for Pioneering Research; Software Technology and
  Artificial Intelligence Research Laboratory, Chiba Institute of Technology)
- Toshiyuki Maeda (Software Technology and Artificial Intelligence Research
  Laboratory, Chiba Institute of Technology)
