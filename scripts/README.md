# Scripts

Scripts that build the released data products from the per-molecule records
and compute the numbers, tables and figures in the manuscript
(`pubchemqc_scidata.tex`). They are cited in the manuscript's Code
Availability section and are meant to be published with the dataset.

All scripts are Python 3. Run any script with `--help` for its full options.

## Data flow

```
Compound_*.tar  (tar archives of <CID>.gas.json.xz records)
   |
   |  extract_csv_tar_inchi_smiles.py
   v
base CSV  (one row per molecule; master collection gs_td_set)
   |
   |  build_pubchemqc_csv_sets.py
   v
five released CSV tables (.csv.xz, MD5 in file name)
   |
   |  aggregate_csv_stats.py, aggregate_koopmans_stats.py,
   |  make_paper_tables.py, make_figures.py, sample_topology_examples.py
   v
counts, tables and figures in the manuscript
```

## 1. Building the released data products

| Script | Input | Output |
|---|---|---|
| `extract_csv_tar_inchi_smiles.py` | Directory of `Compound_*.tar` files | Base CSV with one row per molecule |
| `build_pubchemqc_csv_sets.py` | Base CSV (plain or `.xz`) | The five XZ-compressed CSV tables of the release |
| `extract_opt_xyz.py` | Directory of `Compound_*.tar` files | One XYZ file per molecule with the optimized geometry |
| `read_msgpack_record.py` | One `<CID>.gas.msgpack.xz` record | Decoded record with arrays reshaped (`mocoeffs`, `aooverlaps`, `atomcoords`, `hessian`) |

**`extract_csv_tar_inchi_smiles.py`** reads every `.gas.json.xz` record in
the tar archives and writes the scalar properties, identifiers and
diagnostics listed in Table 5 of the manuscript. Frontier orbitals, total
energy, dipole moment, excitation energies, `nbasis` and `nmo` come from the
`wB97X-D_def2-SVPD/neutral` block. Geometry metadata, thermochemistry,
vibrations, polarizability and force diagnostics come from the
`wB97X-D_def2-SVP/neutral` block. This script also assigns
`topology_match_level` by comparing the PubChem InChI and InChIKey with
those regenerated from the optimized geometry, which are stored in the
record (`_classify_topology_match`). If RDKit is installed, it adds the `TAUTOMER_RDKIT` level;
otherwise that level is skipped. The run is parallel and can be resumed
from a checkpoint.

```
python3 extract_csv_tar_inchi_smiles.py json_tars molecules_all.csv \
    --workers 32 --queue-size 4 --sort-tars
```

**`build_pubchemqc_csv_sets.py`** keeps the base CSV's columns and writes
the master table and four subsets by streaming filters:

| Table | Selection |
|---|---|
| `gs_td_set` | Base CSV (master table) |
| `gs_td_min_set` | `num_imaginary_frequencies` equal to 0 |
| `cation_set` | `gs_td_min_set` with a successful cation calculation |
| `anion_set` | `gs_td_min_set` with a successful anion calculation |
| `redox_set` | `gs_td_min_set` with both ionic calculations successful |

Each output is compressed with `xz`, and the MD5 of the compressed file is
inserted into the file name (for example
`..._gs_td_min_set.1.0.0.<md5>.csv.xz`).

```
python3 build_pubchemqc_csv_sets.py molecules_all.csv --outdir csvs --version 1.0.0
```

**`extract_opt_xyz.py`** writes the final geometry
(`wB97X-D_def2-SVP/atomcoords[-1]`, in angstrom) of each molecule as
`<output_root>/<tar_key>/<CID>.xyz`. It is not needed for the manuscript
and is provided for users who want plain geometry files.

**`read_msgpack_record.py`** reads a MessagePack record. These records hold
every JSON field plus `mocoeffs` and `aooverlaps`. Floating-point arrays are
stored as extension types 42 (float32) and 43 (float64) with raw
little-endian data and no shape, so the script restores shapes from `natom`,
`nbasis` and `nmo` (for example `mocoeffs` as `nmo x nbasis` per spin).

```
python3 read_msgpack_record.py 000000000962.gas.msgpack.xz
```

## 2. Numbers, tables and figures in the manuscript

| Script | Input | Used for |
|---|---|---|
| `aggregate_csv_stats.py` | A released CSV table | Identifier agreement, cation and anion completion, imaginary-frequency counts, element occurrence, optimization step counts |
| `aggregate_koopmans_stats.py` | `cation_set` CSV | Comparison of ionization energies with HOMO energies (Technical Validation) |
| `make_paper_tables.py` | Master and `gs_td_min_set` CSVs | Runs `aggregate_csv_stats.py` on the CSV each table requires and writes LaTeX table fragments |
| `make_figures.py` | `gs_td_min_set` CSV (and master CSV for step counts) | Figures 1 to 3 (`elements_count.png`, `molecular_weight_hist.png`, `IP_vs_minusHOMO.png`) |
| `sample_topology_examples.py` | Base CSV | Random examples of each `topology_match_level`, for manual inspection |
| `recount_master_csv.py` | Master CSV | Independent recount of the master-table numbers (rows, unique CIDs, identifier agreement, imaginary frequencies, ionic completion, optimization steps); standard library only |
| `compare_b3lyp2017_geometries.py` | 2017 PubChemQC B3LYP JSON archive and `Compound_*.tar` | Heavy-atom RMSD (direct and mirrored) between the two datasets' geometries for CIDs with identical PubChem InChI |
| `compare_pm6_geometries.py` | `Compound_*.tar` directory and the PubChemQC PM6 v2.0.0 PostgreSQL database | Same RMSD comparison against PM6 neutral singlet (`S0`) geometries for a random set of blocks (`data/pm6_rmsd_summary.json`) |
| `summarize_rmsd_pairs.py` | Pair file of either comparison | Summary statistics (mirror RMSD only for molecules without a specified stereocentre) |
| `s2_from_gaussian_logs.py` | One raw-output block `.tar.xz` | `<S**2>` before and after annihilation for every cation and anion log (sample in `data/s2_sample/`) |
| `make_json_schema.py` | One `Compound_*.tar` | `schema/record.schema.json`: JSON Schema of the per-molecule records with units |
| `check_optimization_histories.py` | `Compound_*.tar` directory | Consistency checks of the optimization histories (nuclear repulsion, final energy, forces against energy changes) |
| `recheck_optimization_histories.py` | `Compound_*.tar` directory | Same blocks: sign agreement pooled over all step pairs, net force at every step, array shapes, vibrational array lengths against linearity (`data/optimization_history_recheck.json`) |
| `sample_topology_labels_xz.py` | Master CSV (`.csv.xz`) | 20 random molecules per non-`STRICT` `topology_match_level` (`data/topology_examples.csv`) |
| `check_excited_states.py` | Master CSV | Completeness, sign and order of the 10+10 excitation energies, wavelength consistency, S1/T1 statistics (`data/excited_state_checks.json`) |
| `make_s1_figure.py` | Output of `check_excited_states.py --dump` | `figures/excitation_energy_hist.png` |
| `make_validation_figures.py` | `gs_td_min_set` CSV (or its `.npz` cache) | `figures/elements_count.png` and `figures/IP_vs_minusHOMO.png` in the Scientific Data style |
| `audit_extraction.py` | Raw-output block (`.tar.xz`) and `Compound_*.tar` directory | Comparison of JSON records with raw Gaussian outputs: frequencies, IR, Raman, Hessian, excitations, optimization steps (`data/extraction_audit.json`) |
| `read_record.py` | One `.gas.json.xz` or `.gas.msgpack.xz` record | Record with the release 1.0.0 corrections applied (only the valid polarizability kept; MessagePack arrays reshaped). Use this reader. |
| `build_sample_bundle.py` | Raw-output block, JSON tars, MessagePack block | Small self-contained sample (records, raw files, schema, readers) |
| `render_population_counts.py` | `data/manuscript_population_counts.json` | `latex/population_counts.tex` (count macros used in the text) |
| `csv_property_checks.py` | Master CSV (`.csv.xz`) | Excited-state completeness and signs, lowest-frequency bins, ion and IE/EA availability (`data/csv_property_checks.json`), and the rows that reach the RDKit tier |
| `json_property_checks.py` | `Compound_*.tar` directory | Per-property availability in the JSON records: present, finite, expected size (`data/json_property_checks.json`) |
| `csv_problem_rows.py` | Master CSV (`.csv.xz`) | CIDs with missing excited states, negative excitation energies or a missing imaginary-frequency count (`data/csv_problem_rows.tsv`) |
| `count_isotopes.py` | Master CSV (`.csv.xz`) | Isotope-labelled records (InChI `/i` layer), their labels and unlabelled counterparts (`data/isotope_counts.json`) |
| `rerun_rdkit_tier.py` | Rows written by `csv_property_checks.py` | Re-evaluation of the `TAUTOMER_RDKIT` tier with the installed RDKit (`data/rdkit_tier_rerun.json`) |
| `render_property_counts.py` | The JSON files above | `latex/property_counts.tex` (count macros used in the text) |

Not every statistic uses the same CSV. The identifier-agreement and
imaginary-frequency tables use the master table. The element counts and the
molecular-weight distribution use `gs_td_min_set`. The comparison of
ionization energies with HOMO energies uses `cation_set`.
`make_paper_tables.py` fixes the source CSV of each table so that the wrong
one cannot be used by mistake.

```
python3 make_paper_tables.py --base-csv <master.csv.xz> --gs-td-min-csv <gs_td_min_set.csv.xz> \
    --tex-outdir tables
python3 aggregate_koopmans_stats.py <cation_set.csv.xz> --out-tex tables/tab_koopmans.tex
python3 make_figures.py --figures elements,mw,koopmans --outdir ../figures
python3 render_population_counts.py          # or: make population-counts
python3 render_population_counts.py --check  # verify the tracked fragment is current
```

`make_figures.py` can also draw figures from the earlier JCIM manuscript
(singlet-fission, TADF, gap, chemical-space and scaffold plots), which are
not part of the Data Descriptor. Select the needed figures with `--figures`.

## 3. Distribution

| Script | Input | Output |
|---|---|---|
| `ia_upload_csv.sh` | Directory of the five CSV tables | Internet Archive item `pubchemqc-wb97xd_def2svpd_wb97xd_def2svp` with the CSV tables |
| `ia_upload_json.py` | `Compound_*.tar` directory | One uncompressed tar per million CIDs added to the same item |

## Dependencies

- Python 3.9 or later
- `polars`: statistics scripts and `make_figures.py`
- `numpy`, `matplotlib`: `make_figures.py`
- `rdkit`: `rerun_rdkit_tier.py`; optional for `extract_csv_tar_inchi_smiles.py` (`TAUTOMER_RDKIT`
  level); required for the chemical-space and scaffold figures in
  `make_figures.py`
- `umap-learn`, `scikit-learn`: only for the chemical-space figures
- `xz` command: `build_pubchemqc_csv_sets.py`
- `msgpack`, `numpy`: `read_msgpack_record.py`
- `internetarchive`: `ia_upload_csv.sh`, `ia_upload_json.py`

## Known gaps

- The trajectory statistics in the text (total steps, mean, median, maximum
  and the step-count distribution) come from `aggregate_csv_stats.py`
  (section E) applied to the `optimization_trajectory_steps` column of the
  master CSV. The earlier `aggregate_json_stats.py`, which read the JSON
  archive directly, is no longer used and its source is not kept.
- `make_figures.py` uses a serif style chosen for JCIM. Scientific Data
  asks for sans-serif lettering, so the style needs changing before the
  figures are regenerated.
