# Job scripts

## Conformer search (CREST)

`runqc_xtbandcrest.sh` runs the conformer stage for one molecule: an Open
Babel structure from the isomeric SMILES (`obabel --addh --gen3d`, 1 h limit)
and the PubChem 3D structure, if any, are optimized with GFN2-xTB
(`xtb --opt`); the lower-energy one starts
`crest <start>.xyz -gfn2 -quick -prop ohess -T 40` (gas phase, 10 h limit),
and `crest_best.xyz` is the starting geometry for the DFT jobs.
`do_chunk_crest.sh` runs a chunk of 1,024 molecules (sorted by molecular
weight, two searches at a time) on a 40-core HOKUSAI BigWave node;
`setupdir_crest.py` prepares the per-molecule directories from the input
JSON lines (CID, isomeric SMILES, charge, PubChem 3D coordinates). Only
neutral molecules are run.

# Gaussian job scripts

Scripts used to run the DFT calculations for one molecule (`run_g16_*.sh`)
and for one block of molecules in parallel (`do_chunk*.sh`). The `_new`
versions ran on RIKEN HOKUSAI BigWaterfall and the `_camphor` versions on
Kyoto University Camphor 3; they differ only in paths and job settings.

For each molecule, `run_g16_*.sh` runs four Gaussian 16 Rev. C.02 jobs from
the CREST-selected geometry:

| Job | Route | Charge, multiplicity |
|---|---|---|
| opt_freq | `wB97XD/gen opt=tight freq=raman` with def2-SVP | 0, 1 |
| cation | `wB97XD/gen nosymm` with def2-SVPD, neutral geometry | +1, 2 |
| anion | `wB97XD/gen nosymm` with def2-SVPD, neutral geometry | -1, 2 |
| tddft | `wB97XD/gen TD=(nstates=10,singlets,triplets) nosymm iop(3/33=1) iop(9/40=2)` with def2-SVPD | 0, 1 |

Paths to Gaussian, the basis-set files and the site settings are specific to
the production machines and must be adapted.
