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
