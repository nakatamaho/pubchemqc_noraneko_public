#!/bin/sh
# Upload the five CSV tables of release 1.0.0 to the Internet Archive; this creates
# the item to which ia_upload_json.py later adds the JSON archive
# (a mirror of https://doi.org/10.5281/zenodo.23749554).
# Requires the internetarchive package and credentials from `ia configure`.
# Usage: sh ia_upload_csv.sh <csv_dir>
set -e
cd "$1"
ia upload pubchemqc-wb97xd_def2svpd_wb97xd_def2svp \
  PubChemQC_wb97xd_def2svp__wb97xd_def2svpd.1.0.0.c51f37be660f81b2256b14f52f851c23.csv.xz \
  PubChemQC_wb97xd_def2svp__wb97xd_def2svpd_gs_td_min_set.1.0.0.1f34a5b642a41f43538c7f95c6351670.csv.xz \
  PubChemQC_wb97xd_def2svp__wb97xd_def2svpd_cation_set.1.0.0.ab095cddd5ea8e71d90068cec45fde96.csv.xz \
  PubChemQC_wb97xd_def2svp__wb97xd_def2svpd_anion_set.1.0.0.ec6cc36ed1db1e0011f53e31e93e365a.csv.xz \
  PubChemQC_wb97xd_def2svp__wb97xd_def2svpd_redox_set.1.0.0.16f64a0614d812da6ace9b40a1c0013d.csv.xz \
  --metadata="mediatype:data" \
  --metadata="collection:opensource_media" \
  --metadata="title:PubChemQC wB97X-D/def2-SVPD//wB97X-D/def2-SVP dataset, release 1.0.0: per-molecule CSV tables" \
  --metadata="creator:Nakata, Maho" --metadata="creator:Maeda, Toshiyuki" \
  --metadata="subject:quantum chemistry" --metadata="subject:density functional theory" --metadata="subject:PubChem" \
  --metadata="licenseurl:https://creativecommons.org/licenses/by/4.0/" \
  --metadata="language:eng" --metadata="date:2026" \
  --metadata="description:<p>Mirror of the CSV tables of the PubChemQC wB97X-D/def2-SVPD//wB97X-D/def2-SVP dataset, release 1.0.0 (11,398,933 PubChem molecules), deposited at https://doi.org/10.5281/zenodo.23749554 . See the Zenodo record for the description of the files and columns. Each file name contains the MD5 checksum of the file.</p><ul><li>Per-molecule JSON and MessagePack records: https://nakatamaho.github.io/pubchemqc.riken.jp/</li><li>Code: https://github.com/nakatamaho/pubchemqc_noraneko_public</li></ul>" \
  --verify --checksum --retries 20 --sleep 60
