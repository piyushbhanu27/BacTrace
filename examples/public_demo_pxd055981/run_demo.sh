#!/bin/sh
# Reproduces the PXD055981 demonstration from the public files. Usage: sh download.sh && sh run_demo.sh
# Needs about 2.5 to 3 GB of free memory at peak; takes about 3 minutes on one core.
set -e
# Work in this script's own folder, so the script can be started from any directory
# (e.g. "sh examples/public_demo_pxd055981/run_demo.sh" from the repository root). Outputs are written here.
cd "$(dirname "$0")"
D=downloads
python -I make_subset.py $D/ultra-lfq-all-legacy.parquet subset
H=$D/human_canonical_uniprotkb_proteome_UP000005640_2023_12_16.fasta
E=$D/Ecoli_canonical_uniprotkb_proteome_UP000000625_2023_12_16.fasta
Y=$D/yeast_canonical_uniprotkb_proteome_UP000002311_2023_12_16.fasta
# A: yeast-free samples; the yeast proteome serves as a foreign-species entrapment (absent from these samples by design)
bactrace run --report subset/pxd055981_yeast_absent_12runs.parquet --fasta human:$H --fasta bacterial:discovery:$E \
  --fasta entrapment:$Y --metadata subset/metadata_yeast_absent12.tsv --out out_A
# B: all 48 runs; yeast is known non-target background (role contaminant); groups yeast_absent vs yeast_present
bactrace run --report subset/pxd055981_200spd_15ng_subset.parquet --fasta human:$H --fasta bacterial:discovery:$E \
  --fasta contaminant:$Y --metadata subset/metadata_all48.tsv --out out_B
python -I check_demo.py out_A out_B expected_summary.json
