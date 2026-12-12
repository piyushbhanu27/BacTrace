#!/bin/sh
# Runs the full workflow on the SYNTHETIC example. Usage (from this folder): sh run_example.sh [OUTPUT_DIR]
set -e
OUT=${1:-example_output}
bactrace run \
  --report data/report.tsv \
  --fasta human:data/human.fasta \
  --fasta contaminant:data/contaminants.fasta \
  --fasta bacterial:discovery:data/bacteria.fasta \
  --fasta entrapment:data/entrapment.fasta \
  --metadata data/metadata.tsv \
  --out "$OUT"
