#!/bin/sh
# Downloads the public PXD055981 search outputs used by the demonstration (CC0; about 1.28 GB) into ./downloads
# (next to this script, whatever directory you start it from). Run only when you want to reproduce the demonstration.
# Interrupted transfers are resumed and retried automatically; if it still gives up, simply run it again: completed
# files are kept and partial files are resumed. Nothing here is searched; DIA-NN is not needed.
set -e
cd "$(dirname "$0")"
B=ftp://ftp.pride.ebi.ac.uk/pride/data/archive/2025/12/PXD055981
mkdir -p downloads
for f in ultra-lfq-all-legacy.log.txt Experiment_design.xlsx \
         Ecoli_canonical_uniprotkb_proteome_UP000000625_2023_12_16.fasta \
         yeast_canonical_uniprotkb_proteome_UP000002311_2023_12_16.fasta \
         human_canonical_uniprotkb_proteome_UP000005640_2023_12_16.fasta \
         ultra-lfq-all-legacy.parquet; do
  want=$(grep " downloads/$f\$" expected_sha256.txt | cut -d' ' -f1)
  ok=0
  for attempt in 1 2 3 4 5 6 7 8 9 10; do
    if [ -f "downloads/$f" ] && [ "$(sha256sum "downloads/$f" | cut -d' ' -f1)" = "$want" ]; then ok=1; break; fi
    echo "downloading $f (attempt $attempt)"
    # -C - resumes a partial file; curl retries transient errors itself; the loop also covers e.g. curl error 18
    curl -sS -C - --retry 5 --retry-delay 10 --retry-all-errors -o "downloads/$f" "$B/$f" || echo "transfer interrupted (curl exit $?); resuming"
    sleep 5
  done
  if [ $ok -ne 1 ]; then echo "giving up on $f after 10 attempts; run download.sh again to resume" >&2; exit 1; fi
done
sha256sum -c expected_sha256.txt
