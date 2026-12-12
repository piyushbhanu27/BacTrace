# Public demonstration: PXD055981 (human + yeast + E. coli benchmark)

This folder reproduces a bounded demonstration on public data. The data are **not** included in the repository. They
are downloaded only when you run `download.sh`.

## Dataset

- **Accession:** PRIDE PXD055981, "High-throughput mixed-species quantitative benchmark with varying sample amounts".
  Licence CC0, as stated on the PRIDE record.
- **Search:** DIA-NN 1.9 main report plus the three UniProt FASTAs that were searched (human, yeast, E. coli). Raw
  files are not needed, and no search is run.
- **Design** (from the deposited `Experiment_design.xlsx`):
  - E. coli is present at about 0.1 × the human load in every sample.
  - Yeast is absent from the "-A" master samples and present at 0.7–7.5 ng in the others.
- **Subset analysed:** the 200 samples/day, 15 ng human-load series, 48 runs (`make_subset.py`).

## Run

```bash
sh download.sh      # about 1.28 GB from ftp.pride.ebi.ac.uk; checksums verified against expected_sha256.txt
sh run_demo.sh      # about 3 minutes, about 2.5 to 3 GB peak memory; ends by comparing key numbers with expected_summary.json
```

- **Any working directory.** Both scripts work from any directory. They change to their own folder, so
  `sh examples/public_demo_pxd055981/run_demo.sh` from the repository root also works. Downloads, the subset and the
  outputs (`out_A/`, `out_B/`) are always written into this folder.
- **Interrupted downloads.** `download.sh` resumes and retries an interrupted transfer automatically. Files are
  checked against `expected_sha256.txt`, and complete files are not downloaded again. If it still gives up, run it
  again: it resumes where it stopped.

- **Analysis A (12 yeast-free runs).**
  - Roles: E. coli is `bacterial`, and the yeast proteome serves as a foreign-species `entrapment`.
  - Yeast-only assignments are unexpected relative to the preparation. Their individual origins have not been
    established (see the caveat below).
- **Analysis B (all 48 runs).**
  - Yeast is a known non-target background (role `contaminant`).
  - The E. coli signal fraction is compared between yeast-free and yeast-spiked runs.

## Historical RC1 reference numbers (`expected_summary.json`)

These are the historical RC1 reference values of the predecessor (bacprot-evidence 1.0.0rc1), not an original
record of a BacTrace 1.0.0rc2 run. The independent implementation verification re-ran analyses A and B with the RC2
code on the staged subset, before and after its 15 defect fixes, and reproduced all eight values below. The fixes changed the
existing tables only by two added columns. The staged input files matched `expected_sha256.txt` (3 FASTA, `Experiment_design.xlsx`, DIA-NN log).
A later independent AI validation agent (not external human peer review) also verified, on offline installs of the RC2
wheel (Python 3.12 and 3.10): the subsets re-derived with `make_subset.py` are byte-identical to the staged
subsets, all six staged input files match `expected_sha256.txt`, the benchmark numbers below are reproduced, and the
unmodified `run_demo.sh` passes all eight comparisons on Python 3.10. The historical validation used staged copies and did not test `download.sh`. The final 1.0.0 release preparation subsequently executed the download workflow successfully, verified all six input checksums, and reproduced all eight benchmark comparison values (see `docs/testing.md`).

Validated at commit: c9368fdb483c742e460ae18062792db39d2abeb9

This is the BacTrace commit (version string `1.0.0rc2`) at which the eight numbers were reproduced during the historical validation, using the
package installed from that commit on Python 3.12.15. The commit is part of the private development history and is not
in the public repository. The 1.0.0 release tree differs from it only by the changes listed in
`docs/release_provenance.md` (generated from Git).

**Which table and definition each yeast number comes from.** There are two different protein-group counts and one
peptide count; they are not interchangeable.

- **83 (label composition).** Number of protein groups whose members are all entrapment (yeast) records, that is
  `evidence_class` = `entrapment_only` in `tables/protein_group_evidence.tsv` (also `summary.json`,
  `specificity.evidence_class_counts`). This is the composition of the `Protein.Group` label of each reported group.
- **68 (exclusive assignment).** Number of protein groups in `tables/entrapment_summary.tsv`, set "as filtered
  (configured q thresholds)", level `protein_group`, column `n_entrapment`. Rows are classified by the FASTA membership
  of the engine's `Protein.Ids`; only rows assigned exclusively to the entrapment references are counted.
- **85 (exclusive assignment).** The peptide-level count of the same table (level `peptide`, column `n_entrapment`).
  68 is the protein-group analogue of 85 under the same definition; 83 is not.
- `check_demo.py` compares 83 (evidence-table count) and 85 with `expected_summary.json`; the 68 is not compared.

| Item | Value |
|---|---|
| E. coli bacterial-only protein groups (A) | 385 (245 with at least 2 supporting peptides) |
| Yeast-only protein groups passing the default 1% q filters in yeast-free runs (A) | 83 (label composition: groups with `evidence_class` = `entrapment_only` in `protein_group_evidence.tsv`); 68 by exclusive assignment (`entrapment_summary.tsv`, set "as filtered", level `protein_group`, column `n_entrapment`) |
| Yeast-only peptides passing the default 1% q filters in yeast-free runs (A) | 85 (exclusive assignment: `entrapment_summary.tsv`, set "as filtered", level `peptide`, column `n_entrapment`) |
| Theoretical reference peptide ratio, yeast versus E. coli (A) | 2.338 |
| E. coli protein groups (B); flagged as a contaminant-listed genus | 402; 402 (E. coli is deliberately spiked: flags are not verdicts) |
| Median log2 difference of the E. coli signal fraction, yeast-spiked minus yeast-free (B) | −0.404 (mass-based design expectation about −0.54) |

**Caveat on the yeast-only numbers (83 / 68 / 85).** The following were found by an independent AI validation agent
(not external human peer review), on the yeast-free runs of analysis A:

- 25 of the 85 yeast-exclusive peptides occur I/L-equivalently in a human protein (2 literally; 23 have a fully
  tryptic human occurrence, so a human tryptic peptide of identical mass exists). DIA-NN distinguishes I and L and
  assigned them to yeast only.
- 19 of the 68 exclusive-assignment groups are supported only by such peptides.
- 34 of the 83 `entrapment_only` groups have every peptide flagged `human_exact` by BacTrace's own table.
- About 60 of the 85 peptides are not human-isobaric.
- **Interpretation:** the individual origins of the unexpected yeast assignments have not been established. Several
  explanations have not been excluded: protein-inference or shared-peptide effects, I/L equivalence with human
  peptides, contaminant or spectral-library effects, carry-over, and true low-level yeast material. These numbers
  neither show that the assignments are spurious nor show that yeast material was present. The entrapment counts use
  the engine assignment by design.

## What this does and does not show

- **Does show:** RC1 ran end to end on public DIA-NN 1.9 output.
- **Does show:** unexpected yeast assignments pass nominal 1% q-value filters.
- **Does not show:** the FDP of E. coli assignments. E. coli is present in every sample, so the ground
  truth does not say which E. coli identifications are false.
- **Assumption departure:** a real foreign proteome used as entrapment departs from the shuffled-entrapment design.
  The deposited search used an empirical library built from all runs, including yeast-containing ones.
