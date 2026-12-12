# Outputs (`--out DIR`)

| File | Content |
|---|---|
| `report.md`, `report.html` | Human-readable report with interpretation boundaries, filters, specificity, entrapment, QC and statistics |
| `validation.json` | Module 1 result (status, errors, warnings, whether `--skip-validation` was used) |
| `summary.json` | Machine-readable summary of every module, including `validation` and, with `--compare-report`, `cross_engine` |
| `provenance.json` | Software version, Python and dependency versions, platform, command line, start and end times, configuration sha256, and the sha256 and size of every input |
| `config_used.json` | The full configuration used, defaults plus overrides |
| `SHA256SUMS` | sha256 of every output file |
| `tables/peptide_specificity.tsv` | One row per peptide: specificity class, exact human (I/L and strict), one-substitution windows and first substitution, contaminant matches, bacterial genera and species, number of containing bacterial records without a genus (`n_bacterial_records_without_genus`), database kinds |
| `tables/protein_group_evidence.tsv` | One row per protein group that has a bacterial or entrapment member: composition, evidence class, genera, taxonomic level, peptide counts by category, contaminant flag (kind and label), blank detection |
| `tables/peptide_to_group.tsv` | Peptide x protein group, with support status and the number of groups that share the peptide |
| `tables/taxonomic_summary.tsv` | Groups per genus |
| `tables/entrapment_summary.tsv` | Per unit level after configured filters: bacterial and entrapment class counts, sum denominator, conflicting identities, excluded assignment and missing identity row counts, observed entrapment fraction (NA when empty). |
| `tables/cross_engine_comparison.tsv` | Only with `--compare-report`. Bacterial-assigned peptides in each report and in both; common runs; per-run detection agreement (percent, Cohen's kappa) over the union of peptides; Spearman correlation of quantities for (run, peptide) pairs quantified in both |
| `tables/entrapment_per_run.tsv` | Acquisition-level descriptive counts and observed fraction |
| `tables/run_qc.tsv` | Per run: acquisition state (`MEASURED` or `MISSING_ACQUISITION`), depth, bacterial signal, signal fraction (all, contaminant-listed, not listed), zero-signal flag. **Participant-level: keep private for clinical data.** |
| `tables/qc_order_depth_diagnostics.tsv` | Spearman associations of bacterial signal with acquisition order and depth; block medians |
| `tables/blank_comparison.tsv` | Detection in blank runs versus samples, per bacterial protein group |
| `tables/missingness.tsv` | Detection counts per group label |
| `tables/stats_signal_fraction.tsv` | Group comparisons of the log2 bacterial signal fraction: median and mean differences, Welch CI and p, Mann-Whitney p, Hodges-Lehmann, Cliff's delta, covariate-adjusted OLS coefficient, BH q. Two zero-signal policies are reported: kept with a pseudocount, and excluded. |
| `tables/stats_protein_groups.tsv` | Per protein group and contrast: detection (Fisher, Newcombe CI), conditional abundance among detected runs (Welch, Mann-Whitney, Hodges-Lehmann, Cliff's delta), BH q |

## Evidence classes (protein groups)

| Class | Meaning |
|---|---|
| `entrapment_only` | All members are entrapment sequences (a label-composition count of protein groups). `tables/entrapment_summary.tsv` does not use this class: it classifies rows by the FASTA membership of `Protein.Ids` and counts exclusive assignments, so its protein-group count can differ from the number of `entrapment_only` groups. |
| `contains_entrapment` | Bacterial and entrapment members in one group |
| `mixed_with_human_or_contaminant` | The group also contains human or contaminant accessions |
| `no_specific_peptide` | Every peptide matches human or contaminant exactly (I/L), is within one substitution of one (when configured), or is not bacterial-only at precursor level |
| `single_specific_peptide` | One supporting peptide |
| `multi_peptide_taxonomically_ambiguous` | At least `min_supporting_peptides_multi` supporting peptides, but fewer than `min_genus_specific_peptides_resolved` peptides unique to one genus |
| `multi_peptide_genus_resolved` | Enough supporting peptides, and enough genus-specific peptides of the same genus |

All classes are database-relative. "Genus-resolved" means unique within the supplied bacterial FASTA files.

Peptide counts and evidence classes are **experiment-wide**: peptides observed in different runs are pooled. They do
not state that several peptides were observed in the same acquisition. `n_supporting_peptides_max_single_run` gives
the largest number of distinct supporting peptides observed within one run; a multi-peptide class with a value of 1
means the supporting peptides were never observed together in one run.
