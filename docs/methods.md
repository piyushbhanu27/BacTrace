# Methods and assumptions

## Peptide specificity (Module 3)

- **Index.** Each peptide is searched in an index of the human, contaminant, bacterial and entrapment references. The
  index joins sequences with a separator, so a match never spans two proteins.
- **Exact matches** are I/L-equivalent. Strict matches (I and L treated as different) are also reported.
- **One-substitution screen.** It finds windows at Hamming distance exactly 1, using the pigeonhole principle (one half
  of the peptide must match exactly). Insertions and deletions are not considered.
- **Supporting peptide.** A peptide supports a bacterial protein group only when all of the following hold:
  1. Every protein id of the precursor is bacterial in the supplied references.
  2. It has no exact human or contaminant match.
  3. If configured, it is not within one substitution of a human or contaminant sequence.
- **Genus-specific peptide.** A peptide is genus-specific when every bacterial record containing it belongs to one
  genus. If any record containing it has no genus annotation, the peptide is classed `bacterial_genus_unknown`
  (`n_bacterial_records_without_genus` > 0) and is not genus-specific. All bacterial records are searched (no hit cap).
- **Shared peptide.** A peptide is shared when it occurs in more than one protein group of the report.
- **Distinct peptides.** Supporting and genus-specific peptides are counted as distinct stripped sequences (charge
  states and modifications of one peptide count once). With `il_equivalent` (default), sequences that differ only by
  I/L count once, because they are indistinguishable by mass.

All of this is relative to the supplied references.

## Entrapment (Module 4)

After configured search-engine filters and decoy exclusion, count distinct precursor × run, precursor, peptide or protein-group identities separately within exclusively bacterial-assigned and exclusively entrapment-assigned rows. The denominator is the sum of these two counts; overlap between classes is reported as `n_conflicting_units`. Mixed/host/unknown assignments and missing identities are explicitly counted as excluded rows. An empty denominator gives NA. The observed fraction is N_E/(N_T+N_E), not a calibrated FDP or evidence of FDR control. Zero entrapment hits do not demonstrate zero error. Theoretical digestion-based peptide and protein-record ratios are recorded separately as reference composition, not inferred protein-group opportunities.

The combined estimator described by Wen et al. (doi:10.1038/s41592-025-02719-x) requires assumptions that are not established for every supported search design. BacTrace therefore does not provide scaled estimates, confidence bounds, paired estimates or adaptive entrapment thresholds. Historical analyses remain unchanged.

## Contamination and QC (Module 5)

- **Genus flags.** Genera are compared with versioned lists (see `contaminant_lists.md`). A group whose genera are all
  listed is flagged `all`; one with some listed genera is flagged `partial`.
- **Blank comparison.** Detection in runs marked `is_blank`.
- **Order and depth diagnostics.** Spearman correlation of bacterial signal with acquisition order and proteome depth.
- **Missingness.** Detection counts per group.
- **Run states.** Missing acquisitions and measured zero-signal acquisitions are kept distinct.

None of these outputs is a contamination verdict.

## Statistics (Module 6)

**Signal fraction**
- The run-level bacterial signal fraction is bacterial-assigned quantity divided by total quantity, on the precursor or
  the protein-group basis. On the precursor basis, each (run, precursor) contributes its quantity once, even when it is
  assigned to several protein groups. See "One precursor assigned to several protein groups" in `input_formats.md`.
- **Zero-signal runs.** By default they are kept, with a pseudocount equal to half the smallest positive fraction. A
  sensitivity row excludes them.
- **Comparisons.** Median and mean differences of log2 values, Welch CI and p, Mann-Whitney p, Hodges-Lehmann shift,
  Cliff's delta, and an OLS coefficient adjusted for the configured covariates.
- BH correction is applied within each zero policy.

**Per protein group**
- Detection is compared with Fisher's exact test and a Newcombe CI.
- Conditional abundance is compared among detecting runs (at least 3 per arm by default).

**Groups**
- Group labels and contrasts are configured.
- Without labels, this module is skipped and all other modules still run.

The exact and permutation helpers (exact CMH, stratified permutation, Freedman-Lane) are available in
`bactrace.stats`.
