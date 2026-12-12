# Changelog

## 1.0.0

This is the first public release. It is based on the validated release candidate: BacTrace Git commit
`c9368fdb483c742e460ae18062792db39d2abeb9`, version string `1.0.0rc2`. The release tree differs from that commit only
by the changes below. `docs/release_provenance.md` lists every changed file, generated from Git. The only change to
analysis code is the precursor-identity correction. No scientific value in the synthetic expected outputs or in the
PXD055981 reference numbers changes. Four synthetic expected files now record the version 2 default contaminant lists
(see "Contaminant-genus lists" below).

- **Version and provenance.** The version is now `1.0.0` in `pyproject.toml`, `bactrace.__version__` and
  `CITATION.cff` (the RO-Crate draft, which was also updated at first, was later removed from the release tree; see
  "WorkflowHub / RO-Crate deferred" below). In `examples/synthetic/expected_output/provenance.json`, only the `version` field changed
  (`1.0.0rc2` to `1.0.0`), together with its line in `SHA256SUMS`. A fresh run with 1.0.0 reproduced the other 17
  deterministic expected files byte for byte (before the default-list switch described below). The `Validated at commit:` lines in `docs/validation.md` and the
  public-demo README now name the validated commit. The benchmark records (demo README, `expected_summary.json`
  `_doc`, `docs/validation.md`) name the BacTrace commit at which the numbers were reproduced. All numbers are
  unchanged.
- **Testing documentation.** The new page `docs/testing.md` is the only place that gives test counts. It separates the
  four full-suite environments of the validated commit (Python 3.10 and 3.12, each plain and locked) from the four
  distribution-installation checks (wheel and sdist on Python 3.10 and 3.12; CLI, version and synthetic-example
  checks, not the test suite). It also names the one skipped test and its cause. README, `docs/validation.md` and the
  synthetic README link to it.
- **Yeast wording (documentation only; every number unchanged).** `docs/validation.md` and the public-demo README now
  say that the individual origins of the unexpected yeast assignments in the yeast-free PXD055981 runs have not been
  established. The explanations not excluded are listed: protein-inference or shared-peptide effects, I/L equivalence
  with human peptides, contaminant or library effects, carry-over, and true low-level yeast material. The RC2
  interpretation sentence is withdrawn. It attributed the assignments to protein inference and ruled out yeast
  material and carry-over. A test scans the documentation, examples and report-generating code for such claims.
- **Contaminant-genus lists: provenance, new versions and new defaults.** The lists were checked against the
  literature. Corrections are new list versions; the validated version 1 files are kept unchanged. Details, per-list
  provenance and reasons are in `docs/contaminant_lists.md`.
  - The default `salter2014_table1_v2` is unchanged: its file is byte-identical, a test pins its SHA-256, and its 92
    genera match Salter et al. 2014 Table 1.
  - New `extended_reagent_list_v2`: `extended_reagent_list_v1` without Agrobacterium, Ensifer, Herminiimonas, Shinella
    and Sinorhizobium. No literature source reporting them as reagent or kit contaminants could be established.
    Every remaining genus (seven) has its source and location in the new `genus_sources` field.
  - New `genus_synonyms_v2`: `genus_synonyms_v1` without the optional entries Agrobacterium → Rhizobium and
    Sinorhizobium → Ensifer. The first had an unverified relation; the second had its direction reversed relative to
    LPSN. Neither entry was applied by default. The two default entries are unchanged in effect, and their relation
    texts now give citations.
  - **Default configuration changed** (intended): `contamination.lists` is now `salter2014_table1_v2`,
    `extended_reagent_list_v2` (was `extended_reagent_list_v1`), and `contamination.synonyms` is `genus_synonyms_v2`
    (was `genus_synonyms_v1`). With the defaults, the five removed genera are no longer flagged.
  - `extended_reagent_list_v1`, `genus_synonyms_v1` and `salter2014_table1_v1` are marked
    SUPERSEDED-BUT-REPRODUCIBLE (in the code registry, shown by `bactrace list-contaminant-lists`). All three version 1
    files are byte-identical to the validated release candidate. Earlier in-place edits made during 1.0.0 preparation
    were reverted. A configuration naming them reproduces the historical flags; the snippet is in
    `docs/contaminant_lists.md`.
  - `salter2014_table1_v1`: the status shown by `bactrace list-contaminant-lists` (code registry) lists exactly how it
    differs from Table 1. The file itself, its status text and its genera are unchanged.
  - The documentation now says that Table 1 comes from negative blank controls, not from the dilution-series
    experiment.
  - **Synthetic expected outputs (intended, metadata only).** `config_used.json`, `summary.json`, `report.md` and
    `report.html` were regenerated with the documented command and their lines in `SHA256SUMS` updated. Only the
    recorded list and synonym-table ids and versions and the configuration hash changed (`927cd73a6afa7407` →
    `94453adbaf6d7355`). The other 13 deterministic files (all tables and `validation.json`) are byte-identical.
    `provenance.json` was not regenerated. The previous four files are kept in `tests/data/expected_v1_lists/`. A test
    checks that the version 1 configuration reproduces all 17 historical deterministic files byte for byte.
  - The PXD055981 numbers are unaffected (its only bacterial genus is Escherichia).
- **Metadata.**
  - README installation section: install from the wheel or sdist, from source (venv or uv), offline, and with the
    lock files. It states the tested Python range (3.10 and 3.12; 3.11 untested) and adds a quick start.
  - `docs/configuration.md` documents every key of the default configuration, one row per key; a test keeps the doc
    and `default_config.json` in step. It now says that `filters.exclude_decoys` is checked but not read: decoys are
    always excluded. That was already the behaviour; this is documentation only.
  - `CITATION.cff` gains an abstract; authors, ORCID, repository URL, release date and DOI remain placeholders for the
    owner.
  - `CONTRIBUTING.md` asks for a source and location for every genus of a new list.
- **WorkflowHub / RO-Crate deferred.** The drafts in `docs/workflow/` were not self-consistent: the main entity was a
  single file, there was no Workflow RO-Crate profile, `creator` was not a Person, and registration needs a public
  URL. They were removed from the release tree and kept outside it for later. README, tests and `MANIFEST.in` no
  longer refer to them.

- **Precursor identity (defect correction; analysis code).**
  - **Defect.** A report without a native precursor-identifier column (DIA-NN `Precursor.Id`; Spectronaut
    `EG.PrecursorId` or `FG.Id`; Spectronaut default exports have neither) got the identity "stripped peptide sequence
    + charge". The RC2 duplicate-row removal keeps one row per run, precursor identity and protein assignment (see
    "Independent implementation verification fixes" below). For such reports it therefore deleted distinct modified
    precursors that share a stripped sequence and charge, and dropped their quantities from every signal sum.
    `bactrace validate` reported them as duplicated rows.
  - **Correction of an earlier explanation.** The change in the precursor-level statistic of the clinical Spectronaut
    compatibility check at that RC2 commit was explained as the removal of duplicated rows. That explanation was
    incorrect: the report had no true duplicate rows. The cause was the stripped-sequence fallback.
  - **Fix: precursor identity.** The identity is now chosen per row: the non-empty native identifier; otherwise the
    modified sequence plus the charge; and only for a row without any modification information, the stripped sequence
    plus the charge. In that last case a note and a validation warning say that modified variants cannot be
    distinguished.
  - **Fix: same notation as the native identifier.** The modified-sequence fallback is written in the notation of the
    native identifier of the format, so that a precursor whose native identifier is blank on some rows gets one
    identity: DIA-NN `Precursor.Id` = modified sequence + charge (`AAAAM(UniMod:35)AAK2`); Spectronaut
    `EG.PrecursorId` / `FG.Id` = `EG.ModifiedSequence` + `.` + charge (`_AAAAM[Oxidation (M)]AAK_.2`). An exact
    duplicate row written once with and once without the native identifier is removed once.
  - **Fix: charge.** The charge is read as an integer before it is joined to the sequence (text `2` or `2.0`, integer
    or floating-point columns all give `2`). A missing or non-integer charge is written as `?` (for example
    `AAAAMAAK?`), with a note. Before, such a row got no identity under pandas 3 and the identity `…nan` under
    pandas 2, so the result depended on the pandas version.
  - **Fix: rows without any identity.** A row without a native identifier, a modified sequence and a stripped sequence
    has no precursor identity. It is kept, is never treated as a duplicate of another row, adds its own quantity to the
    run totals, and is counted in a note.
  - **Notes.** Each row is counted in exactly one precursor-identity note (native identifier rows in none). The
    validation warning about missing modification information is given only for rows that have none.
  - **Fix: duplicate rows.** Genuine duplicate rows are still removed once and counted in
    `duplicate_precursor_rows_removed`. These are the same run, precursor identity and protein assignment, for example
    one row per fragment ion.
  - **Fix: shared precursors.** A precursor reported under several protein groups in one run now adds its quantity
    once to the run totals (`total_quantity`, `bacterial_quantity`, signal fractions) and to the cross-engine
    quantities. Before, it was added once per row. Its protein assignments stay available for assignment-based
    counts.
  - **Effect.** Compared with the validated release candidate, results change for reports (a) without a native
    precursor identifier that contain such modified variants; (b) that report one precursor under several protein
    groups in one run; (c) whose native identifier column is blank on some rows (those rows now get the
    modified-sequence identity in native notation, and a duplicate of a row with a native identifier is removed); and
    (d) with rows without a charge (identity `…?`, quantity kept). The synthetic expected outputs are byte-identical.
    DIA-NN reports with `Precursor.Id` filled on every row keep their identities.
  - **Removed.** The "Known limitations" entry and the characterisation test added earlier in 1.0.0 preparation.
  - **Details.** Rules: `docs/input_formats.md`. Tests: `tests/test_precursor_identity.py`.

## 1.0.0rc2 (private release candidate; not released)

- Renamed distribution, CLI and import to `bactrace`; MIT selected.
- Entrapment module now reports counts and observed fractions only, with overlap and missing identity diagnostics. Removed all scaled bounds, paired estimates and adaptive thresholds. Configuration schema 2 rejects old estimator options.
- Historical clinical search results and RC1 benchmark records are unchanged.

### Follow-up to the independent AI validation (RC2)
- V1 (M4): `build-db --fold` must be an integer >= 1; 0 or a negative value is an argparse error (exit 2) instead of
  silently generating nothing. No output changes.
- V2 (M9): the expected-output test compares all 17 deterministic files of `examples/synthetic/expected_output`
  (everything except `provenance.json` and `SHA256SUMS`) with a fresh run, instead of 6.
- V3 (M10): the entrapment table of `report.md` and `report.html` also shows `n_missing_identity_rows` and
  `n_excluded_assignment_rows` (both were already in `tables/entrapment_summary.tsv`).
  Intentional change to expected outputs: `examples/synthetic/expected_output/report.md` and `report.html` were
  regenerated with the documented command and their lines in `SHA256SUMS` updated; the other 15 deterministic files
  (all tables, `summary.json`, `config_used.json`, `validation.json`) are byte-identical to before.
- V9 (W1): the residual "effective r" vocabulary of the removed scaled estimator is renamed:
  `refdb.effective_ratio` -> `refdb.reference_composition_ratio`; the key `A_effective_r` of
  `examples/public_demo_pxd055981/expected_summary.json` is now `A_reference_peptide_ratio` (value 2.338 unchanged),
  and the old key name is kept only under `historical_alias`. `check_demo.py` reads the new key. No output of the
  package changes (the `summary.json` structure `entrapment.reference_composition.*.r` is unchanged).
- V5 (M7): documentation only. The demo README, `docs/validation.md` and `docs/outputs.md` now state which table and
  definition each yeast number comes from: 83 = protein groups with evidence class `entrapment_only` (label
  composition); 68 = protein groups and 85 = peptides of `entrapment_summary.tsv` (exclusive assignment). The wrong
  statement that `entrapment_only` is "used for descriptive entrapment diagnostics" is corrected.
- V4 (S3): documentation only. `docs/validation.md` and the demo README state, next to the 85 / 68 / 83, the
  independent AI validation agent's finding that 25 of the 85 yeast-exclusive peptides are I/L-equivalent to human
  peptides (19 of the 68 groups depend only on such peptides; 34 of the 83 `entrapment_only` groups have every peptide
  flagged `human_exact`). The interpretation sentence that RC2 added with these numbers went further than the evidence.
  It was replaced in 1.0.0 (see above). No code or number changes.
- V6 (M8): documentation only. Peak memory of the public demonstration is stated as "about 2.5 to 3 GB" (README, demo
  README, `run_demo.sh` comment, `docs/validation.md`); the earlier figure was too low.
- V7 (M1): documentation only. The README states that installing the source tree or sdist offline needs
  `setuptools>=77` (supply a wheel through `--find-links`, or preinstall it and use `--no-build-isolation`).
- V8 (M5): documentation only. `examples/synthetic/README.md` states how `expected_output/` was produced (original RC2
  build: Python 3.13.5, no pyarrow, temporary output directory; tables byte-identical in 8 environments including
  Python 3.10 and 3.12) and that `provenance.json` is environment-dependent.
- V10 (W2): grammar of the yeast-control bullet in `docs/validation.md` ("added to", "an observed count").
- V11 (W3): documentation only. The statements "subset re-derivation not verified" and "RC2 clean-install
  revalidation pending" (`docs/validation.md`, demo README, README) are replaced by what the independent AI validation
  agent verified (fresh offline installs of wheel and sdist, tests, synthetic demo, benchmark reproduction, subset
  re-derivation); what remains unverified is listed. The `Validated at commit: TO BE FILLED BY RELEASE PREPARATION`
  placeholder is unchanged.
- V12 (W4): documentation only. The licence statement for the synthetic example data is now identical in `README.md`,
  `docs/validation.md`, `docs/workflow/WORKFLOW_DESCRIPTION.md`, `examples/synthetic/README.md` and the docstring of
  `examples/synthetic/make_synthetic.py`: "Synthetic example data generated by make_synthetic.py; intended to be
  released under the MIT licence of this repository". Authors, copyright holder, RO-Crate and contaminant lists are
  untouched.

### Residual cleanup (RC2)
- R1: the subcommand, module (`bactrace.entrapment`) and pipeline-stage name `confidence` are renamed to `entrapment`,
  because only count diagnostics are produced. No alias to the old name is kept (the software is unpublished).
  Intentional change to an expected output: `examples/synthetic/expected_output/provenance.json` lists the module
  `entrapment` instead of `confidence` (its checksum in `SHA256SUMS` is updated); all other expected files are
  byte-identical.
- R2: removed `refdb.paired_peptides` and its helper `_pieces` (residue of the removed paired estimator) and the
  test of that function. Nothing in the package, the CLI or the examples called them; the `paired_source` record field
  that `generate_entrapment` writes into `reference_records.tsv` is unchanged. No output changes.
- R3: unknown configuration keys starting with an underscore (e.g. a mistyped `_q_precursor_max`) were silently
  accepted; they now raise `ConfigError` (exit code 2) like any other unknown key. Only the documentation keys `_doc`
  and `_comment` are still accepted. Packaged defaults and the shipped example configurations are unaffected.
- R4: the command-line parsers (main parser and every subcommand) no longer accept unambiguous prefix abbreviations
  of options (`--rep` for `--report`, `--gen` for `--generate-entrapment`); full option names are required.
- R5: contaminant-genus matching (`GenusFlagger`, `flag-genera`, and the flags in the `run`/`qc`/`stats` tables) is
  case-insensitive for the lists and the synonym table; `facklamia` previously was not flagged. `flag-genera` output
  gains the column `contaminant_genus_canonical` (listed genera spelled as in the list). The synthetic example outputs
  are byte-identical (the protein-group tables do not gain the column).
- R7: removed the stale "RC2 rerun pending" notes from `docs/validation.md` and the public-demo README. They now state
  what was verified (the independent implementation verification reproduced all eight reference numbers with the RC2
  code, before and after its fixes), what was not, and that the numbers are the historical RC1 references. A marked
  line `Validated at commit: TO BE FILLED BY RELEASE PREPARATION` is left in both files; no commit hash is invented.

### Independent implementation verification fixes (RC2)
- Run QC: a run present in the report whose rows all fail the filters is `MEASURED` with zero identifications, no
  longer `MISSING_ACQUISITION`; blank-run denominators count measured blanks only; runs with an undefined signal
  fraction (no quantified identification) are not entered into the signal-fraction tests as zero.
- Protein-group evidence: report rows without a peptide sequence (empty `Stripped.Sequence`; every row of a
  Spectronaut protein-group pivot report) are no longer counted as a supporting peptide. Previously such a row turned
  a group into `single_specific_peptide` (or a one-peptide group into a multi-peptide class). Validation now warns.
- Peptide specificity: the bacterial exact-match lookup is no longer capped at 1000 records. With the cap, a peptide
  occurring in more than 1000 bacterial records could be reported with an incomplete genus list (and so as
  genus-specific).
- Genus specificity: a peptide that also occurs in a bacterial record without a genus is `bacterial_genus_unknown`
  and not genus-specific (new column `n_bacterial_records_without_genus` in `peptide_specificity.tsv`). Placeholder
  organism names (`uncultured bacterium`, `Lachnospiraceae bacterium`, ...) no longer yield a pseudo-genus.
  `examples/synthetic/expected_output/tables/peptide_specificity.tsv` was regenerated: the only change is the added
  column (all values 0).
- Distinct peptide counting: with `specificity.il_equivalent` (default), supporting and genus-specific peptides that
  differ only by I/L are counted once; previously an I/L pair could make a group multi-peptide.
- Protein-group evidence: new column `n_supporting_peptides_max_single_run`; the report states that multi-peptide
  support is pooled across runs. Expected synthetic `protein_group_evidence.tsv`, `report.md` and `report.html`
  regenerated (only the added column and the report heading/table change).
- Duplicated precursor rows (same run, precursor and protein assignment) are kept once after filtering; they
  previously multiplied the precursor quantity in the signal fraction, blank comparison and abundance tests.
- Error handling: mistyped configuration values (strings or booleans for numbers, `null`/non-object sections, a
  non-object file) exit with code 2 and a one-line `ERROR:`; a comma-separated report or an empty metadata file is a
  validation error. All previously ended in a Python traceback (or, for `true` as a q threshold, were accepted as 1).
- Removed the unused `stats.poisson_upper95` helper (a leftover of the removed zero-entrapment upper bounds).
- Wording: package/citation keyword "false discovery proportion" replaced by "entrapment count diagnostics"; the
  synthetic README says "genus-specific (within the supplied references)" instead of "unique"; the `_doc` of
  `examples/public_demo_pxd055981/expected_summary.json` marks its numbers as the historical RC1 record of the
  predecessor (bacprot-evidence 1.0.0rc1); the numbers are unchanged.
- Run signal for reports without precursor quantities (Spectronaut protein-group pivot): with the default
  `signal_quantity_level = precursor` every run had total quantity 0 and was flagged `zero_bacterial_signal`. Such
  reports now use protein-group quantities (with a note), and the blank comparison takes a protein-group quantity
  once per group and run.
- Non-numeric text in q-value or quantity columns (other than empty/`NaN`/`NA`/`Filtered`) is still read as NaN, but
  validation now warns; previously such rows silently failed the q filter or dropped out of the signal sums.
- Packaged contaminant lists are listed by file name; sorting `importlib.resources` entries directly failed with a
  `TypeError` whenever the package was imported from a zip (wheel or zipapp on `sys.path`). Installed copies were not
  affected.
- `examples/synthetic/expected_output/SHA256SUMS` regenerated: 8 of 18 committed checksums did not match the
  committed files (stale from an earlier generation). `expected_output/provenance.json` remains the record of the
  original generation run; the files changed later are listed above.

## 1.0.0rc1 (2026-12-04, release candidate; not released)
First standalone release candidate. The exact and permutation statistics helpers come unchanged from an earlier
internal version of this code. New in this release:
- Readers for DIA-NN (parquet, tsv), Spectronaut long reports and Spectronaut protein-group pivot reports, normalised
  to one long schema; schema validation with informative errors.
- FASTA validation: control characters, including headers hidden behind 0x1A bytes; duplicate accessions and
  sequences; empty records.
- Reference manifests with roles, discovery/candidate database kind, deduplication, sequence-set fingerprints and
  seeded, order-independent entrapment generation (shuffle or reverse within tryptic segments).
- Peptide specificity: I/L-equivalent and strict exact matches, one-substitution screen, shared peptides, taxonomic
  ambiguity, and protein-group evidence classes.
- Entrapment: lower-bound, combined and paired estimators with explicit denominators, Clopper-Pearson and Poisson
  upper bounds, entrapment-calibrated threshold sweeps marked as optimistic, and per-run estimates.
- Versioned contaminant-genus lists: Salter et al. 2014 Table 1 (version 2, current; version 1 kept for
  reproducibility), an extended reagent list and a synonym table.
- Zero-signal acquisitions are kept, using a documented pseudocount, with a sensitivity row that excludes them.
  Missing acquisitions are never treated as zero.
- Independent-validation fixes (before release):
  - `run`, the module subcommands and `build-db` perform the `validate` checks first, write `validation.json` and stop
    with exit code 1 on FAIL. `--skip-validation` overrides this; the override is warned about and recorded.
  - Missing or unreadable files, bad `--out` and argument errors exit with code 2 and a one-line message; no traceback
    is printed.
  - New FASTA checks: empty headers and non-letter characters in sequences.
  - A warning is given when no bacterial FASTA is supplied.
  - The cross-engine comparison is written to `summary.json` and `tables/cross_engine_comparison.tsv`.
  - Entrapment-calibrated sets are marked "not assessable" when the report lacks the score column. Previously they
    showed 0 targets.
  - Contaminant-list ids changed to `salter2014_table1_v2` (current), `salter2014_table1_v1` (superseded) and
    `extended_reagent_list_v1`.
  - Per-Python-version lock files; install instructions for stock Ubuntu; a reproducible public demonstration
    (`examples/public_demo_pxd055981/`).
