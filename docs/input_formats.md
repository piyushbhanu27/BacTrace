# Input formats

## Search-engine reports (`--report`)

The format is detected automatically from the column names. Use `--format` to force it.

| Format | Tested with | Required columns | Optional columns used |
|---|---|---|---|
| `diann` (parquet or tsv) | DIA-NN 2.7.0 (`report.parquet`); DIA-NN 1.9 (`*.parquet` main report) | `Run` (or `File.Name`), `Protein.Group`, `Stripped.Sequence`, `Q.Value` | `Protein.Ids`, `Modified.Sequence`, `Precursor.Charge`, `Precursor.Id`, `Decoy`, `Global.Q.Value`, `PG.Q.Value`, `Global.PG.Q.Value`, `Precursor.Normalised` / `Precursor.Quantity`, `PG.MaxLFQ` |
| `spectronaut` (tsv) | Spectronaut 21.0 long ("normal") reports with precursor columns | `R.FileName`, `PG.ProteinAccessions`, and `PEP.StrippedSequence` or `EG.ModifiedSequence` or `EG.PrecursorId` | `EG.ModifiedSequence` / `EG.ModifiedPeptide`, `EG.PrecursorId` / `FG.Id`, `FG.Charge`, `EG.IsDecoy`, `EG.Qvalue`, `EG.GlobalPrecursorQvalue`, `PG.QValue (Run-Wise)`, `PG.Qvalue`, `EG.TotalQuantity (Settings)`, `PG.Quantity` |
| `spectronaut_pg_pivot` (tsv) | Spectronaut protein pivot report (`[n] run.PG.Quantity` columns) | `PG.ProteinAccessions`, `*.PG.Quantity` | none |

The pivot format is accepted for quantification only. It contains no peptide evidence, so peptide specificity and
entrapment are not available for it. It has no precursor quantities either: when the report has none, run signal
and the blank comparison use protein-group quantities (as with `stats.signal_quantity_level = protein_group`) and a
note says so.

**Run names**
- Directory parts and the extensions `.d`, `.raw`, `.mzML`, `.wiff` and `.dia` are removed.
- Spaces inside run names are kept.

**Decoys**
- Rows with `Decoy = 1` (DIA-NN with `--report-decoys`) or `EG.IsDecoy = True` are removed before anything is counted.
- The number removed is reported.
- When a report has no decoy column, every row is treated as a target, and a note says so.

**Precursor identity**

Each row's precursor identity (`precursor_id`) is chosen per row, in this order:
1. The native precursor identifier, when the column exists and the row's value is not empty: DIA-NN `Precursor.Id`;
   Spectronaut `EG.PrecursorId`, then `FG.Id`.
2. Otherwise, the modified peptide sequence plus the charge (DIA-NN `Modified.Sequence`; Spectronaut
   `EG.ModifiedSequence` or `EG.ModifiedPeptide`), written in the notation of the native identifier of the format, so
   that a precursor whose native identifier is blank on some rows gets the same identity as on its other rows:
   - DIA-NN: modified sequence and charge without a separator, as in `Precursor.Id`:
     `AAAAM(UniMod:35)AAK` + `2` → `AAAAM(UniMod:35)AAK2`;
   - Spectronaut: modified sequence (with its leading and trailing underscores and bracketed modifications), `.`,
     charge, as in `EG.PrecursorId` and `FG.Id`: `_AAAAM[Oxidation (M)]AAK_` + `2` → `_AAAAM[Oxidation (M)]AAK_.2`.

   Spectronaut default exports often have no `EG.PrecursorId` or `FG.Id` column, so this is the usual identity for
   them. A note gives the number of such rows. When the report also has rows with both a native identifier and a
   modified sequence, and some of them do not follow this notation, a note and a validation warning say so (a
   precursor could then get two identities).
3. Only when the row has no modification information at all (no modified-sequence column, or an empty value): the
   stripped sequence plus the charge. Precursor identity then cannot distinguish modified variants of one peptide at
   one charge. The note and a validation warning give the number of such rows.
4. A row without a native identifier, a modified sequence and a stripped sequence has no precursor identity. It is
   kept, it is never a duplicate of another row, and it adds its own quantity to the run totals. A note gives the
   number of such rows.

Each row is counted in exactly one of the notes of rules 2-4 (rows with a native identifier in none).

**Charge.** The charge is read as an integer before it is joined to the sequence: `2`, `2.0` and a floating-point or
integer column all give `2`. A missing, unreadable or non-integer charge is written as `?` (`AAAAMAAK?`,
`_AAAAMAAK_.?`), and a note gives the number of such rows. The identity therefore never depends on the pandas version.

The run is always a separate key. A precursor-by-run unit is (run, `precursor_id`).

**Duplicated rows**
- Some rows repeat one precursor in one run with the same protein assignment: the same run, precursor identity,
  `protein_group` and `protein_ids`. Examples are exact duplicate lines, or one row per fragment ion in a Spectronaut
  export, where the precursor quantity is repeated on every row. Such rows are kept once after filtering, so the
  precursor is counted and quantified once.
- The number removed is recorded as `duplicate_precursor_rows_removed` in `summary.json`, and validation warns.
- Distinct modified precursors that share a stripped sequence and charge have different precursor identities (rule 1
  or 2 above), so they are never removed as duplicates. The exception is a report without any modification
  information (rule 3).
- One row with the native identifier and one row with a blank native identifier for the same precursor and protein
  assignment have the same identity (rule 2 uses the native notation), so they are a duplicate and are kept once.
- Rows without a precursor identity (rule 4) are never removed as duplicates. They add their quantity to `total_quantity`
  but are not counted in `n_precursors`.

**Known limits of the precursor identity**
- A missing or unreadable charge is written as `?`. Two rows of one sequence without a charge therefore have the same
  identity (`SEQUENCE?`); in one protein group they are treated as duplicates and the first row is kept, in different
  groups the maximum is used. The note on rows without a charge gives their number.
- A Spectronaut export that has `EG.PrecursorId` but no `EG.ModifiedSequence` or `EG.ModifiedPeptide` column, and with a
  blank `EG.PrecursorId` on some rows, falls back to rule 3 (stripped sequence plus charge, without the `_SEQ_.z`
  notation of the native id). The same precursor then has two identities and is counted twice. Rule 2 (modified sequence
  in native notation) does not apply, so the notation-mismatch warning is not given. Such exports are expected to be rare.
- Whitespace around a native identifier is not removed; `SEQK3 ` and `SEQK3` are two identities.
- Genuine duplicate rows with different quantities keep the first row, not the maximum. Rows of one precursor under
  different protein groups use the maximum. For DIA-NN and Spectronaut precursor quantities the two agree.

**One precursor assigned to several protein groups**
- A precursor can appear in one run under several protein groups or protein-id sets, one row each. These rows are
  not duplicates. All of them are kept for assignment-based counts: protein-group evidence, `n_shared_peptides`,
  protein-group counts and entrapment class counts.
- In a run total, the precursor's quantity counts once. Precursor-level run sums count each (run, `precursor_id`) once.
  If its rows disagree, the largest quantity is used; for DIA-NN and Spectronaut precursor quantities they agree. The
  sums affected are `total_quantity`, `bacterial_quantity`, the signal fractions and the cross-engine quantities.
- A precursor counts towards `bacterial_quantity` when at least one of its rows in the run is assigned only to
  bacterial proteins. This is the existing row-level assignment class: `pid_roles` is `bacterial`, the rows of
  `bacterial` class in the entrapment counts. It is counted once, even when it has several such rows. A precursor
  that is also assigned to a human or contaminant group still counts once in `total_quantity`.
- The contaminant-listed and not-listed fractions split the bacterial rows by protein group. A precursor assigned to
  both a listed and a not-listed bacterial group counts once in each fraction.
- Per-protein-group quantities are assignment-based, so a shared precursor contributes to each of its groups. These
  include the blank comparison, the per-group abundance tests (when protein-group quantities are absent) and the
  protein-group-level run signal.

**Missing q-values or quantities**
- These become NaN.
- Empty cells, `NaN`, `NA` and `Filtered` are read as missing silently. Any other text in a numeric column is also
  read as NaN, and validation warns with the number of such values.
- A NaN q-value never passes a q filter.
- A filter whose column is entirely absent is skipped, and a note says so.

## FASTA files (`--fasta ROLE[:KIND]:PATH`)

| Role | Meaning |
|---|---|
| `human` | Host sequences (exact and one-substitution screens) |
| `contaminant` | Laboratory contaminants such as cRAP |
| `bacterial` | Bacterial targets. KIND is `discovery` (a broad reference chosen a priori) or `candidate` (proteins/taxa preselected from earlier results). Default: `discovery`. |
| `entrapment` | Entrapment sequences (shuffled, reversed or foreign). `ENTRAP_<k>_<accession>` names enable target-entrapment pairing. |
| `auto` | Each record is classified by the ordered header rules in `reference.header_role_rules`. Records that match no rule receive `reference.auto_default_role`, which is `bacterial` by default. |

**Accessions**
- UniProt `sp|P12345|NAME` is read as `P12345`.
- `ref|WP_1.1|` is read as `WP_1.1`.
- Any other token is used unchanged.
- Report protein ids are matched against both the full token and the accession.

**Organism and taxonomy**
- The organism is read from `OS=` (UniProt) or from a trailing `[Organism]` (NCBI).
- The genus is its first word. Names that do not start with a genus give no genus: a lower-case first word
  (`uncultured bacterium`), a family or order name (`Lachnospiraceae bacterium`, `Clostridiales bacterium`) or a higher
  taxon followed by `bacterium`/`archaeon` (`Firmicutes bacterium`). Records without a genus never make a peptide
  genus-specific.
- `--taxonomy TSV` (columns `accession`, `genus`, and optionally `species` and `organism`) overrides the taxonomy taken
  from headers.

**Validation**
- Control characters are removed and counted, including headers hidden behind a 0x1A byte.
- Duplicate accessions and duplicate sequences are reported.
- Empty sequences and text before the first header are reported.

## Metadata (`--metadata`, TSV)

| Column | Required | Meaning |
|---|---|---|
| `run` | yes | Must equal the engine run name, without extension |
| `sample_id` | no | De-identified sample code |
| `group` | no | Any labels. Contrasts are defined in the configuration. |
| `block` | no | Acquisition block or batch |
| `acq_order` | no | Numeric acquisition order |
| `is_blank` | no | 1/true/yes for blank runs |
| other | no | Numeric covariates named in `stats.covariates` |

**Reconciliation with the report**
- A run in the report that is not in the metadata is an error.
- A metadata run with no rows in the report is reported as `MISSING_ACQUISITION`. It is never treated as zero signal.
- A run that is present in the report but has no row left after decoy removal and q filtering is `MEASURED` with zero
  identifications (zero bacterial signal; its signal fraction is undefined and it is left out of the signal-fraction
  tests). Blank denominators (`n_blank_runs`) count measured blanks only.
