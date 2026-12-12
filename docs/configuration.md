# Configuration

`bactrace init-config --out my_config.json` writes the defaults (`src/bactrace/data/default_config.json`). Pass
`--config FILE` with any subset of keys; the file is merged over the defaults, and unknown keys are rejected with an
error (exit code 2), including keys that start with an underscore, so a typo such as `_q_precursor_max` is not silently
ignored. The only exceptions are the free-text documentation keys `_doc` and `_comment`, accepted at any level. Values
of the wrong type or out of range are also rejected with exit code 2 (checks in `src/bactrace/config.py`). The full
configuration and its sha256 are written to every output directory (`config_used.json`, `provenance.json`).

Every key of the default configuration is listed below (a test checks that this table and `default_config.json`
contain the same keys).

| Key | Default | Meaning |
|---|---|---|
| `config_version` | 2 | Configuration schema. Must be 2; schema 2 rejects the legacy ratio, confidence, paired-estimator and adaptive-threshold options. |
| `_doc` | (free text) | Documentation only; not read. |
| `reference.header_role_rules` | three ordered rules: entrapment, human, contaminant (full patterns below the table) | Ordered list of `{pattern, role}` objects: regular expressions applied to FASTA headers of `auto` inputs; the first match wins. Roles: `human`, `bacterial`, `contaminant`, `entrapment`. |
| `reference.auto_default_role` | `bacterial` | Role of `auto` records that match no rule |
| `reference.strict_fasta` | false | If true, empty sequences, sequence lines before the first header and files without records are errors; otherwise they are counted and reported |
| `reference.digestion.rule` | `K*,R*` | Cleavage rule for the theoretical reference composition: `K*,R*` or `trypsin/P` |
| `reference.digestion.missed_cleavages` | 1 | Integer >= 0 |
| `reference.digestion.min_length` | 7 | Minimum peptide length (integer >= 1, not above `max_length`) |
| `reference.digestion.max_length` | 30 | Maximum peptide length (integer >= 1) |
| `filters.exclude_decoys` | true | Must be true or false. In 1.0.0 decoy rows are **always** excluded from target and entrapment counts; this value is checked but not read, so `false` does not include decoys. |
| `filters.q_precursor_max` | 0.01 | Run-level precursor q filter; `null` disables it |
| `filters.q_precursor_global_max` | null | Optional experiment-wide precursor q filter |
| `filters.q_pg_run_max` | 0.01 | Run-level protein-group q filter; `null` disables it |
| `filters.q_pg_global_max` | null | Optional experiment-wide protein-group q filter |
| `specificity.il_equivalent` | true | Treat I and L as identical. Strict matches are reported as well. |
| `specificity.one_substitution_screen` | true | Search for windows at Hamming distance 1 from human and contaminant sequences |
| `specificity.one_substitution_blocks_support` | true | Whether a one-substitution peptide is excluded from supporting evidence |
| `specificity.min_supporting_peptides_multi` | 2 | Peptides needed for a multi-peptide class |
| `specificity.min_genus_specific_peptides_resolved` | 2 | Genus-specific peptides needed for `genus_resolved` |
| `entrapment.levels` | precursor_run, peptide, protein_group | Units for descriptive counts (also allowed: `precursor`) |
| `contamination.lists` | `salter2014_table1_v2`, `extended_reagent_list_v2` | Ordered list ids, or paths to JSON files; the first list that contains a genus gives its label (see `docs/contaminant_lists.md`, which also shows how to name the superseded v1 lists to reproduce historical flags) |
| `contamination.synonyms` | `genus_synonyms_v2` | Synonym table (id or path) |
| `contamination.apply_all_synonyms` | false | If true, also apply synonym entries with `apply_by_default` = false (the default table `genus_synonyms_v2` has none; the superseded `genus_synonyms_v1` has two) |
| `stats.enabled` | true | If false, the statistics step is skipped |
| `stats.group_column` | `group` | Metadata column with the group labels |
| `stats.contrasts` | `all_pairs` | Or a list of `{name, case:[…], control:[…]}` |
| `stats.covariates` | [`depth`] | `depth`, `block`, `acq_order` or any numeric metadata column |
| `stats.signal_quantity_level` | `precursor` | Or `protein_group` (sum of protein-group quantities per run). A report without any precursor quantity (protein-group pivot) uses `protein_group`, with a note. |
| `stats.depth_measure` | `n_precursors` | Or `n_protein_groups` |
| `stats.min_detected_per_group` | 3 | Minimum detecting runs per arm for the conditional-abundance test |
| `stats.ci_level` | 0.95 | Confidence level of the Welch and covariate-adjusted intervals, within (0, 1) |
| `stats.seed` | 20261204 | Seed for any random procedure |
| `report.title` | `bactrace analysis report` | Title of `report.md` and `report.html` |

**Default `reference.header_role_rules`.** The full patterns (Python regular expressions, searched in the FASTA
header), in the order in which they are tried; the first match wins:

```json
"header_role_rules": [
 {"pattern": "^(ENTRAP|ENTR_|entrapment)", "role": "entrapment"},
 {"pattern": "OS=Homo sapiens|OX=9606( |$)|_HUMAN( |$)|^HUMAN_", "role": "human"},
 {"pattern": "OS=crap|^CONT_|^cRAP|^contam|^Cont_", "role": "contaminant"}
]
```

Configuration schema 2 rejects legacy ratio, confidence, paired-estimator and adaptive-threshold options. Generate a
fresh configuration and reapply only supported settings.
