# Usage

```text
bactrace validate   --report R [--fasta ROLE:PATH ...] [--metadata M] [--out DIR]
bactrace build-db   --fasta ROLE:PATH ... [--generate-entrapment shuffle|reverse --fold K --seed N] [--write-fasta] --out DIR
bactrace specificity --report R --fasta ... [--metadata M] [--config C] --out DIR
bactrace entrapment  --report R --fasta ... (needs entrapment sequences)          --out DIR
bactrace qc          --report R --fasta ... --metadata M                           --out DIR
bactrace stats       --report R --fasta ... --metadata M (with group labels)      --out DIR
bactrace run         --report R --fasta ... [--metadata M] [--compare-report R2] [--skip-validation] --out DIR
bactrace flag-genera --table T --genus-column COL [--lists ID ...] --out T2
bactrace list-contaminant-lists
bactrace init-config --out config.json
```

**Exit codes**

| Code | Meaning |
|---|---|
| 0 | Success |
| 1 | Input validation found errors. Details are in `validation.json`, and the analysis is not run. |
| 2 | Missing or unreadable file, invalid argument, or invalid configuration. A one-line `ERROR:` message is printed on stderr. |

**Validation before analysis.** `run`, the module subcommands and `build-db` first perform the same checks as
`validate` and write `validation.json` to the output directory.
- On FAIL they stop with exit code 1.
- `--skip-validation` forces the analysis anyway. It prints a warning, and the override is recorded in
  `validation.json`, `summary.json`, `provenance.json` and the report.
- Warnings, such as "no bacterial FASTA supplied", never stop the run. They are printed and recorded.

## Typical workflow

1. Build the search database outside this tool, or use `build-db` to record a manifest and optionally generate seeded
   entrapment sequences to add to the database you search.
2. Search with DIA-NN or Spectronaut. Installing and licensing the engine is the user's responsibility. For entrapment
   analysis, include the entrapment FASTA in the search. With DIA-NN, consider `--no-refine-q` and `--report-decoys`.
3. Check the inputs with `bactrace validate`.
4. Run `bactrace run` with the searched FASTA files, giving each its role.
5. Read `report.html`, then the tables. Cite the configuration hash and `provenance.json`.

## Compatibility configurations

Partial configuration files can reproduce the definitions of another analysis. `examples/configs/` contains two
examples:

- `prefiltered_spectronaut.json`: no further q filter, for reports the engine has already filtered.
- `count_diagnostics.json`: all four identification levels, with count-only diagnostics.


Every value is recorded in `config_used.json` and hashed in `provenance.json`.
