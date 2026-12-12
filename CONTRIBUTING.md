# Contributing

Contributions are welcome through the repository issue tracker and pull requests.

- **Bugs:** open an issue that includes the command, the `provenance.json` of the failing run (remove any private
  paths), the error message and, if possible, a minimal synthetic input that reproduces the problem. Never attach
  participant-level or otherwise restricted data.
- **Code:**
  - Fork, create a branch, add tests in `tests/` for every change, and run `python -m pytest`.
  - Keep every threshold and rule in the configuration, not in code.
  - Keep outputs traceable: any new table must be written through `reporting.Writer` so that it appears in `SHA256SUMS`.
- **New search-engine formats:** add a column map to `reports.py`, a small synthetic fixture and a test. Do not claim
  support for a format that has not been tested.
- **Contaminant lists:** add a new versioned JSON file to `src/bactrace/data/contaminant_genera/` with
  `list_id`, `label`, `version`, `status`, `citation` and `genera`, and give a citable source with its location
  (table or section) for every genus. Never edit a released list in place (see `docs/contaminant_lists.md`).
- **Style:** keep the code readable and the dependencies minimal (numpy, pandas, scipy, pyarrow).
