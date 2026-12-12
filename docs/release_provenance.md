# Release provenance: 1.0.0 versus the validated commit

The validation of BacTrace was carried out on Git commit `c9368fdb483c742e460ae18062792db39d2abeb9`, with version string `1.0.0rc2`.
That commit is part of the private development history and is not included in the public repository.
The table below lists every file of the 1.0.0 release tree that differs from that commit. It was generated
from Git with `git diff --name-status -M c9368fdb483c` and was not written by hand.

The files under `src/` that change are:
- the version string (`src/bactrace/__init__.py`);
- the contaminant-genus data: the new list versions `extended_reagent_list_v2` and `genus_synonyms_v2`, the
  default configuration (`src/bactrace/data/default_config.json`), which now names them, the list registry
  in `contamination.py`, and `bactrace list-contaminant-lists` (`cli.py`), which now also shows the synonym
  tables and the registry status. Every version 1 list file (`salter2014_table1_v1.json`,
  `extended_reagent_list_v1.json`, `genus_synonyms_v1.json`) is byte-identical to the validated commit and is
  therefore not listed; the current status of these files, including the corrected description of
  `salter2014_table1_v1`, is recorded in the registry in `contamination.py`. `docs/contaminant_lists.md` and
  `CHANGELOG.md` give each change and its effect;
- the precursor-identity correction (`reports.py`, `entrapment.py`, `contamination.py`, `validate.py`; see
  "Precursor identity" in `docs/validation.md` and `CHANGELOG.md`). This is the only change to the analysis code
  (the Python modules). The switch of the default contaminant lists is a change of packaged data and configuration,
  not of code, but it also changes scientific output: with the defaults, five genera are no longer flagged (see
  `docs/contaminant_lists.md`).

Synthetic expected outputs: 13 of the 17 deterministic files are byte-identical. `config_used.json`,
`summary.json`, `report.md` and `report.html` were regenerated for the version 2 default lists. Only the
recorded list ids and versions and the configuration hash changed. A configuration naming the version 1 lists
reproduces the validated files byte for byte (`tests/data/expected_v1_lists/`). In `provenance.json` only the
`version` field changed.

| File | Change | Category |
|---|---|---|
| `CHANGELOG.md` | modified | documentation |
| `CITATION.cff` | modified | version and packaging metadata |
| `CONTRIBUTING.md` | modified | documentation |
| `MANIFEST.in` | modified | version and packaging metadata |
| `README.md` | modified | documentation |
| `docs/configuration.md` | modified | documentation |
| `docs/contaminant_lists.md` | modified | documentation |
| `docs/input_formats.md` | modified | documentation |
| `docs/methods.md` | modified | documentation |
| `docs/release_provenance.md` | added (this file) | documentation |
| `docs/testing.md` | added | documentation |
| `docs/validation.md` | modified | documentation |
| `docs/workflow/WORKFLOW_DESCRIPTION.md` | deleted | documentation |
| `docs/workflow/ro-crate-metadata.json` | deleted | documentation |
| `examples/public_demo_pxd055981/README.md` | modified | documentation |
| `examples/public_demo_pxd055981/expected_summary.json` | modified | documentation |
| `examples/synthetic/README.md` | modified | documentation |
| `examples/synthetic/expected_output/SHA256SUMS` | modified | expected output checksums (provenance.json version field; 4 regenerated files) |
| `examples/synthetic/expected_output/config_used.json` | modified | expected output (recorded list ids and configuration hash only; default-list switch) |
| `examples/synthetic/expected_output/provenance.json` | modified | expected output (version field only) |
| `examples/synthetic/expected_output/report.html` | modified | expected output (recorded list ids and configuration hash only; default-list switch) |
| `examples/synthetic/expected_output/report.md` | modified | expected output (recorded list ids and configuration hash only; default-list switch) |
| `examples/synthetic/expected_output/summary.json` | modified | expected output (recorded list ids and configuration hash only; default-list switch) |
| `pyproject.toml` | modified | version and packaging metadata |
| `src/bactrace/__init__.py` | modified | version and packaging metadata |
| `src/bactrace/cli.py` | modified | source code |
| `src/bactrace/contamination.py` | modified | source code |
| `src/bactrace/data/contaminant_genera/extended_reagent_list_v2.json` | added | contaminant-list data and provenance |
| `src/bactrace/data/contaminant_genera/genus_synonyms_v2.json` | added | contaminant-list data and provenance |
| `src/bactrace/data/default_config.json` | modified | contaminant-list data and provenance |
| `src/bactrace/entrapment.py` | modified | source code |
| `src/bactrace/reports.py` | modified | source code |
| `src/bactrace/validate.py` | modified | source code |
| `tests/data/expected_v1_lists/README.md` | added | tests |
| `tests/data/expected_v1_lists/config_used.json` | added | tests |
| `tests/data/expected_v1_lists/report.html` | added | tests |
| `tests/data/expected_v1_lists/report.md` | added | tests |
| `tests/data/expected_v1_lists/summary.json` | added | tests |
| `tests/test_contamination_qc.py` | modified | tests |
| `tests/test_followup_fixes.py` | modified | tests |
| `tests/test_list_versions.py` | added | tests |
| `tests/test_precursor_identity.py` | added | tests |
| `tests/test_release_1_0_0.py` | added | tests |
| `tests/test_release_hygiene.py` | modified | tests |


## Public-deposit packaging layer

The public-deposit preparation uses the release tree supplied with private commit `64bfcd8748f54670c8a92e74fcea33282cb6537f` as its direct baseline. The original comparison with the earlier validated commit is retained above. A subsequent packaging-only layer updates citation and licence metadata, README, contributing instructions, changelog, testing and validation documentation, public demonstration README and citation metadata regression test. The scientific implementation, packaged configuration and reference lists, and deterministic example data are unchanged. The eventual public repository commit is a distinct identifier.
