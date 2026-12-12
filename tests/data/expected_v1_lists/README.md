# Synthetic expected output with the version 1 contaminant lists (historical reference)

These four files are the synthetic example's expected output (`examples/synthetic/expected_output/`) **as it was before
the 1.0.0 default switch** to `extended_reagent_list_v2` and `genus_synonyms_v2`. They were produced with the earlier
default configuration, which named `salter2014_table1_v2`, `extended_reagent_list_v1` and `genus_synonyms_v1`. They are
byte-identical to the files at the validated commit `c9368fdb483c742e460ae18062792db39d2abeb9` and at branch
`list-versions` (HEAD `31d2f7a`), and were copied from there unchanged.

| File | sha256 |
|---|---|
| `config_used.json` | `0dfdfc99555a52dd0eb42b5199923d46b5e5226a8fbec4b9a3d89c25c5d937ac` |
| `report.html` | `04b17a14e0738b03cb96cae48bcbdaad386f59aff3ab15de4666ea91fcece17f` |
| `report.md` | `a238daa596043e57e676914824c0b4fd28b8151948d0f0e36accbc5c41ecba87` |
| `summary.json` | `a1be7498322c9a14c382b79ae2f4894dc2c8c377e58f297dae781540dcf16ce2` |

They differ from the current expected files only in the recorded list and synonym-table ids and versions, and in the
configuration hash (`927cd73a6afa7407` instead of `94453adbaf6d7355`). See `examples/synthetic/README.md`.

`tests/test_list_versions.py::test_config_naming_the_v1_lists_reproduces_the_historical_synthetic_outputs` runs the
synthetic example with this configuration:

```json
{"contamination": {"lists": ["salter2014_table1_v2", "extended_reagent_list_v1"], "synonyms": "genus_synonyms_v1"}}
```

It checks that all 17 deterministic output files are byte-identical to the historical expected output. The four files
here are compared directly; the other 13 come from `examples/synthetic/expected_output/`, where they are unchanged. The
test also checks that the run records the original generation run's `config_sha256` (`927cd73a…`).

Do not edit or regenerate these files. They are a fixed historical reference.
