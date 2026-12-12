# Testing record

This page is the **only** place in the documentation that gives test counts. Other documents link here and do not
repeat the numbers.

## How to run the tests

```bash
python -m pip install ".[test]"      # or install a wheel/sdist, then run pytest from the source tree
python -m pytest                     # from the repository root
```

`tests/test_release_hygiene.py::test_sdist_is_complete_enough_to_run_its_own_tests` builds an sdist in a temporary
directory with `setuptools.build_meta`. If `setuptools` is not installed in the test environment, this test is
**skipped**, not failed. Other tests do not need setuptools.

## Validated commit: test matrix

The final validation matrix was run on BacTrace Git commit `c9368fdb483c742e460ae18062792db39d2abeb9` (version
string `1.0.0rc2`; 176 tests). It was run on Linux x86_64 (kernel 7.0, glibc 2.43) from a fresh clone of that commit.
The 1.0.0 release tree differs from that commit only by the changes listed in
[`release_provenance.md`](release_provenance.md). These changes include additional release-hygiene tests, so the
1.0.0 suite has more than 176 tests.

There are two separate kinds of check. Do not add them together.

### (a) Four full-suite environments

The complete `pytest` suite was run in each environment, with the package installed from the source tree.

| Environment | Python | Dependencies | Passed | Failed | Skipped |
|---|---|---|---|---|---|
| py3.10 plain | 3.10.22 | `pip install ".[test]"`, resolved: numpy 2.2.6, pandas 2.3.3, pyarrow 25.0.1, scipy 1.15.3 | 176 | 0 | 0 |
| py3.10 locked | 3.10.22 | `requirements-lock-py310.txt`, then `pip install --no-deps .` | 176 | 0 | 0 |
| py3.12 plain | 3.12.15 | `pip install ".[test]"`, resolved: numpy 2.5.5, pandas 3.1.2, pyarrow 26.0.1, scipy 1.18.1 | 175 | 0 | 1 |
| py3.12 locked | 3.12.15 | `requirements-lock-py312.txt`, then `pip install --no-deps .` | 175 | 0 | 1 |

**Skipped test (Python 3.12 only, both environments):**
`tests/test_release_hygiene.py::test_sdist_is_complete_enough_to_run_its_own_tests`. The cause is that `setuptools`
was not installed in the Python 3.12 virtual environments, because Python 3.12 `venv` no longer installs it. The test
passed in both Python 3.10 environments. The sdist itself was built and installed separately (see (b)). No other
test was skipped, and no test failed.

### (b) Four distribution-installation checks

These checks are **not** runs of the test suite. The wheel and the sdist were built once with `python -m build`. Each
was then installed into a fresh environment, and the installed command line was exercised:

| Check | Python | Result |
|---|---|---|
| wheel | 3.10.22 | all checks passed |
| wheel | 3.12.15 | all checks passed |
| sdist | 3.10.22 | all checks passed |
| sdist | 3.12.15 | all checks passed |

Each check ran:
- `bactrace --version`;
- `--help` for the main parser and every subcommand;
- `list-contaminant-lists` and `init-config`;
- `pip check`;
- `bactrace validate` on the synthetic inputs;
- the synthetic example, from a copy of `examples/synthetic/` outside the repository.

All 17 deterministic output files were byte-identical to `examples/synthetic/expected_output/` in every check. Only
`provenance.json` and its checksum line differ, because they record the environment. These checks compared against
the expected output of the validated commit. Four of those files (`config_used.json`, `summary.json`, `report.md`,
`report.html`) were later regenerated for the version 2 default contaminant lists; only the recorded list ids and the
configuration hash changed. The previous files are kept in `tests/data/expected_v1_lists/`. A configuration naming
the version 1 lists reproduces them byte for byte (see `examples/synthetic/README.md`). The checks on the release
commit are recorded in the next section.

## Release commit: final test matrix

Release matrix executed on commit `16ee86b6d6d5034b2249ee7e46adf2adcc465d0f` (fresh clone, memory-capped transient
units). The release commit differs from it only in `docs/` and `tests/` (this table, the "Known limits of the
precursor identity" section of `docs/input_formats.md`, and the test that guards this record); `src/` is unchanged, so
the wheel is byte-identical (sha256 below) and the sdist was rebuilt from the release commit. After the last commit the
full suite was run again on the release tree: 259 passed on Python 3.10, and 258 passed with 1 skipped on Python 3.12
(environments without `setuptools`); the sdist of the release commit was then installed on 3.10 and 3.12 and the
synthetic example reproduced (17 of 17 files byte-identical).

### (a) Four full-suite environments

| Environment | Python | Dependencies | Passed | Failed | Skipped |
|---|---|---|---|---|---|
| py3.10 plain | 3.10.22 | `pip install ".[test]"`, resolved: numpy 2.2.6, pandas 2.3.3, pyarrow 25.0.1, scipy 1.15.3 | 259 | 0 | 0 |
| py3.10 locked | 3.10.22 | `requirements-lock-py310.txt`, then `pip install --no-deps .` (same versions) | 259 | 0 | 0 |
| py3.12 plain | 3.12.15 | `pip install ".[test]"`, resolved: numpy 2.5.5, pandas 3.1.2, pyarrow 26.0.1, scipy 1.18.1 | 258 | 0 | 1 |
| py3.12 locked | 3.12.15 | `requirements-lock-py312.txt`, then `pip install --no-deps .` (same versions) | 258 | 0 | 1 |

The one skipped test on Python 3.12 is `tests/test_release_hygiene.py::test_sdist_is_complete_enough_to_run_its_own_tests`: the 3.12 environments contain no `setuptools`, so the test cannot build an sdist there (it runs on 3.10, where setuptools is present).

### (b) Four distribution-installation checks

Wheel and sdist built from the commit with `SOURCE_DATE_EPOCH` (sdist normalised: owner `root`/`root`, uid/gid 0, every
member mtime = `SOURCE_DATE_EPOCH`, sorted members, gzip header mtime 0). Each check: install into a fresh environment,
`bactrace --version`, `pip check`, `bactrace validate` and the synthetic example from a copy outside the repository,
17 of 17 deterministic files byte-identical to `examples/synthetic/expected_output/`.

| Check | Python | Artefact sha256 | Result |
|---|---|---|---|
| wheel | 3.10.22 | `ef5f6da5446547bf0a19af1190a43b115faf7a9c2c77085b91ea89c465f2e28e` | all steps passed; 17/17 byte-identical |
| wheel | 3.12.15 | `ef5f6da5446547bf0a19af1190a43b115faf7a9c2c77085b91ea89c465f2e28e` | all steps passed; 17/17 byte-identical |
| sdist | 3.10.22 | sdist of the release commit: sha256 in the release's `SHA256SUMS` (a file inside the sdist cannot contain the sdist's own hash). The matrix installed the sdist of `16ee86b6` (`bcc036909d529e8fa0833e192f728b9e946c8e59be7b273aaf0a5e561b8e8b1e`), which differs from the release sdist only in `docs/` and `tests/` | all steps passed; 17/17 byte-identical |
| sdist | 3.12.15 | sdist of the release commit: sha256 in the release's `SHA256SUMS` (a file inside the sdist cannot contain the sdist's own hash). The matrix installed the sdist of `16ee86b6` (`bcc036909d529e8fa0833e192f728b9e946c8e59be7b273aaf0a5e561b8e8b1e`), which differs from the release sdist only in `docs/` and `tests/` | all steps passed; 17/17 byte-identical |

### Public benchmark (PXD055981 subset)

Run through the installed 3.12 package: all eight reference values reproduced (385, 245, 83, 85, 2.338, 402, 402,
-0.404), see `examples/public_demo_pxd055981/expected_summary.json`.

### Not tested

- Python 3.11 and 3.13 are not part of the matrix. The CI configuration also runs 3.13, but no CI result is recorded
  here.
- macOS and Windows are not tested.
- The historical release-candidate validation did not rerun real DIA-NN 2.x reports. The final release preparation separately reported internal compatibility checks on existing clinical search outputs; no private inputs are distributed.

## Earlier independent AI validation (before the final fixes)

An independent AI validation agent (not external human peer review) tested an earlier staged package. That package
was staged before the last three code fixes and twelve documentation fixes. The agent installed it as a wheel on
Python 3.12 and 3.10 and as an sdist on Python 3.12, and ran the test suite of that package in all three: 135 passed
and 1 skipped (the same setuptools-dependent sdist test) in each. Its findings were fixed before the validated commit;
see `CHANGELOG.md`.


## Final packaging and public benchmark record

The supplied release snapshot identifies private release commit `64bfcd8748f54670c8a92e74fcea33282cb6537f`. Its release-preparation logs report successful `download.sh` and `run_demo.sh` execution, all six public input checksums matching, and all eight automated benchmark comparisons passing. The clinical compatibility record reports 41 exact matches, five intentionally removed outputs and two documented historical definition differences across 48 checks. This was internal verification, not external peer review. Private clinical inputs are not distributed.

The public-deposit preparation changes only citation/licence metadata, documentation and the citation metadata test, not `src/` or the scientific reference files. The hashes of the earlier tested distributions above identify those earlier builds, not the newly packaged distributions. The current distribution checksums accompany the release assets.
