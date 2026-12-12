# BacTrace

`bactrace` assesses the evidence behind **bacterial-assigned protein identifications** in proteomic search
results from human-dominated samples such as plasma, serum, extracellular-vesicle preparations and other biofluids.

It is a downstream tool. It reads the outputs of an existing **DIA-NN** or **Spectronaut** search together with the
FASTA files that were searched, and reports, for every bacterial-assigned protein group:

- whether its peptides are specific (exact I/L-equivalent and one-substitution matches to human or contaminant
  sequences; peptides shared between protein groups or genera);
- how strong the protein-group evidence is (single peptide or multiple peptides; genus-resolved or taxonomically
  ambiguous);
- count-based entrapment diagnostics with explicit denominators and conflicting identities;
- contamination-aware evidence flags (versioned reagent-contaminant genus lists, blank detection, acquisition-order and
  proteome-depth diagnostics, missingness);
- optional group statistics (detection, conditional abundance, relative bacterial signal fraction, effect sizes, BH
  correction, covariate adjustment);
- a provenance manifest that records input checksums, the configuration and software versions.

It does **not** run, replace or redistribute any search engine. Installing and licensing DIA-NN or Spectronaut is the
user's responsibility.

## What the results mean, and what they do not

- **Specificity is database-relative.** "Absent from human" means absent from the human and contaminant FASTA files
  you supplied, and "genus-specific" means unique within the bacterial FASTA files you supplied. Neither is a statement
  of universal taxonomic uniqueness.
- **Observed entrapment fractions are descriptive.** Zero observed hits do not establish zero error. No scaled FDP, confidence bounds or adaptive thresholds are produced.
- **Contamination outputs are flags, not verdicts.** A genus on a contaminant list, detection in a blank, or an
  association with acquisition order or depth is evidence to weigh. None of them is proof of contamination, and their
  absence is not proof of biological origin.
- The original RC1 was tested with DIA-NN 2.7.0 and 1.9 reports (1.9: the public demonstration in
  `examples/public_demo_pxd055981/`) and Spectronaut 21.0 reports from timsTOF data. Other
  engines, versions, instruments and sample types are not claimed.

## Installation

**Python 3.10 to 3.12.** The validated release was tested on Python 3.10 and 3.12 on Linux (x86_64, Ubuntu), and
Python 3.11 lies between them but was not tested. `pyproject.toml` accepts Python 3.10 or newer; versions after 3.12,
macOS and Windows are untested. On Ubuntu the interpreter is called `python3`. See
[`docs/testing.md`](docs/testing.md) for exactly what was tested.

**From the release files (wheel or sdist).** Install into a virtual environment (see below):

```bash
python -m pip install bactrace-1.0.0-py3-none-any.whl    # pre-built wheel: no build step
python -m pip install bactrace-1.0.0.tar.gz              # sdist: built locally, needs setuptools>=77 (see "Offline")
bactrace --version                                       # prints: bactrace 1.0.0
```

The wheel contains the package only. The sdist also contains the tests, the documentation and the examples. Obtain the wheel and source distribution from the GitHub release or versioned software archive. Installation from PyPI is not documented.

**From the source tree.** Run the commands from the repository root (or from an unpacked sdist).

**Option A: standard library venv.** On Ubuntu this needs the `python3-venv` system package:
`sudo apt install python3-venv`, or `python3.X-venv` for a specific version.

```bash
python3 -m venv .venv
. .venv/bin/activate              # Windows (untested): .venv\Scripts\activate
python -m pip install ".[test]"   # inside the venv, "python" is available; drop "[test]" if you do not need pytest
bactrace --version
```

**Option B: [uv](https://docs.astral.sh/uv/).** No `python3-venv` is needed. `--seed` puts pip in the environment;
alternatively use `uv pip install`.

```bash
uv venv --seed .venv
. .venv/bin/activate
python -m pip install ".[test]"   # or, without --seed: uv pip install ".[test]"
```

**Offline installation from the source tree or the source distribution (sdist).** The build requires
`setuptools>=77` (`pyproject.toml`). By default pip builds in an isolated environment and downloads it, so an offline
`pip install ".[test]"` (or of the sdist) fails with "setuptools>=77 not found". Offline, either
(a) provide a `setuptools>=77` wheel in your local wheel directory (the one given to `--find-links`, with `--no-index`), or
(b) install `setuptools>=77` into the environment first and build without isolation:

```bash
python -m pip install --no-index --find-links /path/to/wheels "setuptools>=77"
python -m pip install --no-index --find-links /path/to/wheels --no-build-isolation ".[test]"
```

Installing a pre-built `bactrace` wheel offline does not need setuptools.

**Dependency locks (optional).** The lock files are the historical RC1 dependency sets. The validated commit was
tested with them as two of its four full-suite environments; see [`docs/testing.md`](docs/testing.md), which keeps
all test counts, skips and the separate distribution-installation checks in one place.

| Python | Lock file | Install command |
|---|---|---|
| 3.12 (tested) | `requirements-lock-py312.txt` | `python -m pip install -r requirements-lock-py312.txt` then `python -m pip install .` |
| 3.10 (tested) and 3.11 (untested) | `requirements-lock-py310.txt` | `python -m pip install -r requirements-lock-py310.txt` then `python -m pip install .` |

The 3.12 lock cannot be installed on Python 3.10 or 3.11, because numpy 2.5 requires Python 3.12. Offline, add
`--no-index --find-links /path/to/wheels` to both commands. The locks pin the runtime dependencies and pytest. Add
`--no-deps` to the second command to keep pip from changing the locked versions.

## Quick start: run the SYNTHETIC example

`examples/synthetic/` holds a small **synthetic** dataset that was built for software testing. It is not clinical or
experimental data. The folder also contains the expected outputs. It is in the source tree and the sdist, but not in
the wheel. It runs in a few seconds.

Synthetic example data generated by make_synthetic.py; intended to be released under the MIT licence of this repository.

```bash
cd examples/synthetic
sh run_example.sh my_output        # or run the bactrace command it contains
diff my_output/tables/protein_group_evidence.tsv expected_output/tables/protein_group_evidence.tsv
```

Run the tests with `python -m pytest` from the repository root; this needs `pip install ".[test]"`. What was tested,
in which environments, and which tests were skipped is recorded in [`docs/testing.md`](docs/testing.md). The
validation, including the findings of an independent AI validation agent (not external human peer review), is
summarised in [`docs/validation.md`](docs/validation.md).

The public demonstration in `examples/public_demo_pxd055981/` (a 1.28 GB download; `sh run_demo.sh` takes about 3
minutes) needs about 2.5 to 3 GB peak memory.

## Analysing your own data

```bash
bactrace validate --report report.parquet --fasta human:human.fasta --fasta bacterial:discovery:bacteria.fasta \
    --metadata metadata.tsv
bactrace run --report report.parquet \
    --fasta human:human.fasta --fasta contaminant:crap.fasta \
    --fasta bacterial:discovery:bacteria.fasta --fasta entrapment:entrapment.fasta \
    --metadata metadata.tsv --config my_config.json --out results/
```

- **`--fasta ROLE:PATH`** (repeatable): ROLE is one of `human`, `bacterial`, `contaminant`, `entrapment` or `auto`.
  - `auto` classifies each record by its header, using rules in the configuration.
  - Bacterial inputs can also be written `bacterial:discovery:PATH` (a broad reference chosen before seeing the data) or
    `bacterial:candidate:PATH` (proteins preselected from earlier results). Specificity and entrapment statements apply
    only to the database actually searched.
- **`--metadata`** is a TSV with a required `run` column. Optional columns are `sample_id`, `group`, `block`,
  `acq_order`, `is_blank` and any numeric covariates. Without group labels, the identification, specificity, entrapment
  and QC modules still run, and the statistics step is skipped.
- **Subcommands:**

  | Subcommand | Module | Purpose |
  |---|---|---|
  | `validate` | 1 | Check inputs |
  | `build-db` | 2 | Build the reference manifest and, optionally, seeded entrapment generation |
  | `specificity` | 3 | Peptide specificity |
  | `entrapment` | 4 | Entrapment count diagnostics |
  | `qc` | 5 | Contamination and QC flags |
  | `stats` | 6 | Group statistics |
  | `run` | 1, 3–7 | Validation, specificity, entrapment, QC, statistics and the report (not `build-db`, Module 2) |
  | `flag-genera` | 5 | Contaminant flags for any table with a genus column |
  | `list-contaminant-lists` | | List the bundled genus lists |
  | `init-config` | | Write the default configuration |

- `--compare-report` (on `run`) adds a cross-engine comparison.

See `docs/usage.md`, `docs/input_formats.md`, `docs/outputs.md`, `docs/configuration.md` and `docs/methods.md`.

## Interpreting the outputs

`results/report.html` (also `report.md`) is the human-readable summary. The machine-readable results are
`summary.json` and the files in `tables/`. `provenance.json` records the input checksums, the configuration hash, the
software and dependency versions and the command line; `SHA256SUMS` checksums every output. See `docs/outputs.md`
for column definitions.

## Contaminant-genus lists and reproducing earlier flags

The contaminant-genus lists are versioned, and a released list is never edited in place. Since 1.0.0 the default
configuration uses `salter2014_table1_v2`, `extended_reagent_list_v2` and the synonym table `genus_synonyms_v2`.
Before 1.0.0 the default was `extended_reagent_list_v1` and `genus_synonyms_v1`. Version 2 drops five genera
(Agrobacterium, Ensifer, Herminiimonas, Shinella, Sinorhizobium) for which no literature source could be established,
and two optional synonym entries. Every output records the list ids and versions used.

The version 1 lists are still shipped, unchanged. To reproduce flags made with them, pass this configuration with
`--config`:

```json
{"contamination": {"lists": ["salter2014_table1_v2", "extended_reagent_list_v1"], "synonyms": "genus_synonyms_v1"}}
```

See `docs/contaminant_lists.md` for the provenance of every list and version, and `bactrace list-contaminant-lists`
for their status.

## Availability and requirements

| Item | Value |
|---|---|
| Project name | BacTrace |
| Project home page | Repository containing this README |
| Version | 1.0.0 |
| Operating system(s) | Tested on Linux (x86_64; RC1 on Ubuntu 26.04 LTS); expected to work on macOS/Windows (pure Python) but untested |
| Programming language | Python (tested 3.10 and 3.12; `pyproject.toml` requires >= 3.10) |
| Other requirements | numpy, pandas, scipy, pyarrow (versions in `pyproject.toml`; RC1 validated sets in `requirements-lock-py312.txt` and `requirements-lock-py310.txt`). Search-engine outputs from DIA-NN or Spectronaut, produced by the user. |
| License | MIT (see LICENSE) |
| RRID | Not yet registered |
| bio.tools ID | Not yet registered (register after owner approval of a public release) |
| Workflow registration | Deferred: no WorkflowHub/RO-Crate record is part of this release |

## Getting help, reporting issues, contributing

Please report bugs and request features through the repository issue tracker. Citation information is in `CITATION.cff`.
Contribution guidelines are in `CONTRIBUTING.md`.

## Citation

See `CITATION.cff` for software citation metadata. Cite the version-specific archive DOI when available.
