"""Regression tests for the follow-up fixes of the independent validation (items V1-V12)."""
import json

import pytest

from conftest import fasta_args, run_cli


# ------------------------------------------------- V1 (M4): build-db --fold must be >= 1
@pytest.mark.parametrize("fold", ["0", "-1", "-5", "1.5", "abc"])
def test_build_db_rejects_fold_below_one(example_dir, tmp_path, capsys, fold):
    out = tmp_path / "db"
    with pytest.raises(SystemExit) as e:
        run_cli(["build-db", *fasta_args(example_dir)[:2], "--fasta", f"bacterial:discovery:{example_dir}/bacteria.fasta",
                 "--generate-entrapment", "shuffle", "--fold", fold, "--out", out])
    assert e.value.code == 2
    assert "--fold" in capsys.readouterr().err
    assert not out.exists()


def test_build_db_accepts_fold_two(example_dir, tmp_path):
    out = tmp_path / "db"
    rc = run_cli(["build-db", "--fasta", f"bacterial:discovery:{example_dir}/bacteria.fasta",
                  "--generate-entrapment", "shuffle", "--fold", "2", "--out", out])
    assert rc == 0


# ------------------------------------------------- V3 (M10): report entrapment table shows all TSV count columns
def test_report_entrapment_table_has_missing_identity_and_excluded_columns(example_run):
    out, s, G = example_run
    for name in ("report.md", "report.html"):
        text = (out / name).read_text()
        assert "n_missing_identity_rows" in text, name
        assert "n_excluded_assignment_rows" in text, name
    md = (out / "report.md").read_text()
    header = [l for l in md.splitlines() if l.startswith("| set | level")][0]
    assert header == ("| set | level | n_bacterial_target | n_entrapment | denominator | n_conflicting_units | "
                      "n_missing_identity_rows | n_excluded_assignment_rows | observed_entrapment_fraction |")


# ------------------------------------------------- V9 (W1): no residual "effective r" vocabulary
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEMO = os.path.join(ROOT, "examples", "public_demo_pxd055981")


def test_refdb_function_is_named_reference_composition_ratio():
    from bactrace import refdb
    assert hasattr(refdb, "reference_composition_ratio")
    assert not hasattr(refdb, "effective" + "_ratio")


def test_expected_summary_uses_reference_peptide_ratio_with_labelled_historical_alias():
    exp = json.load(open(os.path.join(DEMO, "expected_summary.json")))
    assert exp["A_reference_peptide_ratio"] == 2.338
    assert "A_effective" + "_r" not in exp                       # not a top-level reference key any more
    assert exp["historical_alias"]["A_effective" + "_r"] == exp["A_reference_peptide_ratio"] == 2.338


def test_check_demo_reports_the_renamed_key(example_run):
    out, s, G = example_run
    r = subprocess.run([sys.executable, "-I", os.path.join(DEMO, "check_demo.py"), str(out), str(out),
                        os.path.join(DEMO, "expected_summary.json")], capture_output=True, text=True)
    assert "A_reference_peptide_ratio\t1.053\texpected 2.338" in r.stdout   # synthetic data: only the key name and value path are tested
    assert "effective" not in r.stdout


def test_no_effective_r_vocabulary_outside_the_historical_alias():
    needles = ("effective" + "_ratio", "effective" + " r", "effective" + "_r")
    hits = []
    for dp, dn, fn in os.walk(ROOT):
        dn[:] = [d for d in dn if d not in {".git", "__pycache__", ".pytest_cache", "build", "dist"} and not d.endswith(".egg-info")]
        for f in fn:
            rel = os.path.relpath(os.path.join(dp, f), ROOT)
            if rel in ("tests/test_followup_fixes.py", "CHANGELOG.md", "examples/public_demo_pxd055981/expected_summary.json"):
                continue
            try:
                text = open(os.path.join(dp, f), encoding="utf-8").read().lower()
            except (UnicodeDecodeError, OSError):
                continue
            if any(n in text for n in needles):
                hits.append(rel)
    assert hits == []


# ------------------------------------------------- documentation items (read the files as text)
def _doc(*parts):
    return " ".join(open(os.path.join(ROOT, *parts), encoding="utf-8").read().split())


DEMO_README = ("examples", "public_demo_pxd055981", "README.md")
VALIDATION_MD = ("docs", "validation.md")


# V5 (M7): 83 / 68 / 85 definitions
def test_83_68_85_definitions_are_stated_precisely():
    for parts in (DEMO_README, VALIDATION_MD):
        t = _doc(*parts)
        assert "83 (label composition" in t or "83 by label composition" in t or "83 = protein groups" in t, parts
        assert "68" in t and "exclusive assignment" in t, parts
    demo = _doc(*DEMO_README)
    assert "68 by exclusive assignment" in demo
    assert "85 (exclusive assignment" in demo
    assert "| 83 / 85 |" not in demo                       # the mixed-definition row of RC2
    out = _doc("docs", "outputs.md")
    assert "Used for descriptive entrapment diagnostics" not in out
    assert "`tables/entrapment_summary.tsv` does not use this class" in out


# V4 (S3): the I/L-equivalence caveat sits next to the 85 / 68 / 83 numbers
@pytest.mark.parametrize("parts", [DEMO_README, VALIDATION_MD])
def test_yeast_only_numbers_carry_the_il_isobaric_caveat(parts):
    t = _doc(*parts)
    for needle in ("25 of the 85 yeast-exclusive peptides occur I/L-equivalently in a human protein",
                   "2 literally", "23 ", "fully tryptic human occurrence",
                   "19 of the 68 exclusive-assignment groups are supported only by such peptides",
                   "34 of the 83 `entrapment_only` groups have every peptide flagged `human_exact`",
                   "About 60 of the 85 peptides are not human-isobaric",
                   # release 1.0.0: origins not established (the RC2 'artefact' interpretation was withdrawn)
                   "individual origins of the unexpected yeast assignments have not been established",
                   "use the engine assignment by design",
                   "independent AI validation agent (not external human peer review)"):
        assert needle in t, (parts, needle)


# V6 (M8): memory statements
def test_memory_statements_say_2_5_to_3_gb():
    for parts in (("README.md",), DEMO_README, VALIDATION_MD, ("examples", "public_demo_pxd055981", "run_demo.sh")):
        t = _doc(*parts)
        assert "about 2.5 to 3 GB" in t, parts
        assert "about 2 GB" not in t, parts


# V7 (M1): offline installation of the source tree / sdist needs setuptools>=77
def test_readme_documents_offline_sdist_install_needs_setuptools_77():
    t = _doc("README.md")
    assert 'requires = ["setuptools>=77"]' in open(os.path.join(ROOT, "pyproject.toml")).read()
    assert "setuptools>=77" in t
    assert "--no-build-isolation" in t
    assert "--find-links" in t


# V8 (M5): the synthetic README states how expected_output was produced
def test_synthetic_readme_states_how_expected_output_was_produced():
    t = _doc("examples", "synthetic", "README.md")
    for needle in ("Python 3.13.5", "without pyarrow installed", "8 environments", "Python 3.10",
                   "Python 3.12", "`provenance.json` is **environment-dependent**"):
        assert needle in t, needle
    prov = json.load(open(os.path.join(ROOT, "examples", "synthetic", "expected_output", "provenance.json")))
    assert prov["python"].startswith("3.13.5") and prov["dependencies"]["pyarrow"] == "not installed"


# V10 (W2): grammar of the yeast control bullet in docs/validation.md
def test_validation_md_grammar_fixed():
    t = _doc(*VALIDATION_MD)
    assert "was not deliberately added from" not in t
    assert "a observed count" not in t
    assert 'was not deliberately added to the "-A" samples' in t
    assert "This is an observed count" in t


# V11 (W3): outdated "not verified" / "revalidation pending" statements replaced; the placeholder line is kept
def test_outdated_not_verified_statements_are_replaced():
    readme = _doc("README.md")
    assert "revalidation pending" not in readme
    assert "independent AI validation agent (not external human peer review)" in readme
    val = _doc(*VALIDATION_MD)
    assert "Re-derivation of the subsets from the full DIA-NN parquet file" not in val
    assert "Also verified by the independent AI validation agent" in val
    assert "the source file was not available" not in val
    demo = _doc(*DEMO_README)
    assert "Not verified: re-deriving the subsets" not in demo
    assert "byte-identical to the staged subsets" in demo
    for parts in (VALIDATION_MD, DEMO_README):
        text = open(os.path.join(ROOT, *parts), encoding="utf-8").read()
        # release preparation filled the placeholder with the validated commit (exactly once, full 40-hex id)
        assert "TO BE FILLED BY RELEASE PREPARATION" not in text, parts
        assert text.count("Validated at commit: c9368fdb483c742e460ae18062792db39d2abeb9\n") == 1, parts
        assert "docs/release_provenance.md" in text or "release_provenance.md" in text, parts


# V12 (W4): the synthetic-data licence statement is identical everywhere (exact, single-line match)
LICENCE_STATEMENT = ("Synthetic example data generated by make_synthetic.py; "
                     "intended to be released under the MIT licence of this repository")


@pytest.mark.parametrize("parts", [("README.md",), VALIDATION_MD,
                                   ("examples", "synthetic", "README.md"), ("examples", "synthetic", "make_synthetic.py")])
def test_synthetic_licence_statement_is_identical_everywhere(parts):
    lines = open(os.path.join(ROOT, *parts), encoding="utf-8").read().splitlines()
    assert sum(LICENCE_STATEMENT in l for l in lines) == 1, parts
