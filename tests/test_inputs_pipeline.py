"""Input schemas, Spectronaut/DIA-NN readers, paths with spaces, empty results, provenance and the SYNTHETIC example."""
import json
import os
import shutil

import pandas as pd
import pytest

from bactrace.errors import InputValidationError
from bactrace.metadata import read_metadata, reconcile
from bactrace.reports import detect_format, read_report, strip_sequence
from conftest import DIANN_HEADER, EXAMPLE, diann_row, fasta_args, run_cli, write


def test_strip_sequence():
    assert strip_sequence("_PEPT[Phospho (STY)]IDEK_.2") == "PEPTIDEK"
    assert strip_sequence("PEPC(UniMod:4)K2") == "PEPCK"
    assert strip_sequence(None) == ""


def test_invalid_schema_informative(tmp_path):
    p = write(tmp_path / "bad.tsv", "foo\tbar\n1\t2\n")
    with pytest.raises(InputValidationError, match="cannot recognise"):
        detect_format(p)
    p2 = write(tmp_path / "bad2.tsv", "Run\tPrecursor.Id\tProtein.Group\nr\tA2\tP\n")
    with pytest.raises(InputValidationError, match="lacks required column"):
        read_report(p2, "diann")


def test_invalid_schema_cli_exit_code(tmp_path, example_dir):
    """Schema problems are validation failures (exit 1, validation.json written); missing files are argument errors (2)."""
    p = write(tmp_path / "bad.tsv", "foo\tbar\n1\t2\n")
    assert run_cli(["run", "--report", p, *fasta_args(example_dir), "--out", tmp_path / "o"]) == 1
    v = json.load(open(tmp_path / "o" / "validation.json"))
    assert v["status"] == "FAIL" and not (tmp_path / "o" / "summary.json").exists()
    assert run_cli(["run", "--report", tmp_path / "nope.tsv", *fasta_args(example_dir), "--out", tmp_path / "o2"]) == 2


def test_missing_metadata_and_bad_out_exit_2(tmp_path, example_dir, capsys):
    assert run_cli(["run", "--report", example_dir / "report.tsv", *fasta_args(example_dir), "--metadata", tmp_path / "no meta.tsv",
                    "--out", tmp_path / "o"]) == 2
    assert run_cli(["validate", "--metadata", tmp_path / "no meta.tsv"]) == 2
    f = write(tmp_path / "afile.txt", "x")
    assert run_cli(["run", "--report", example_dir / "report.tsv", *fasta_args(example_dir), "--out", f]) == 2
    assert run_cli(["build-db", "--fasta", f"human:{example_dir}/human.fasta", "--out", f]) == 2
    err = capsys.readouterr().err
    assert "Traceback" not in err and err.count("ERROR:") >= 3


def test_run_stops_on_validation_failure_unless_skipped(tmp_path, example_dir, capsys):
    bad = write(tmp_path / "bad human.fasta", "this is not fasta\nACDEFGHIK\n>\n\n>BAD seq\nACD123XYZ!!\n")
    args = ["run", "--report", example_dir / "report.tsv", "--fasta", f"human:{bad}", "--fasta", f"bacterial:{example_dir}/bacteria.fasta"]
    assert run_cli(args + ["--out", tmp_path / "o"]) == 1
    v = json.load(open(tmp_path / "o" / "validation.json"))
    assert v["status"] == "FAIL" and len(v["errors"]) >= 2
    assert run_cli(args + ["--skip-validation", "--out", tmp_path / "o2"]) == 0
    assert "WARNING: input validation FAILED" in capsys.readouterr().err
    s = json.load(open(tmp_path / "o2" / "summary.json"))
    p = json.load(open(tmp_path / "o2" / "provenance.json"))
    assert s["validation"]["status"] == "FAIL" and s["validation"]["skipped_by_user"] is True
    assert p["skip_validation"] is True and p["validation_status"] == "FAIL"
    assert "overridden with --skip-validation" in open(tmp_path / "o2" / "report.md").read()
    assert run_cli(["build-db", "--fasta", f"human:{bad}", "--out", tmp_path / "b"]) == 1


def test_warning_without_bacterial_fasta(tmp_path, example_dir, capsys):
    out = tmp_path / "o"
    assert run_cli(["run", "--report", example_dir / "report.tsv", "--fasta", f"human:{example_dir}/human.fasta", "--out", out]) == 0
    err = capsys.readouterr().err
    assert "no bacterial" in err
    s = json.load(open(out / "summary.json"))
    assert any("no bacterial" in w for w in s["validation"]["warnings"]) and s["notes"][0].startswith("WARNING")


def test_cross_engine_machine_readable(tmp_path, example_dir):
    out = tmp_path / "o"
    assert run_cli(["run", "--report", example_dir / "report.tsv", "--compare-report", example_dir / "spectronaut_report.tsv",
                    *fasta_args(example_dir), "--out", out]) == 0
    s = json.load(open(out / "summary.json"))
    t = pd.read_csv(out / "tables" / "cross_engine_comparison.tsv", sep="\t")
    assert s["cross_engine"]["n_peptides_both"] == int(t.n_peptides_both.iloc[0]) > 0
    assert s["cross_engine"]["cohen_kappa"] == pytest.approx(float(t.cohen_kappa.iloc[0]))


def test_missing_global_score_does_not_prevent_counts(tmp_path, example_dir):
    out = tmp_path / "o"
    assert run_cli(["run", "--report", example_dir / "spectronaut_report.tsv", *fasta_args(example_dir), "--out", out]) == 0
    E = pd.read_csv(out / "tables/entrapment_summary.tsv", sep="\t")
    c=E[E.level=="peptide"]
    assert len(c)==1 and c.n_bacterial_target.iloc[0]>0


def test_metadata_validation(tmp_path):
    with pytest.raises(InputValidationError):
        read_metadata(write(tmp_path / "m.tsv", "sample\n1\n"))
    with pytest.raises(InputValidationError):
        read_metadata(write(tmp_path / "m2.tsv", "run\nA\nA\n"))
    with pytest.raises(InputValidationError):
        read_metadata(write(tmp_path / "m3.tsv", "run\tacq_order\nA\tfirst\n"))
    m = read_metadata(write(tmp_path / "m4.tsv", "run\tis_blank\nA.d\t1\nB\t0\n"))
    with pytest.raises(InputValidationError, match="not in the metadata"):
        reconcile(m, ["A", "B", "C"])


def test_parquet_reader(tmp_path):
    p = write(tmp_path / "r.tsv", DIANN_HEADER + diann_row("/data/run 1.d", "B1", "B1", "AAAAAAAK"))
    t = pd.read_csv(p, sep="\t")
    t.to_parquet(tmp_path / "r.parquet")
    a, _ = read_report(p)
    b, _ = read_report(str(tmp_path / "r.parquet"))
    assert a.run.iloc[0] == b.run.iloc[0] == "run 1"
    assert a.peptide.iloc[0] == b.peptide.iloc[0] == "AAAAAAAK"


def test_spectronaut_and_diann_agree(example_dir, tmp_path):
    """The SYNTHETIC example ships the same evidence in DIA-NN and Spectronaut column names."""
    d, _ = read_report(str(example_dir / "report.tsv"))
    s, notes = read_report(str(example_dir / "spectronaut_report.tsv"))
    assert detect_format(str(example_dir / "spectronaut_report.tsv")) == "spectronaut"
    assert len(d) == len(s) and set(d.run) == set(s.run) and set(d.peptide) == set(s.peptide)
    assert int(d.decoy.sum()) == int(s.decoy.sum()) == 9
    out = tmp_path / "sn out"
    assert run_cli(["run", "--report", example_dir / "spectronaut_report.tsv", *fasta_args(example_dir),
                    "--metadata", example_dir / "metadata.tsv", "--out", out]) == 0
    G = pd.read_csv(out / "tables" / "protein_group_evidence.tsv", sep="\t").set_index("protein_group")
    assert G.loc["BAC_VARIO1", "evidence_class"] == "multi_peptide_genus_resolved"


def test_empty_result_set(tmp_path, example_dir):
    """A report without any bacterial-assigned evidence must still produce every table (with 0 rows)."""
    p = write(tmp_path / "empty bact.tsv", DIANN_HEADER + diann_row("SYN_S01", "SYNH000", "SYNH000", "AAAAAAAK"))
    out = tmp_path / "o"
    assert run_cli(["run", "--report", p, *fasta_args(example_dir), "--out", out]) == 0
    s = json.load(open(out / "summary.json"))
    assert s["specificity"]["n_bacterial_only_groups"] == 0
    G = pd.read_csv(out / "tables" / "protein_group_evidence.tsv", sep="\t")
    assert len(G) == 0 and "evidence_class" in G.columns
    assert s["stats"]["performed"] is False


def test_empty_report_rows(tmp_path, example_dir):
    p = write(tmp_path / "e.tsv", DIANN_HEADER)
    out = tmp_path / "o"
    assert run_cli(["run", "--report", p, *fasta_args(example_dir), "--out", out]) == 0


def test_validate_command(example_dir, tmp_path):
    assert run_cli(["validate", "--report", example_dir / "report.tsv", *fasta_args(example_dir),
                    "--metadata", example_dir / "metadata.tsv", "--out", tmp_path / "v"]) == 0
    v = json.load(open(tmp_path / "v" / "validation.json"))
    assert v["status"] in ("PASS", "PASS_WITH_WARNINGS") and v["report"]["decoy_rows"] == 9
    bad = write(tmp_path / "bad.fasta", "ACDE\n>A\nMK\n")
    assert run_cli(["validate", "--fasta", f"human:{bad}"]) == 1


def test_build_db_cli_reproducible(example_dir, tmp_path):
    for k in ("a", "b"):
        assert run_cli(["build-db", "--fasta", f"human:{example_dir}/human.fasta", "--fasta", f"bacterial:candidate:{example_dir}/bacteria.fasta",
                        "--generate-entrapment", "shuffle", "--fold", "2", "--seed", "5", "--write-fasta", "--out", tmp_path / k]) == 0
    a = (tmp_path / "a" / "combined_reference.fasta").read_bytes()
    assert a == (tmp_path / "b" / "combined_reference.fasta").read_bytes()
    m = json.load(open(tmp_path / "a" / "reference_manifest.json"))
    assert m["roles"]["entrapment"]["n_records"] == 2 * m["roles"]["bacterial"]["n_records"]
    assert m["entrapment_generation"]["seed"] == 5
    assert m["roles"]["bacterial"]["db_kinds"] == ["candidate"]
    assert m["reference_composition"]["protein_record_basis"]["r"] == 2.0


def test_provenance_and_checksums(example_run):
    out, s, G = example_run
    p = json.load(open(out / "provenance.json"))
    assert p["inputs"]["report"]["sha256"] and len(p["config_sha256"]) == 64 and p["version"]
    assert "dependencies" in p and "pandas" in p["dependencies"]
    lines = open(out / "SHA256SUMS").read().splitlines()
    assert any(l.endswith("tables/protein_group_evidence.tsv") for l in lines)
    assert os.path.isfile(out / "report.html") and "Interpretation boundaries" in open(out / "report.md").read()


def test_synthetic_ground_truth(example_run):
    """Known positive, negative and ambiguous cases built into the SYNTHETIC example (see examples/synthetic/README.md)."""
    out, s, G = example_run
    exp = {"BAC_VARIO1": "multi_peptide_genus_resolved", "BAC_FAKEO1": "multi_peptide_genus_resolved",
           "BAC_RALS1": "multi_peptide_taxonomically_ambiguous", "BAC_SPHI1;BAC_FAKEO2": "multi_peptide_taxonomically_ambiguous",
           "BAC_ESCH1": "single_specific_peptide", "BAC_MEGA1": "single_specific_peptide",
           "BAC_MIX1;SYNH000": "mixed_with_human_or_contaminant", "ENTRAP_1_BAC_VARIO1": "entrapment_only",
           "ENTRAP_1_BAC_FAKEO1": "entrapment_only"}
    assert G.evidence_class.to_dict() == exp
    assert "BAC_ABSENT1" not in G.index
    assert s["filters"]["decoy_rows_removed"] == 9
    E = pd.read_csv(out / "tables" / "entrapment_summary.tsv", sep="\t")
    pg = E[(E.level == "protein_group") & E.set.str.startswith("as filtered")].iloc[0]
    assert (pg.n_bacterial_target, pg.n_entrapment, pg.denominator) == (6, 2, 8)
    assert s["entrapment"]["diagnostic"] == "counts_only"


def test_expected_outputs_match(tmp_path, monkeypatch):
    """EVERY deterministic file of examples/synthetic/expected_output (all except provenance.json, which records the
    environment, and SHA256SUMS) equals a fresh run of the documented command (byte-identical).
    The run uses the relative paths of run_example.sh, because validation.json records the input paths."""
    exp_dir = os.path.join(os.path.dirname(EXAMPLE), "expected_output")
    work = tmp_path / "synthetic"
    shutil.copytree(EXAMPLE, work / "data")
    monkeypatch.chdir(work)
    assert run_cli(["run", "--report", "data/report.tsv", "--fasta", "human:data/human.fasta",
                    "--fasta", "contaminant:data/contaminants.fasta", "--fasta", "bacterial:discovery:data/bacteria.fasta",
                    "--fasta", "entrapment:data/entrapment.fasta", "--metadata", "data/metadata.tsv", "--out", "fresh"]) == 0
    nondeterministic = {"provenance.json", "SHA256SUMS"}

    def listing(base):
        return sorted(os.path.relpath(os.path.join(r, f), base) for r, _, fs in os.walk(base) for f in fs)

    exp_files = [f for f in listing(exp_dir) if f not in nondeterministic]
    fresh_files = [f for f in listing(str(work / "fresh")) if f not in nondeterministic]
    assert len(exp_files) == 17
    assert exp_files == fresh_files
    for rel in exp_files:
        a = open(os.path.join(exp_dir, rel), "rb").read()
        b = open(os.path.join(str(work / "fresh"), rel), "rb").read()
        assert a == b, rel


def test_no_metadata_core_workflow(example_dir, tmp_path):
    out = tmp_path / "o"
    assert run_cli(["run", "--report", example_dir / "report.tsv", *fasta_args(example_dir), "--out", out]) == 0
    s = json.load(open(out / "summary.json"))
    assert s["stats"]["performed"] is False and s["specificity"]["n_bacterial_only_groups"] == 6


def test_flag_genera_cli(tmp_path):
    p = write(tmp_path / "t.tsv", "pg\tgenus_label\nA\tFacklamia|Sphingomonas\nB\tStreptococcus\nC\t\n")
    o = tmp_path / "o.tsv"
    assert run_cli(["flag-genera", "--table", p, "--genus-column", "genus_label", "--out", o]) == 0
    t = pd.read_csv(o, sep="\t", keep_default_na=False)
    assert list(t.contaminant_flag) == ["salter2014", "salter2014", ""]
    assert run_cli(["flag-genera", "--table", p, "--genus-column", "genus_label", "--lists", "salter2014_table1_v1",
                    "--out", o]) == 0
    assert list(pd.read_csv(o, sep="\t", keep_default_na=False).contaminant_flag) == ["partial:salter2014", "", ""]


def test_config_errors(tmp_path, example_dir):
    p = write(tmp_path / "c.json", json.dumps({"filters": {"q_precursor_max": 2}}))
    assert run_cli(["run", "--report", example_dir / "report.tsv", *fasta_args(example_dir), "--config", p, "--out", tmp_path / "o"]) == 2
    p = write(tmp_path / "c2.json", json.dumps({"nonsense": 1}))
    assert run_cli(["run", "--report", example_dir / "report.tsv", *fasta_args(example_dir), "--config", p, "--out", tmp_path / "o"]) == 2


def test_run_names_with_spaces_reconcile(tmp_path):
    """Real-data finding: engine run names can contain spaces; metadata must match them exactly."""
    p = write(tmp_path / "r.tsv", DIANN_HEADER + diann_row("D:\\raw\\SYN_7 _X9-Z9_1_0007.d", "B1", "B1", "AAAAAAAK"))
    rep, _ = read_report(p)
    assert rep.run.iloc[0] == "SYN_7 _X9-Z9_1_0007"
    m = read_metadata(write(tmp_path / "m.tsv", "run\nSYN_7 _X9-Z9_1_0007\n"))
    reconcile(m, rep.run.unique())
    with pytest.raises(InputValidationError):
        reconcile(read_metadata(write(tmp_path / "m2.tsv", "run\nSYN_7_X9-Z9_1_0007\n")), rep.run.unique())


def test_protein_group_signal_basis(example_dir, tmp_path):
    p = write(tmp_path / "c.json", json.dumps({"stats": {"signal_quantity_level": "protein_group", "depth_measure": "n_protein_groups"}}))
    out = tmp_path / "o"
    assert run_cli(["run", "--report", example_dir / "report.tsv", *fasta_args(example_dir), "--metadata", example_dir / "metadata.tsv",
                    "--config", p, "--out", out]) == 0
    qc = pd.read_csv(out / "tables" / "run_qc.tsv", sep="\t").set_index("run")
    # PG.MaxLFQ equals the precursor quantity in the synthetic report; each group counted once per run
    assert qc.loc["SYN_BLANK1", "bacterial_quantity"] == 2500
    T = pd.read_csv(out / "tables" / "stats_signal_fraction.tsv", sep="\t")
    assert T.adjusted_for.iloc[0] == "log2_depth"


def test_package_name_and_version():
    from bactrace import PACKAGE_NAME, __version__
    from pathlib import Path
    root = Path(__file__).resolve().parent.parent
    project = (root / "pyproject.toml").read_text()
    assert PACKAGE_NAME == "bactrace"
    assert f'version = "{__version__}"' in project
    assert 'bactrace = "bactrace.cli:main"' in project
    assert 'license = "MIT"' in project


@pytest.mark.parametrize("name", ["prefiltered_spectronaut.json", "count_diagnostics.json"])
def test_example_configs_valid(name, example_dir, tmp_path):
    p = os.path.join(os.path.dirname(EXAMPLE), "..", "configs", name)
    out = tmp_path / "o"
    assert run_cli(["run", "--report", example_dir / "report.tsv", *fasta_args(example_dir), "--config", p, "--out", out]) == 0
    assert json.load(open(out / "summary.json"))["filters"]["rows_out"] > 0


def test_validate_missing_files_exit_2(tmp_path, example_dir, capsys):
    """validate treats missing input files like run does: exit 2 with a one-line message, no traceback."""
    assert run_cli(["validate", "--report", tmp_path / "missing report.tsv"]) == 2
    assert run_cli(["validate", "--fasta", f"human:{tmp_path}/missing.fasta"]) == 2
    assert run_cli(["validate", "--report", example_dir / "report.tsv", "--metadata", tmp_path / "missing.tsv"]) == 2
    err = capsys.readouterr().err
    assert "Traceback" not in err and err.count("ERROR:") == 3 and all(l.startswith("ERROR:") for l in err.strip().splitlines())
