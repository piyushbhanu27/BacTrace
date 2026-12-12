"""Regression tests for defects found by the independent RC2 validation."""
import json

import pandas as pd
import pytest

from bactrace.config import load_config
from bactrace.errors import ConfigError

from conftest import fasta_args, run_cli


# ------------------------------------------------- V1: empty statistics tables must not crash the report
def test_run_completes_when_one_group_has_no_measured_run(example_dir, tmp_path):
    """Metadata define groups A and B, but the report holds no acquisition of group B (all B runs are
    MISSING_ACQUISITION). The statistics tables are empty; `run` must still write the report and SHA256SUMS."""
    rep = pd.read_csv(example_dir / "report.tsv", sep="\t", dtype=str, keep_default_na=False)
    meta = pd.read_csv(example_dir / "metadata.tsv", sep="\t", dtype=str, keep_default_na=False)
    b_runs = set(meta.loc[meta.group == "B", "run"])
    in_b = rep.Run.str.replace(r"\.d$", "", regex=True).isin(b_runs)      # report run names carry '.d'
    assert in_b.any()
    rep[~in_b].to_csv(example_dir / "report_no_B.tsv", sep="\t", index=False)
    out = tmp_path / "out"
    rc = run_cli(["run", "--report", example_dir / "report_no_B.tsv", *fasta_args(example_dir),
                  "--metadata", example_dir / "metadata.tsv", "--out", out])
    assert rc == 0
    for f in ("report.md", "report.html", "SHA256SUMS", "summary.json"):
        assert (out / f).is_file(), f
    md = (out / "report.md").read_text()
    assert "no signal-fraction comparison" in md
    s = json.load(open(out / "summary.json"))
    assert s["stats"]["n_signal_fraction_rows"] == 0


# ------------------------------------------------- V2: unreadable parquet report is a clean error
def test_corrupt_parquet_report_is_a_clean_error(example_dir, tmp_path, capsys):
    bad = example_dir / "corrupt.parquet"
    bad.write_bytes(b"PAR1 this is not a parquet file")
    rc = run_cli(["run", "--report", bad, *fasta_args(example_dir), "--out", tmp_path / "o"])
    assert rc == 1                                   # documented: validation found errors
    err = capsys.readouterr().err
    assert "not a readable parquet file" in err
    rc = run_cli(["validate", "--report", bad])
    assert rc == 1


# ------------------------------------------------- V3: mistyped configuration values are configuration errors
@pytest.mark.parametrize("override", [
    {"reference": {"digestion": {"missed_cleavages": "one"}}},
    {"reference": {"digestion": {"min_length": -5}}},
    {"reference": {"digestion": {"min_length": 20, "max_length": 10}}},
    {"reference": {"header_role_rules": [{"pattern": "(", "role": "human"}]}},
    {"reference": {"header_role_rules": [{"pattern": "X", "role": "alien"}]}},
    {"reference": {"header_role_rules": "OS=Homo"}},
    {"stats": {"enabled": "no"}},
    {"stats": {"seed": "abc"}},
    {"stats": {"contrasts": "every_pair"}},
    {"stats": {"contrasts": [{"name": "x", "case": ["A"]}]}},
    {"stats": {"group_column": 5}},
    {"report": {"title": 123}},
])
def test_mistyped_config_values_are_rejected(tmp_path, override):
    p = tmp_path / "c.json"
    p.write_text(json.dumps(override))
    with pytest.raises(ConfigError):
        load_config(str(p))


def test_valid_custom_contrasts_and_rules_still_accepted(tmp_path):
    p = tmp_path / "c.json"
    p.write_text(json.dumps({"stats": {"contrasts": [{"name": "B_vs_A", "case": ["B"], "control": ["A"]}], "enabled": False},
                             "reference": {"header_role_rules": [{"pattern": "^HUMAN_", "role": "human"}]}}))
    cfg = load_config(str(p))
    assert cfg["stats"]["contrasts"][0]["name"] == "B_vs_A"


def test_group_column_absent_from_metadata_is_a_clean_error(example_dir, tmp_path, capsys):
    p = tmp_path / "c.json"
    p.write_text(json.dumps({"stats": {"group_column": "no_such_column"}}))
    rc = run_cli(["run", "--report", example_dir / "report.tsv", *fasta_args(example_dir),
                  "--metadata", example_dir / "metadata.tsv", "--config", p, "--out", tmp_path / "o"])
    assert rc == 2
    assert "no_such_column" in capsys.readouterr().err
