"""Count diagnostics and regression tests."""
import math
import numpy as np
import pandas as pd
import pytest
from bactrace.entrapment import apply_filters, entrapment_assessment, unit_class, _counts
from bactrace.refdb import load_reference
from bactrace.reports import read_report
from bactrace.specificity import add_row_roles
from conftest import DIANN_HEADER, diann_row, write

def test_unit_classes():
    assert unit_class("bacterial") == "bacterial"
    assert unit_class("entrapment") == "entrapment"
    assert unit_class("bacterial+human") == "mixed_host"
    assert unit_class("contaminant+human") == "host"
    assert unit_class("bacterial+entrapment") == "mixed_bacterial_entrapment"


def _setup(tmp_path, cfg, rows):
    b = write(tmp_path / "b.fasta", ">B1 [Ralstonia a]\nMKAAAAAAAKCCCCCCCR\n>ENTRAP_1_B1\nMKAAAAAAAKCCCCCCCR\n")
    h = write(tmp_path / "h.fasta", ">sp|H1|H1_HUMAN OS=Homo sapiens\nMKLLLLLLLR\n")
    db = load_reference([f"human:{h}", f"auto:{b}"], cfg)
    rep, _ = read_report(write(tmp_path / "r.tsv", DIANN_HEADER + "".join(rows)))
    return add_row_roles(rep, db)


def test_decoys_excluded_from_counts(tmp_path, cfg):
    """Regression: search-engine decoy rows must never enter target or entrapment counts."""
    rows = [diann_row("r1", "B1", "B1", "AAAAAAAK"), diann_row("r1", "ENTRAP_1_B1", "ENTRAP_1_B1", "CCCCCCCR"),
            diann_row("r1", "B1", "B1", "DECOYPEPK", decoy=1), diann_row("r2", "ENTRAP_1_B1", "ENTRAP_1_B1", "XXXXXXXK", decoy=1)]
    rep = _setup(tmp_path, cfg, rows)
    F, rec = apply_filters(rep, cfg)
    assert rec["decoy_rows_removed"] == 2
    S, P = entrapment_assessment(F, cfg)
    pep = S[(S.level == "peptide") & S.set.str.startswith("as filtered")].iloc[0]
    assert pep.n_bacterial_target == 1 and pep.n_entrapment == 1 and pep.denominator == 2


def test_q_filter_and_missing_values(tmp_path, cfg):
    rows = [diann_row("r1", "B1", "B1", "AAAAAAAK", q=0.001), diann_row("r1", "B1", "B1", "CCCCCCCR", q=0.05)]
    txt = DIANN_HEADER + "".join(rows) + "r1\tB1\tB1\tMMMMMMMK\tMMMMMMMK2\t0\t\t\t\t\t\t\t\n"
    b = write(tmp_path / "b.fasta", ">B1 [Ralstonia a]\nMKAAAAAAAKCCCCCCCR\n")
    db = load_reference([f"bacterial:{b}"], cfg)
    rep, _ = read_report(write(tmp_path / "r.tsv", txt))
    assert rep.q_precursor.isna().sum() == 1
    F, rec = apply_filters(add_row_roles(rep, db), cfg)
    assert list(F.peptide) == ["AAAAAAAK"]   # NaN q never passes a q filter


def test_entrapment_not_assessable_without_entrapment(example_dir, tmp_path):
    from conftest import run_cli
    import json
    out = tmp_path / "o"
    assert run_cli(["entrapment", "--report", example_dir / "report.tsv", "--fasta", f"auto:{example_dir}/bacteria.fasta",
                    "--fasta", f"human:{example_dir}/human.fasta", "--out", out]) == 0
    s = json.load(open(out / "summary.json"))
    assert s["entrapment"]["assessable"] is False


def test_counts_deduplicate_and_report_conflicts():
    rows = pd.DataFrame(dict(run=["r1"]*6, precursor_id=["p","p","p","q","z",""], peptide=["P","P","P","Q","Z",""], protein_group=["B","B","E","B","M","B"], pid_roles=["bacterial","bacterial","entrapment","bacterial","bacterial+human","bacterial"], decoy=[False]*6))
    a = _counts(rows,"precursor_run")
    assert a == dict(n_bacterial_target=2,n_entrapment=1,denominator=3,n_conflicting_units=1,n_missing_identity_rows=1,n_excluded_assignment_rows=1,observed_entrapment_fraction=1/3)
    assert _counts(rows,"protein_group")["n_conflicting_units"] == 0

def test_empty_and_zero_entrapment():
    rows = pd.DataFrame(dict(pid_roles=["bacterial"], peptide=["A"]))
    assert _counts(rows,"peptide")["observed_entrapment_fraction"] == 0
    assert math.isnan(_counts(rows.iloc[:0],"peptide")["observed_entrapment_fraction"])

def test_default_count_only(example_run):
    out,s,G=example_run
    e=pd.read_csv(out/"tables/entrapment_summary.tsv",sep="\t")
    assert len(e)==3 and s["entrapment"]["diagnostic"]=="counts_only"
    assert all(not any(x in k for x in ("fdp", "upper", "calibrated", "paired")) for k in e.columns)
    assert not any("calibrated" in k for k in G.columns)
    assert set(e.level)=={"precursor_run","peptide","protein_group"}
    assert (e.denominator==e.n_bacterial_target+e.n_entrapment).all()

@pytest.mark.parametrize("key,value", [("r",1),("r",0),("r",float("inf")),("r_basis","peptide"),("paired_estimator",True),("calibrated_levels",[.01]),("confidence",.95)])
def test_legacy_config_rejected(tmp_path,key,value):
    from bactrace.config import load_config
    from bactrace.errors import ConfigError
    import json
    p=tmp_path/"cfg.json"; p.write_text(json.dumps({"entrapment":{key:value}}))
    with pytest.raises(ConfigError): load_config(p)
