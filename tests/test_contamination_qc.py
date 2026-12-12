"""Contaminant-list versioning, synonyms, blanks, zero-signal and missing acquisitions."""
import pandas as pd
import pytest

from bactrace.contamination import GenusFlagger, available_lists, load_list
from bactrace.errors import ConfigError


def test_lists_are_versioned():
    L = available_lists()
    assert {"salter2014_table1_v1", "salter2014_table1_v2", "extended_reagent_list_v1",
            "extended_reagent_list_v2"} <= set(L)
    for v in L.values():
        assert v["version"] and v["status"] and v["genera"] == sorted(v["genera"])


def test_regression_salter_list_versions():
    """Version 2 of the Salter 2014 Table 1 list removes Geobacillus and Staphylococcus and adds Abiotrophia,
    Brevibacillus, Brochothrix, Facklamia and Streptococcus; version 1 stays available for reproducibility."""
    old = set(load_list("salter2014_table1_v1")["genera"])
    new = set(load_list("salter2014_table1_v2")["genera"])
    assert old - new == {"Geobacillus", "Staphylococcus"}
    assert new - old == {"Abiotrophia", "Brevibacillus", "Brochothrix", "Facklamia", "Streptococcus"}
    assert len(old) == 89 and len(new) == 92
    fo = GenusFlagger(["salter2014_table1_v1", "extended_reagent_list_v1"], "genus_synonyms_v1")
    fn = GenusFlagger(["salter2014_table1_v2", "extended_reagent_list_v1"], "genus_synonyms_v1")
    # a two-genus group is partially listed under v1 and fully listed under v2
    assert fo.flag(["Facklamia", "Sphingomonas"]) == ("partial", "partial:salter2014")
    assert fn.flag(["Facklamia", "Sphingomonas"]) == ("all", "salter2014")
    assert fo.flag(["Streptococcus"]) == ("none", "")
    assert fn.flag(["Streptococcus"]) == ("all", "salter2014")
    assert fn.flag(["Staphylococcus"]) == ("none", "")


def test_synonyms_and_extended():
    f = GenusFlagger(["salter2014_table1_v2", "extended_reagent_list_v1"], "genus_synonyms_v1")
    assert f.flag(["Methylorubrum"]) == ("all", "salter2014_synonym")
    assert f.flag(["Cutibacterium"]) == ("all", "salter2014_synonym")
    assert f.flag(["Achromobacter"]) == ("all", "extended_reagent_list")
    assert f.flag(["Agrobacterium"]) == ("all", "extended_reagent_list")      # version 1, kept unchanged
    # removed in version 2: no literature source for these as reagent/kit contaminants (docs/contaminant_lists.md)
    f2 = GenusFlagger(["salter2014_table1_v2", "extended_reagent_list_v2"], "genus_synonyms_v2")
    assert f2.flag(["Achromobacter"]) == ("all", "extended_reagent_list")
    for g in ("Agrobacterium", "Ensifer", "Herminiimonas", "Shinella", "Sinorhizobium"):
        assert f2.flag([g]) == ("none", ""), g
    for fl in (f, f2):
        assert fl.flag(["Megasphaera"]) == ("none", "")
        assert fl.flag([]) == ("none", "")


def test_unknown_list_raises():
    with pytest.raises(ConfigError):
        load_list("no_such_list")


def test_custom_list_file(tmp_path):
    import json
    p = tmp_path / "my list.json"
    p.write_text(json.dumps(dict(list_id="lab_kitome_v1", label="lab_kitome", version="1", genera=["Megasphaera"])))
    f = GenusFlagger([str(p)])
    assert f.flag(["Megasphaera", "Homo"]) == ("partial", "partial:lab_kitome")


def test_example_blank_zero_missing(example_run):
    out, s, G = example_run
    qc = pd.read_csv(out / "tables" / "run_qc.tsv", sep="\t").set_index("run")
    # zero-signal acquisition is measured, kept and flagged (never silently excluded)
    assert qc.loc["SYN_S03", "acquisition_state"] == "MEASURED" and bool(qc.loc["SYN_S03", "zero_bacterial_signal"])
    assert qc.loc["SYN_S03", "bacterial_signal_fraction"] == 0
    # run in the metadata without data is MISSING, not zero
    assert qc.loc["SYN_S11_NOT_ACQUIRED", "acquisition_state"] == "MISSING_ACQUISITION"
    assert pd.isna(qc.loc["SYN_S11_NOT_ACQUIRED", "bacterial_signal_fraction"])
    assert s["qc"]["n_zero_bacterial_signal_runs"] == 1 and s["qc"]["n_missing_acquisitions"] == 1
    bl = pd.read_csv(out / "tables" / "blank_comparison.tsv", sep="\t").set_index("protein_group")
    assert bool(bl.loc["BAC_VARIO1", "detected_in_blank"]) and bl.loc["BAC_VARIO1", "n_blank_runs_detected"] == 2
    assert not bool(bl.loc["BAC_FAKEO1", "detected_in_blank"])
    assert G.loc["BAC_VARIO1", "contaminant_flag"] == "salter2014"
    assert G.loc["BAC_SPHI1;BAC_FAKEO2", "contaminant_flag_kind"] == "partial"
    assert G.loc["BAC_FAKEO1", "contaminant_flag_kind"] == "none"
    diag = pd.read_csv(out / "tables" / "qc_order_depth_diagnostics.tsv", sep="\t")
    assert set(diag.predictor) >= {"acq_order", "n_precursors"}
