"""Contaminant-list versioning (founder decision 2026-12-09).

The historical lists are preserved unchanged so that earlier results can be reproduced; corrections are new versions.
- extended_reagent_list_v1 and genus_synonyms_v1 are byte-identical to the validated commit c9368fd;
- extended_reagent_list_v2 and genus_synonyms_v2 are the corrected lists;
- a configuration naming the v1 lists reproduces the historical flags exactly; one naming v2 does not flag the five
  genera removed in v2;
- since 1.0.0 the default configuration names the v2 lists (Controller decision); a configuration
  naming the v1 lists reproduces the historical synthetic expected output byte for byte.
All data below are synthetic.
"""
import hashlib
import json
import os
import shutil

import pandas as pd
import pytest

from conftest import fasta_args
from bactrace.cli import main
from bactrace.contamination import (LIST_REGISTRY, GenusFlagger, available_lists, available_synonym_tables,
                                    flag_table, list_status, load_list)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LISTS = os.path.join(ROOT, "src", "bactrace", "data", "contaminant_genera")

# sha256 of the file bytes. Every v1 file and salter2014_table1_v2: equal to the validated commit c9368fd.
FILE_SHA256 = {
    "extended_reagent_list_v1.json": "fcf438d8d258f84c70f4bace7fe314b3e70ee0238f52808b0b6fa9dab3235c73",   # = c9368fd
    "genus_synonyms_v1.json": "c04f1819cdc01ca04db078fd8be2f4c9f90824f00372c491b1404e5ccdc9de88",          # = c9368fd
    "salter2014_table1_v2.json": "0055af2e77f61f75fb7532b511275eb82159a9dcc6a3e723383cf20261d3d948",       # = c9368fd
    "salter2014_table1_v1.json": "d99cbfd3065a9e40d5fc4d8196001293df0bec35549c94159adc36f11d4a97e3",       # = c9368fd
    "extended_reagent_list_v2.json": "ed1863f01ae7c6c7ec27aec55682f2b531f5490316a811f64a3bdb5782ec7200",
    "genus_synonyms_v2.json": "6f5c7a923528ce705ff065d4d7a7f16153a3b117ac493357998a6295eb13a608",
}
# sha256 of the canonical JSON (sort_keys, compact separators, UTF-8): content hash independent of formatting
CONTENT_SHA256 = {
    "extended_reagent_list_v2.json": "d09cd2930da437f7df8c0f468b0fc221b0b3155de781e55c50a58952f653fbb5",
    "genus_synonyms_v2.json": "427290dcfe4e83590409796f6cb23192dc2305a1ec844c122b97ef114a551919",
}
# sha256 of the genus names joined by newlines (as in test_release_1_0_0)
SALTER_V1_GENERA_SHA256 = "770a3566016981ac99c54cedeb56e22079102fe49a8b15ba9a79ab037580f559"   # = c9368fd

REMOVED_IN_V2 = ("Agrobacterium", "Ensifer", "Herminiimonas", "Shinella", "Sinorhizobium")
HISTORICAL = {"lists": ["salter2014_table1_v2", "extended_reagent_list_v1"], "synonyms": "genus_synonyms_v1"}
CURRENT = {"lists": ["salter2014_table1_v2", "extended_reagent_list_v2"], "synonyms": "genus_synonyms_v2"}


def _bytes(name):
    with open(os.path.join(LISTS, name), "rb") as fh:
        return fh.read()


@pytest.mark.parametrize("name", sorted(FILE_SHA256))
def test_list_files_are_pinned_byte_for_byte(name):
    assert hashlib.sha256(_bytes(name)).hexdigest() == FILE_SHA256[name]


@pytest.mark.parametrize("name", sorted(CONTENT_SHA256))
def test_v2_content_hash_is_pinned(name):
    canon = json.dumps(json.loads(_bytes(name)), sort_keys=True, separators=(",", ":"), ensure_ascii=False)
    assert hashlib.sha256(canon.encode("utf-8")).hexdigest() == CONTENT_SHA256[name]


def test_salter_v1_genera_equal_the_validated_genera():
    g = json.loads(_bytes("salter2014_table1_v1.json"))["genera"]
    assert len(g) == 89 and hashlib.sha256("\n".join(g).encode()).hexdigest() == SALTER_V1_GENERA_SHA256


def test_every_packaged_list_file_is_pinned():
    assert sorted(f for f in os.listdir(LISTS) if f.endswith(".json")) == sorted(FILE_SHA256)


def test_v2_is_v1_minus_the_five_unsourced_genera():
    v1, v2 = load_list("extended_reagent_list_v1"), load_list("extended_reagent_list_v2")
    assert set(v1["genera"]) - set(v2["genera"]) == set(REMOVED_IN_V2)
    assert set(v2["genera"]) <= set(v1["genera"])
    assert v1["label"] == v2["label"] == "extended_reagent_list"        # flag labels are unchanged across versions
    assert v2["list_id"] == "extended_reagent_list_v2" and v2["version"] == "2" and v2["status"] == "CURRENT"
    assert v2["supersedes"] == "extended_reagent_list_v1"
    assert sorted(v2["removed_from_previous_version"]) == sorted(REMOVED_IN_V2)
    for g in REMOVED_IN_V2:
        assert g in v2["description"], g


def test_synonyms_v2_keeps_only_the_verified_entries():
    s1, s2 = available_synonym_tables()["genus_synonyms_v1"], available_synonym_tables()["genus_synonyms_v2"]
    pairs1 = [(e["current"], e["listed_as"]) for e in s1["synonyms"]]
    pairs2 = [(e["current"], e["listed_as"]) for e in s2["synonyms"]]
    assert pairs1 == [("Methylorubrum", "Methylobacterium"), ("Cutibacterium", "Propionibacterium"),
                      ("Agrobacterium", "Rhizobium"), ("Sinorhizobium", "Ensifer")]      # historical, unchanged
    assert pairs2 == pairs1[:2]
    assert s2["status"] == "CURRENT" and s2["version"] == "2" and s2["supersedes"] == "genus_synonyms_v1"


def test_registry_marks_v1_superseded_but_reproducible_without_editing_the_files():
    for k, new in (("extended_reagent_list_v1", "extended_reagent_list_v2"), ("genus_synonyms_v1", "genus_synonyms_v2"),
                   ("salter2014_table1_v1", "salter2014_table1_v2")):
        assert LIST_REGISTRY[k]["status"] == "SUPERSEDED-BUT-REPRODUCIBLE"
        assert LIST_REGISTRY[k]["superseded_by"] == new
        assert list_status(k, "anything").startswith("SUPERSEDED-BUT-REPRODUCIBLE (superseded by " + new)
    # the historical file text is untouched (it still carries its historical status)
    assert json.loads(_bytes("extended_reagent_list_v1.json"))["status"].startswith("CURRENT (literature support")
    assert json.loads(_bytes("salter2014_table1_v1.json"))["status"] == (
        "SUPERSEDED by salter2014_table1_v2 (kept so that results produced with version 1 can be reproduced)")
    # the corrected salter2014_table1_v1 status text lives in the registry, not in the file
    s = list_status("salter2014_table1_v1", "anything")
    for g in ("Geobacillus", "Staphylococcus", "Abiotrophia", "Brevibacillus", "Brochothrix", "Facklamia",
              "Streptococcus"):
        assert g in s, g
    assert "differs from published Table 1" in s
    assert list_status("extended_reagent_list_v2", "CURRENT") == "CURRENT"
    assert set(LIST_REGISTRY) <= set(available_lists()) | set(available_synonym_tables())


def test_list_contaminant_lists_shows_versions_and_supersession(capsys):
    assert main(["list-contaminant-lists"]) == 0
    rows = {l.split("\t")[0]: l.split("\t") for l in capsys.readouterr().out.splitlines()}
    assert set(rows) == {"salter2014_table1_v1", "salter2014_table1_v2", "extended_reagent_list_v1",
                         "extended_reagent_list_v2", "genus_synonyms_v1", "genus_synonyms_v2"}
    assert rows["extended_reagent_list_v1"][3] == "12 genera"
    assert rows["extended_reagent_list_v1"][4].startswith("SUPERSEDED-BUT-REPRODUCIBLE (superseded by extended_reagent_list_v2")
    assert rows["extended_reagent_list_v2"][3] == "7 genera" and rows["extended_reagent_list_v2"][4] == "CURRENT"
    assert rows["genus_synonyms_v1"][1] == "synonym table" and rows["genus_synonyms_v1"][3] == "4 entries"
    assert rows["genus_synonyms_v1"][4].startswith("SUPERSEDED-BUT-REPRODUCIBLE (superseded by genus_synonyms_v2")
    assert rows["genus_synonyms_v2"][3] == "2 entries" and rows["genus_synonyms_v2"][4] == "CURRENT"
    assert rows["salter2014_table1_v1"][3] == "89 genera"
    assert rows["salter2014_table1_v1"][4].startswith(
        "SUPERSEDED-BUT-REPRODUCIBLE (superseded by salter2014_table1_v2; differs from published Table 1: includes "
        "Geobacillus and Staphylococcus (not in Table 1); lacks Abiotrophia, Brevibacillus, Brochothrix, Facklamia, "
        "Streptococcus; kept so that earlier results can be reproduced")


def test_every_v1_list_file_is_byte_identical_to_the_validated_commit():
    """All historical (v1) list files carry the c9368fd bytes (sha256 recorded at that commit)."""
    validated = {"salter2014_table1_v1.json": "d99cbfd3065a9e40d5fc4d8196001293df0bec35549c94159adc36f11d4a97e3",
                 "extended_reagent_list_v1.json": "fcf438d8d258f84c70f4bace7fe314b3e70ee0238f52808b0b6fa9dab3235c73",
                 "genus_synonyms_v1.json": "c04f1819cdc01ca04db078fd8be2f4c9f90824f00372c491b1404e5ccdc9de88"}
    assert sorted(f for f in os.listdir(LISTS) if f.endswith("_v1.json")) == sorted(validated)
    for name, h in validated.items():
        assert hashlib.sha256(_bytes(name)).hexdigest() == h, name


# ---------------------------------------------------------------- regression: historical flags (synthetic data)
# Synthetic genus column; the expected flags under the v1 lists are those of the validated release (c9368fd).
SYNTHETIC = [
    ("g01", "Agrobacterium"), ("g02", "Ensifer"), ("g03", "Herminiimonas"), ("g04", "Shinella"),
    ("g05", "Sinorhizobium"), ("g06", "agrobacterium"), ("g07", "Agrobacterium|Fakeobacter"),
    ("g08", "Agrobacterium|Ralstonia"), ("g09", "Achromobacter"), ("g10", "Ralstonia"), ("g11", "Methylorubrum"),
    ("g12", "Fakeobacter"), ("g13", "Rhizobium"), ("g14", "Bosea|Sphingobacterium"), ("g15", ""),
]
EXPECTED_V1 = {
    "g01": ("all", "extended_reagent_list", "Agrobacterium"),
    "g02": ("all", "extended_reagent_list", "Ensifer"),
    "g03": ("all", "extended_reagent_list", "Herminiimonas"),
    "g04": ("all", "extended_reagent_list", "Shinella"),
    "g05": ("all", "extended_reagent_list", "Sinorhizobium"),
    "g06": ("all", "extended_reagent_list", "Agrobacterium"),
    "g07": ("partial", "partial:extended_reagent_list", "Agrobacterium"),
    "g08": ("all", "extended_reagent_list,salter2014", "Agrobacterium|Ralstonia"),
    "g09": ("all", "extended_reagent_list", "Achromobacter"),
    "g10": ("all", "salter2014", "Ralstonia"),
    "g11": ("all", "salter2014_synonym", "Methylobacterium"),
    "g12": ("none", "", ""),
    "g13": ("all", "salter2014", "Rhizobium"),
    "g14": ("all", "extended_reagent_list,salter2014", "Bosea|Sphingobacterium"),
    "g15": ("none", "", ""),
}
# under v2 only the rows involving the five removed genera change
EXPECTED_V2 = dict(EXPECTED_V1, **{
    "g01": ("none", "", ""), "g02": ("none", "", ""), "g03": ("none", "", ""), "g04": ("none", "", ""),
    "g05": ("none", "", ""), "g06": ("none", "", ""), "g07": ("none", "", ""),
    "g08": ("partial", "partial:salter2014", "Ralstonia"),
})


def _flags(fl):
    t = pd.DataFrame(SYNTHETIC, columns=["id", "genus"])
    o = flag_table(t, "genus", fl, "|", canonical_column=True)
    return {r.id: (r.contaminant_flag_kind, r.contaminant_flag, r.contaminant_genus_canonical) for r in o.itertuples()}


@pytest.mark.parametrize("apply_all", [False, True])
def test_v1_lists_reproduce_the_historical_flags(apply_all):
    assert _flags(GenusFlagger(HISTORICAL["lists"], HISTORICAL["synonyms"], apply_all)) == EXPECTED_V1


@pytest.mark.parametrize("apply_all", [False, True])
def test_v2_lists_do_not_flag_the_removed_genera(apply_all):
    got = _flags(GenusFlagger(CURRENT["lists"], CURRENT["synonyms"], apply_all))
    assert got == EXPECTED_V2
    assert {k for k in EXPECTED_V1 if EXPECTED_V1[k] != got[k]} == {"g01", "g02", "g03", "g04", "g05", "g06", "g07",
                                                                     "g08"}


def test_v1_and_v2_differ_only_for_the_removed_genera_on_every_listed_genus():
    f1 = GenusFlagger(HISTORICAL["lists"], HISTORICAL["synonyms"])
    f2 = GenusFlagger(CURRENT["lists"], CURRENT["synonyms"])
    every = set()
    for k in ("salter2014_table1_v1", "salter2014_table1_v2", "extended_reagent_list_v1", "extended_reagent_list_v2"):
        every |= set(load_list(k)["genera"])
    every |= {"Methylorubrum", "Cutibacterium", "Rhizobium", "Fakeobacter"}
    changed = {g for g in every if f1.flag([g]) != f2.flag([g])}
    assert changed == set(REMOVED_IN_V2)


@pytest.mark.parametrize("which,expected", [("historical", EXPECTED_V1), ("current", EXPECTED_V2)])
def test_flag_genera_cli_with_a_config_naming_the_list_versions(tmp_path, which, expected):
    """End to end through the documented configuration snippet (docs/contaminant_lists.md)."""
    cfg = tmp_path / f"{which}.json"
    cfg.write_text(json.dumps({"contamination": HISTORICAL if which == "historical" else CURRENT}))
    t = tmp_path / "groups.tsv"
    t.write_text("id\tgenus\n" + "".join(f"{i}\t{g}\n" for i, g in SYNTHETIC))
    out = tmp_path / "flags.tsv"
    assert main(["flag-genera", "--table", str(t), "--genus-column", "genus", "--config", str(cfg),
                 "--out", str(out)]) == 0
    o = pd.read_csv(out, sep="\t", dtype=str, keep_default_na=False)
    got = {r.id: (r.contaminant_flag_kind, r.contaminant_flag, r.contaminant_genus_canonical) for r in o.itertuples()}
    assert got == expected


def test_pipeline_records_the_selected_list_versions(example_dir, tmp_path):
    """A run with the historical configuration records extended_reagent_list_v1 / genus_synonyms_v1; one with the
    current configuration records the v2 ids. The synthetic example contains none of the removed genera, so the
    flag counts are equal."""
    res = {}
    for which, c in (("historical", HISTORICAL), ("current", CURRENT)):
        cfg = tmp_path / f"{which}.json"
        cfg.write_text(json.dumps({"contamination": c}))
        out = tmp_path / which
        assert main(["run", "--report", str(example_dir / "report.tsv"), *[str(a) for a in fasta_args(example_dir)],
                     "--metadata", str(example_dir / "metadata.tsv"), "--config", str(cfg), "--out", str(out)]) == 0
        res[which] = json.load(open(out / "summary.json"))["qc"]
    assert res["historical"]["contaminant_lists"] == {"salter2014_table1_v2": "2", "extended_reagent_list_v1": "1"}
    assert res["historical"]["synonym_table"] == "genus_synonyms_v1"
    assert res["current"]["contaminant_lists"] == {"salter2014_table1_v2": "2", "extended_reagent_list_v2": "2"}
    assert res["current"]["synonym_table"] == "genus_synonyms_v2"
    assert res["historical"]["contaminant_flag_counts"] == res["current"]["contaminant_flag_counts"]


# ---------------------------------------------------------------- historical outputs, byte for byte (synthetic example)
# The defaults switched to the v2 lists at 1.0.0 (Controller decision). The four synthetic expected files
# that record the list ids were regenerated; their previous versions (identical to the validated commit c9368fd) are kept
# in tests/data/expected_v1_lists/ (see the README there). sha256 = the previous lines of expected_output/SHA256SUMS.
EXPECTED_V1_DIR = os.path.join(ROOT, "tests", "data", "expected_v1_lists")
EXPECTED_V1_SHA256 = {
    "config_used.json": "0dfdfc99555a52dd0eb42b5199923d46b5e5226a8fbec4b9a3d89c25c5d937ac",
    "report.html": "04b17a14e0738b03cb96cae48bcbdaad386f59aff3ab15de4666ea91fcece17f",
    "report.md": "a238daa596043e57e676914824c0b4fd28b8151948d0f0e36accbc5c41ecba87",
    "summary.json": "a1be7498322c9a14c382b79ae2f4894dc2c8c377e58f297dae781540dcf16ce2",
}
# config_sha256 of the original generation run, recorded in expected_output/provenance.json
HISTORICAL_CONFIG_SHA256 = "927cd73a6afa74077f23cc6e5c78f09a0a2bff3586aa36b6e2b701fab16db735"


def _bytes_at(d, rel):
    with open(os.path.join(d, rel), "rb") as fh:
        return fh.read()


def test_stored_v1_list_outputs_are_the_previous_expected_files():
    assert sorted(f for f in os.listdir(EXPECTED_V1_DIR) if f != "README.md") == sorted(EXPECTED_V1_SHA256)
    for name, h in EXPECTED_V1_SHA256.items():
        assert hashlib.sha256(_bytes_at(EXPECTED_V1_DIR, name)).hexdigest() == h, name


def test_config_naming_the_v1_lists_reproduces_the_historical_synthetic_outputs(tmp_path, monkeypatch):
    """The synthetic example run (command of run_example.sh, relative data/ paths) with a configuration naming
    extended_reagent_list_v1 + genus_synonyms_v1 reproduces all 17 deterministic files of the historical expected
    output byte for byte: the 4 list-recording files from tests/data/expected_v1_lists, the other 13 from
    examples/synthetic/expected_output (unchanged by the default switch)."""
    example = os.path.join(ROOT, "examples", "synthetic")
    exp_dir = os.path.join(example, "expected_output")
    cfg = tmp_path / "historical_lists.json"
    cfg.write_text(json.dumps({"contamination": HISTORICAL}))
    work = tmp_path / "synthetic"
    shutil.copytree(os.path.join(example, "data"), work / "data")
    monkeypatch.chdir(work)
    assert main(["run", "--report", "data/report.tsv", "--fasta", "human:data/human.fasta",
                 "--fasta", "contaminant:data/contaminants.fasta", "--fasta", "bacterial:discovery:data/bacteria.fasta",
                 "--fasta", "entrapment:data/entrapment.fasta", "--metadata", "data/metadata.tsv",
                 "--config", str(cfg), "--out", "fresh"]) == 0
    fresh = str(work / "fresh")

    def listing(base):
        return sorted(os.path.relpath(os.path.join(r, f), base) for r, _, fs in os.walk(base) for f in fs)

    nondeterministic = {"provenance.json", "SHA256SUMS"}
    files = [f for f in listing(fresh) if f not in nondeterministic]
    assert files == [f for f in listing(exp_dir) if f not in nondeterministic]
    assert len(files) == 17
    for rel in files:
        ref = EXPECTED_V1_DIR if rel in EXPECTED_V1_SHA256 else exp_dir
        assert _bytes_at(fresh, rel) == _bytes_at(ref, rel), rel
    # the historical configuration is the same configuration as the original generation run
    assert json.load(open(os.path.join(fresh, "provenance.json")))["config_sha256"] == HISTORICAL_CONFIG_SHA256
