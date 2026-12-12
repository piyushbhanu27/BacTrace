"""Regression tests for the RC2 residual cleanup (R1-R5)."""
import importlib

import pytest

from bactrace.cli import build_parser


# ---------------------------------------------------------------- R1: 'confidence' -> 'entrapment'
def test_r1_entrapment_module_and_stage_names():
    importlib.import_module("bactrace.entrapment")
    with pytest.raises(ImportError):
        importlib.import_module("bactrace.confidence")
    from bactrace import pipeline
    assert "entrapment" in pipeline.ALL_MODULES
    assert "confidence" not in pipeline.ALL_MODULES


def test_r1_cli_subcommand_renamed_without_alias():
    p = build_parser()
    choices = next(a for a in p._actions if getattr(a, "choices", None) and "run" in a.choices).choices
    assert "entrapment" in choices
    assert "confidence" not in choices
    with pytest.raises(SystemExit):
        p.parse_args(["confidence", "--report", "r", "--fasta", "f", "--out", "o"])
    ns = p.parse_args(["entrapment", "--report", "r", "--fasta", "f", "--out", "o"])
    assert ns.modules == ("specificity", "entrapment")


# ---------------------------------------------------------------- R2: paired-estimator residue removed
def test_r2_paired_peptides_removed():
    from bactrace import refdb
    assert not hasattr(refdb, "paired_peptides")
    assert not hasattr(refdb, "_pieces")
    # the record-level provenance field that generate_entrapment still writes is retained
    assert "paired_source" in refdb.RefRecord.__dataclass_fields__


# ---------------------------------------------------------------- R3: unknown config keys, including '_'-prefixed ones
def _cfg_file(tmp_path, obj):
    import json
    p = tmp_path / "c.json"
    p.write_text(json.dumps(obj))
    return str(p)


@pytest.mark.parametrize("obj,key", [({"_q_precursor_max": 0.01}, "_q_precursor_max"),
                                     ({"filters": {"_q_precursor_max": 0.01}}, "filters._q_precursor_max"),
                                     ({"_": 1}, "_"), ({"__doc": "x"}, "__doc"), ({"_docs": "x"}, "_docs"),
                                     ({"filters": {"q_precursor_mx": 0.01}}, "filters.q_precursor_mx")])
def test_r3_unknown_keys_rejected(tmp_path, obj, key):
    from bactrace.config import load_config
    from bactrace.errors import ConfigError
    with pytest.raises(ConfigError, match="unknown configuration key '" + key.replace(".", r"\.") + "'"):
        load_config(_cfg_file(tmp_path, obj))


def test_r3_documentation_keys_still_accepted(tmp_path):
    from bactrace.config import load_config
    cfg = load_config(_cfg_file(tmp_path, {"_doc": "note", "_comment": "other note", "filters": {"_comment": "c"}}))
    assert cfg["_doc"] == "note" and cfg["_comment"] == "other note"
    assert cfg["filters"]["q_precursor_max"] == load_config()["filters"]["q_precursor_max"]


def test_r3_cli_exit_code_2_for_underscore_typo(tmp_path, capsys):
    from bactrace.cli import main
    rc = main(["validate", "--config", _cfg_file(tmp_path, {"_q_precursor_max": 0.01})])
    assert rc == 2
    assert "unknown configuration key '_q_precursor_max'" in capsys.readouterr().err


# ---------------------------------------------------------------- R4: no argparse prefix abbreviations
def _all_parsers(p):
    import argparse
    yield p
    for a in p._actions:
        if isinstance(a, argparse._SubParsersAction):
            for sp in a.choices.values():
                yield from _all_parsers(sp)


def test_r4_allow_abbrev_disabled_everywhere():
    parsers = list(_all_parsers(build_parser()))
    assert len(parsers) >= 10
    assert [p.prog for p in parsers if p.allow_abbrev] == []


@pytest.mark.parametrize("argv", [["--vers"], ["validate", "--rep", "r.tsv"], ["validate", "--out", "o", "--met", "m"],
                                  ["build-db", "--fasta", "human:x", "--gen", "shuffle", "--out", "o"],
                                  ["run", "--report", "r", "--fasta", "f", "--out", "o", "--skip-val"],
                                  ["flag-genera", "--table", "t", "--genus-col", "g", "--out", "o"],
                                  ["init-config", "--ou", "o"]])
def test_r4_prefix_abbreviations_rejected(argv, capsys):
    with pytest.raises(SystemExit) as e:
        build_parser().parse_args(argv)
    assert e.value.code == 2
    err = capsys.readouterr().err
    assert "unrecognized arguments" in err or "required" in err


def test_r4_full_option_names_still_work():
    ns = build_parser().parse_args(["build-db", "--fasta", "human:x", "--generate-entrapment", "shuffle", "--out", "o"])
    assert ns.gen == "shuffle"


# ---------------------------------------------------------------- R5: case-insensitive genus matching
def test_r5_flagger_is_case_insensitive():
    from bactrace.contamination import GenusFlagger
    f = GenusFlagger(["salter2014_table1_v2", "extended_reagent_list_v1"], "genus_synonyms_v1")
    ref = f.flag(["Facklamia", "Sphingomonas"])
    assert ref == ("all", "salter2014")
    for variant in (["facklamia", "sphingomonas"], ["FACKLAMIA", "SPHINGOMONAS"], ["fAcKlAmIa", "sphingomonas"]):
        assert f.flag(variant) == ref
    assert f.flag(["staphylococcus"]) == ("none", "")          # not listed: stays unflagged in any case
    assert f.flag(["methylorubrum"]) == ("all", "salter2014_synonym")     # synonym lookup is case-insensitive too
    assert f.flag(["CUTIBACTERIUM"]) == ("all", "salter2014_synonym")


def test_r5_canonical_spelling_from_the_list():
    from bactrace.contamination import GenusFlagger
    f = GenusFlagger(["salter2014_table1_v2", "extended_reagent_list_v1"], "genus_synonyms_v1")
    assert f.canonical_genera(["facklamia", "SPHINGOMONAS", "staphylococcus"]) == ["Facklamia", "Sphingomonas"]
    assert f.canonical_genera(["methylorubrum"]) == ["Methylobacterium"]     # synonym -> spelling used in the list


def test_r5_flag_genera_cli_case_insensitive_with_canonical_column(tmp_path):
    import pandas as pd
    from bactrace.cli import main
    t = tmp_path / "in.tsv"
    t.write_text("id\tgenus\na\tfacklamia|SPHINGOMONAS\nb\tFacklamia|Sphingomonas\nc\tstaphylococcus\nd\tfacklamia|staphylococcus\n")
    o = tmp_path / "out.tsv"
    assert main(["flag-genera", "--table", str(t), "--genus-column", "genus", "--out", str(o)]) == 0
    d = pd.read_csv(o, sep="\t", keep_default_na=False).set_index("id")
    assert list(d.contaminant_flag_kind) == ["all", "all", "none", "partial"]
    assert d.loc["a", "contaminant_flag"] == d.loc["b", "contaminant_flag"] == "salter2014"
    assert d.loc["a", "contaminant_genus_canonical"] == "Facklamia|Sphingomonas"
    assert d.loc["b", "contaminant_genus_canonical"] == "Facklamia|Sphingomonas"
    assert d.loc["c", "contaminant_genus_canonical"] == ""
    assert d.loc["d", "contaminant_genus_canonical"] == "Facklamia"


# ---------------------------------------------------------------- R7: no stale 'rerun pending' notes
def _repo_file(*parts):
    import os
    return os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), *parts)


R7_FILES = (("docs", "validation.md"), ("examples", "public_demo_pxd055981", "README.md"))
PLACEHOLDER = "Validated at commit: TO BE FILLED BY RELEASE PREPARATION"


@pytest.mark.parametrize("parts", R7_FILES)
def test_r7_no_stale_rerun_pending_note(parts):
    text = open(_repo_file(*parts), encoding="utf-8").read()
    assert "rerun pending" not in text.lower()


def _validated_commit_lines(text):
    import re
    return re.findall(r"Validated at commit:[^\n]*", text)


def _commit_line_ok(line):
    import re
    return line == PLACEHOLDER or bool(re.fullmatch(r"Validated at commit: [0-9a-f]{40}", line))


@pytest.mark.parametrize("parts", R7_FILES)
def test_r7_validation_statement_and_commit_line(parts):
    """The validated-commit line is either the release-preparation placeholder or a full 40-hex commit id."""
    text = open(_repo_file(*parts), encoding="utf-8").read()
    lines =_validated_commit_lines(text)
    assert len(lines) == 1                                    # exactly one statement, never an invented value
    line = lines[0].rstrip()
    assert _commit_line_ok(line), line
    assert "historical RC1" in text


@pytest.mark.parametrize("line,ok", [
    (PLACEHOLDER, True),
    ("Validated at commit: " + "0123456789abcdef" * 2 + "01234567", True),
    ("Validated at commit: 4394c76", False),                  # abbreviated hash
    ("Validated at commit: " + "A" * 40, False),              # not lower-case hex
    ("Validated at commit: " + "a" * 41, False),
    ("Validated at commit: SOMETHING ELSE", False),
    ("Validated at commit: " + "a" * 40 + " (pending)", False),
])
def test_r7_commit_line_acceptance_rule(line, ok):
    assert _commit_line_ok(line) is ok


# ---------------------------------------------------------------- H2: no internal task identifiers anywhere in the tree
def test_no_internal_task_identifiers_in_tree():
    import os
    root = _repo_file()
    needle = "T" + "2026"                                    # assembled so that this file does not match itself
    skip_dirs = {".git", "__pycache__", ".pytest_cache", "build", "dist", ".eggs"}
    hits = []
    for dp, dn, fn in os.walk(root):
        dn[:] = [d for d in dn if d not in skip_dirs and not d.endswith(".egg-info")]
        for f in fn:
            path = os.path.join(dp, f)
            try:
                with open(path, encoding="utf-8") as fh:
                    text = fh.read()
            except (UnicodeDecodeError, OSError):
                continue
            if needle in text:
                hits.append(os.path.relpath(path, root))
    assert not hits, hits
