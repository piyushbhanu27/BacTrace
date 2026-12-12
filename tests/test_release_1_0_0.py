"""Release 1.0.0 preparation: version, provenance and documentation hygiene (no change to scientific outputs)."""
import json
import os
import re

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VALIDATED_COMMIT = "c9368fdb483c742e460ae18062792db39d2abeb9"


def _read(*parts):
    with open(os.path.join(ROOT, *parts), encoding="utf-8") as fh:
        return fh.read()


def _flat(*parts):
    return " ".join(_read(*parts).split())


# ---------------------------------------------------------------- item 1: version and provenance
def test_version_is_1_0_0_everywhere():
    from bactrace import __version__
    assert __version__ == "1.0.0"
    assert re.search(r'^version = "1\.0\.0"$', _read("pyproject.toml"), re.M)
    assert re.search(r"^version: 1\.0\.0$", _read("CITATION.cff"), re.M)
    prov = json.loads(_read("examples", "synthetic", "expected_output", "provenance.json"))
    assert prov["version"] == "1.0.0" and prov["software"] == "bactrace"


# Files in which release-candidate version strings may appear, because they describe history.
HISTORY_FILES = {
    "CHANGELOG.md", "docs/validation.md", "docs/release_provenance.md", "docs/testing.md",
    "examples/public_demo_pxd055981/README.md", "examples/public_demo_pxd055981/expected_summary.json",
    "examples/synthetic/README.md", "tests/test_release_1_0_0.py",
}


def test_no_release_candidate_version_outside_history_files():
    hits = []
    for dp, dn, fn in os.walk(ROOT):
        dn[:] = [d for d in dn if d not in {".git", "__pycache__", ".pytest_cache", "build", "dist"}
                 and not d.endswith(".egg-info")]
        for f in fn:
            rel = os.path.relpath(os.path.join(dp, f), ROOT).replace(os.sep, "/")
            if rel in HISTORY_FILES or rel.startswith("release_metadata/"):
                continue
            try:
                text = open(os.path.join(dp, f), encoding="utf-8").read()
            except (UnicodeDecodeError, OSError):
                continue
            if re.search(r"1\.0\.0rc\d", text):
                hits.append(rel)
    assert hits == []


def test_synthetic_provenance_differs_from_the_validated_record_only_by_version():
    """The committed provenance.json is the record of the original generation run; at release preparation only its
    version field was changed. Every other field must still be that record."""
    prov = json.loads(_read("examples", "synthetic", "expected_output", "provenance.json"))
    assert prov["python"] == "3.13.5" and prov["dependencies"]["pyarrow"] == "not installed"
    assert prov["finished_utc"] == "2026-12-06T20:09:43Z"
    assert prov["config_sha256"] == "927cd73a6afa74077f23cc6e5c78f09a0a2bff3586aa36b6e2b701fab16db735"
    t = _flat("examples", "synthetic", "README.md")
    assert "only the `version` field of `expected_output/provenance.json` was changed" in t


@pytest.mark.parametrize("parts", [("docs", "validation.md"), ("examples", "public_demo_pxd055981", "README.md")])
def test_validated_commit_is_named_with_the_release_diff_pointer(parts):
    t = _read(*parts)
    assert t.count(f"Validated at commit: {VALIDATED_COMMIT}\n") == 1
    assert "release_provenance.md" in t
    assert "TO BE FILLED BY RELEASE PREPARATION" not in t


def test_expected_summary_doc_names_the_validated_commit():
    doc = json.loads(_read("examples", "public_demo_pxd055981", "expected_summary.json"))["_doc"]
    assert VALIDATED_COMMIT in doc and "docs/release_provenance.md" in doc


# ---------------------------------------------------------------- item 2: testing documentation in one place
def test_testing_md_separates_full_suite_from_distribution_checks():
    t = _flat("docs", "testing.md")
    assert "Four full-suite environments" in t and "Four distribution-installation checks" in t
    for env in ("py3.10 plain", "py3.10 locked", "py3.12 plain", "py3.12 locked"):
        assert f"| {env} |" in t, env
    assert t.count("| 176 | 0 | 0 |") == 2 and t.count("| 175 | 0 | 1 |") == 2
    for dist in ("| wheel | 3.10.22 |", "| wheel | 3.12.15 |", "| sdist | 3.10.22 |", "| sdist | 3.12.15 |"):
        assert dist in t, dist
    assert "test_sdist_is_complete_enough_to_run_its_own_tests" in t and "setuptools" in t
    assert "not** runs of the test suite" in t


def test_test_counts_are_given_only_in_testing_md():
    """Counts of passed/skipped tests appear in docs/testing.md only; other documents link to it."""
    pat = re.compile(r"\b\d+ (passed|skipped)\b|\b\d+ tests\b")
    for parts in (("README.md",), ("CHANGELOG.md",), ("docs", "validation.md"), ("examples", "synthetic", "README.md"),
                  ("examples", "public_demo_pxd055981", "README.md"), ("CONTRIBUTING.md",)):
        assert not pat.search(_flat(*parts)), parts
    for parts in (("README.md",), ("docs", "validation.md")):
        assert "testing.md" in _read(*parts), parts


# ---------------------------------------------------------------- item 3: yeast wording
# Claims about the ORIGIN of the unexpected yeast assignments in the yeast-free PXD055981 runs that the evidence does
# not support, in either direction (artefact / carry-over / genuine yeast material).
FORBIDDEN_YEAST_CLAIMS = [
    r"\b(are|is|were|was)\s+(likely\s+|probably\s+)?(protein[- ]inference\s+|search[- ]space\s+)?artefacts?\b",
    r"\b(are|is|were|was)\s+(likely\s+|probably\s+)?(protein[- ]inference\s+|search[- ]space\s+)?artifacts?\b",
    r"\bartefacts?\s+of\s+the\s+search\s+space\b",
    r"\b(do|does|did)\s+not\s+(demonstrate|indicate|reflect|represent)\s+yeast\b",
    r"\bnot\s+evidence\s+of\s+yeast\b",
    r"\b(are|is|were|was)\s+(due\s+to\s+|caused\s+by\s+|explained\s+by\s+)?carry-?over\b",
    r"\b(are|is|were|was)\s+(genuine|true|real)\s+(low-level\s+)?yeast\b",
    r"\b(confirms?|confirmed|proves?|proved|establish(es|ed)?)\s+(the\s+presence\s+of\s+)?yeast\s+material\b",
]
YEAST_SCAN_EXT = (".md", ".py", ".json", ".sh", ".html", ".txt", ".cff")


def _yeast_scan_files():
    for top in ("README.md", "CHANGELOG.md", "CONTRIBUTING.md", "CITATION.cff"):
        yield top
    for sub in ("docs", "examples", "src", "release_metadata"):
        for dp, dn, fn in os.walk(os.path.join(ROOT, sub)):
            dn[:] = [d for d in dn if d not in {"__pycache__"}]
            for f in fn:
                if f.endswith(YEAST_SCAN_EXT):
                    yield os.path.relpath(os.path.join(dp, f), ROOT)


def test_no_unsupported_claims_about_the_origin_of_yeast_assignments():
    hits = []
    for rel in _yeast_scan_files():
        p = os.path.join(ROOT, rel)
        if not os.path.isfile(p):
            continue
        text = " ".join(open(p, encoding="utf-8").read().split())
        for pat in FORBIDDEN_YEAST_CLAIMS:
            for m in re.finditer(pat, text, re.I):
                hits.append((rel, m.group(0)))
    assert hits == []


@pytest.mark.parametrize("text,bad", [
    ("these assignments are protein-inference artefacts of the search space", True),
    ("They do not demonstrate yeast material or carry-over.", True),
    ("the hits were carry-over from earlier runs", True),
    ("the assignments are genuine yeast material", True),
    ("the individual origins have not been established", False),
    ("explanations not excluded: carry-over, and true low-level yeast material", False),
])
def test_forbidden_yeast_claim_patterns(text, bad):
    assert any(re.search(p, text, re.I) for p in FORBIDDEN_YEAST_CLAIMS) is bad


def test_yeast_documents_state_origins_not_established_and_keep_numbers():
    for parts in (("docs", "validation.md"), ("examples", "public_demo_pxd055981", "README.md")):
        t = _flat(*parts)
        assert "individual origins of the unexpected yeast assignments have not been established" in t, parts
        for n in ("25 of the 85 yeast-exclusive peptides", "2 literally", "19 of the 68 exclusive-assignment groups",
                  "34 of the 83 `entrapment_only` groups", "About 60 of the 85 peptides"):
            assert n in t, (parts, n)


# ---------------------------------------------------------------- item 4: contaminant lists
LISTS = os.path.join(ROOT, "src", "bactrace", "data", "contaminant_genera")
# SHA-256 of the default list file as validated (commit c9368fd); it must never change.
SALTER_V2_SHA256 = "0055af2e77f61f75fb7532b511275eb82159a9dcc6a3e723383cf20261d3d948"
# SHA-256 of the genus names (sorted, joined by newlines): content hash independent of JSON formatting.
SALTER_V2_GENERA_SHA256 = "192f1a90e5ae26333c832e4234bd30559c6dc45110f66e683e88fd186007eb20"


def test_default_list_file_is_pinned_byte_for_byte():
    import hashlib
    data = open(os.path.join(LISTS, "salter2014_table1_v2.json"), "rb").read()
    assert hashlib.sha256(data).hexdigest() == SALTER_V2_SHA256
    g = json.loads(data)["genera"]
    assert len(g) == 92 == len(set(g)) and g == sorted(g)
    assert hashlib.sha256("\n".join(g).encode()).hexdigest() == SALTER_V2_GENERA_SHA256
    from bactrace.contamination import load_list
    assert load_list("salter2014_table1_v2")["genera"] == g      # the packaged loader returns the pinned content


def test_default_configuration_lists():
    """Controller decision at 1.0.0 release preparation: the 1.0.0 default uses salter2014_table1_v2 (unchanged, pinned above),
    extended_reagent_list_v2 and genus_synonyms_v2. The v1 lists stay available by configuration
    (see tests/test_list_versions.py and docs/contaminant_lists.md)."""
    from bactrace.config import default_config
    c = default_config()["contamination"]
    assert c["lists"] == ["salter2014_table1_v2", "extended_reagent_list_v2"]
    assert c["synonyms"] == "genus_synonyms_v2" and c["apply_all_synonyms"] is False


def test_extended_list_v2_has_a_source_for_every_genus_and_no_unsourced_genus():
    # list versioning (founder decision 2026-12-09): the corrected list is version 2; version 1 is kept unchanged
    j = json.load(open(os.path.join(LISTS, "extended_reagent_list_v2.json"), encoding="utf-8"))
    assert j["version"] == "2" and j["label"] == "extended_reagent_list" and j["status"] == "CURRENT"
    assert j["genera"] == ["Achromobacter", "Aminobacter", "Bosea", "Caulobacter", "Microbacterium", "Pelomonas",
                           "Sphingobacterium"]
    assert set(j["genus_sources"]) == set(j["genera"])
    assert all(s["sources"] and s["location"] and s["verification"] for s in j["genus_sources"].values())
    for g in ("Agrobacterium", "Ensifer", "Herminiimonas", "Shinella", "Sinorhizobium"):
        assert g not in j["genera"]


def test_synonym_table_v2_default_entries_unchanged_in_effect_and_optional_entries_removed():
    j = json.load(open(os.path.join(LISTS, "genus_synonyms_v2.json"), encoding="utf-8"))
    eff = [(e["current"], e["listed_as"], e["apply_by_default"], e["flag_label"]) for e in j["synonyms"]]
    assert eff == [("Methylorubrum", "Methylobacterium", True, "salter2014_synonym"),
                   ("Cutibacterium", "Propionibacterium", True, "salter2014_synonym")]
    v1 = json.load(open(os.path.join(LISTS, "genus_synonyms_v1.json"), encoding="utf-8"))
    assert [(e["current"], e["listed_as"], e["apply_by_default"], e["flag_label"])
            for e in v1["synonyms"] if e["apply_by_default"]] == eff        # same default-applied entries as v1
    from bactrace.contamination import GenusFlagger
    f = GenusFlagger(["salter2014_table1_v2", "extended_reagent_list_v2"], "genus_synonyms_v2", apply_all_synonyms=True)
    assert f.flag(["Agrobacterium"]) == ("none", "") and f.flag(["Sinorhizobium"]) == ("none", "")


def test_default_flagging_of_the_synthetic_genera_unchanged():
    """Flags of every genus in the synthetic example (and Escherichia, the PXD055981 genus) under the defaults."""
    from bactrace.config import default_config
    from bactrace.contamination import flagger_from_config
    f = flagger_from_config(default_config())
    expect = {"Variovorax": "salter2014", "Ralstonia": "salter2014", "Sphingomonas": "salter2014",
              "Escherichia": "salter2014", "Paracoccus": "salter2014", "Fakeobacter": "", "Megasphaera": "",
              "Methylorubrum": "salter2014_synonym", "Cutibacterium": "salter2014_synonym",
              "Bosea": "salter2014", "Achromobacter": "extended_reagent_list"}
    assert {g: f.genus_label(g) for g in expect} == expect


def test_contaminant_lists_doc_records_removals_and_scope():
    t = _flat("docs", "contaminant_lists.md")
    for needle in ("Agrobacterium, Ensifer, Herminiimonas, Shinella and Sinorhizobium were removed",
                   "negative \"blank\" controls", "does **not** come from the paper's separate",
                   "Agrobacterium → Rhizobium", "Sinorhizobium → Ensifer", "92 genera"):
        assert needle in t, needle
    c = _flat("CHANGELOG.md")
    assert "Agrobacterium, Ensifer, Herminiimonas, Shinella and Sinorhizobium" in c


# ---------------------------------------------------------------- item 6: metadata
def _leaf_keys(d, prefix=""):
    out = set()
    for k, v in d.items():
        if isinstance(v, dict):
            out |= _leaf_keys(v, prefix + k + ".")
        else:
            out.add(prefix + k)
    return out


def test_every_configuration_key_is_documented_and_every_documented_key_exists():
    from bactrace.config import default_config
    keys = _leaf_keys(default_config())
    doc = [l for l in _read("docs", "configuration.md").splitlines() if l.startswith("| `")]
    documented = {re.match(r"\| `([^`]+)`", l).group(1) for l in doc}
    assert documented == keys, (sorted(keys - documented), sorted(documented - keys))


def test_configuration_doc_defaults_match_default_config():
    from bactrace.config import default_config
    c = default_config()
    rows = {re.match(r"\| `([^`]+)` \| ([^|]*) \|", l).group(1): re.match(r"\| `([^`]+)` \| ([^|]*) \|", l).group(2)
            for l in _read("docs", "configuration.md").splitlines() if l.startswith("| `")}

    def get(path):
        v = c
        for p in path.split("."):
            v = v[p]
        return v
    for k, shown in rows.items():
        v = get(k)
        if isinstance(v, bool):
            assert shown.strip() == str(v).lower(), k
        elif v is None:
            assert shown.strip() == "null", k
        elif isinstance(v, (int, float)):
            assert shown.strip() == str(v), k
        elif isinstance(v, str) and k != "_doc":
            assert v in shown, k
        elif isinstance(v, list) and v and all(isinstance(x, str) for x in v):
            assert all(x in shown for x in v), k


def test_citation_cff_is_structurally_valid_cff_1_2_0():
    """Required CFF 1.2.0 keys are present (owner-supplied values are checked by test_release_hygiene)."""
    t = _read("CITATION.cff")
    for key in ("cff-version: 1.2.0", "message:", "title:", "authors:", "version: 1.0.0", "license: MIT",
                "type: software"):
        assert re.search(r"^" + re.escape(key), t, re.M), key
    assert re.search(r"^  - (family-names|name): ", t, re.M)
    assert "\t" not in t


def test_license_is_mit():
    t = _read("LICENSE")
    assert t.startswith("MIT License") and re.search(r"^Copyright \(c\) 2026 \S", t, re.M)
    assert "Permission is hereby granted, free of charge" in t


def test_workflowhub_material_is_deferred_and_not_shipped():
    """The RO-Crate/WorkflowHub drafts were deferred at 1.0.0 (kept outside the shipped tree); nothing refers to them."""
    assert not os.path.exists(os.path.join(ROOT, "docs", "workflow"))
    for parts in (("README.md",), ("MANIFEST.in",), ("docs", "usage.md"), ("docs", "validation.md"),
                  ("CONTRIBUTING.md",), ("CITATION.cff",)):
        assert "docs/workflow" not in _read(*parts), parts
    assert "Deferred" in _read("README.md")
    m = [l.strip() for l in _read("MANIFEST.in").splitlines()]
    assert "prune release_metadata" in m


def test_readme_installation_covers_wheel_sdist_source_locks_and_python_range():
    t = _flat("README.md")
    for needle in ("bactrace-1.0.0-py3-none-any.whl", "bactrace-1.0.0.tar.gz", 'python -m pip install ".[test]"',
                   "requirements-lock-py310.txt", "requirements-lock-py312.txt", "Python 3.10 to 3.12",
                   "--no-build-isolation", "## Quick start"):
        assert needle in t, needle


def test_release_provenance_lists_changed_files():
    t = _read("docs", "release_provenance.md")
    assert VALIDATED_COMMIT in t
    for path in ("pyproject.toml", "src/bactrace/__init__.py", "CITATION.cff",
                 "examples/synthetic/expected_output/provenance.json", "docs/release_provenance.md"):
        assert f"`{path}`" in t, path


# ---------------------------------------------------------------- independent validation of 84cb2f3: documentation
def test_release_provenance_does_not_list_the_restored_v1_list_file():
    """All v1 list files are byte-identical to the validated commit again, so none of them is a changed file."""
    t = _read("docs", "release_provenance.md")
    for name in ("salter2014_table1_v1.json", "extended_reagent_list_v1.json", "genus_synonyms_v1.json"):
        assert f"| `src/bactrace/data/contaminant_genera/{name}` |" not in t, name
    assert "differs only in its `status` text" not in _flat("docs", "release_provenance.md")
    assert "only its `status` text was edited" not in _flat("docs", "contaminant_lists.md")


def test_testing_md_records_the_final_release_matrix():
    t = _flat("docs", "testing.md")
    assert "## Release commit: final test matrix" in _read("docs", "testing.md")
    assert "TO BE FILLED" not in t and "placeholders, not results" not in t
    assert re.search(r"commit `[0-9a-f]{40}`", t)
    for env in ("py3.10 plain", "py3.10 locked", "py3.12 plain", "py3.12 locked"):
        assert f"| {env} |" in t, env
    assert "were not repeated" not in t and "was not repeated" not in t


def test_configuration_doc_lists_the_full_header_role_patterns():
    from bactrace.config import default_config
    t = _read("docs", "configuration.md")
    block = re.search(r'```json\n("header_role_rules": \[.*?\])\n```', t, re.S).group(1)
    assert json.loads("{" + block + "}")["header_role_rules"] == default_config()["reference"]["header_role_rules"]


def test_changelog_does_not_name_the_removed_ro_crate_draft_as_a_version_location():
    t = _flat("CHANGELOG.md")
    assert "`CITATION.cff` and the RO-Crate draft." not in t and "and the RO-Crate draft. In" not in t
    assert "was later removed from the release tree" in t


def test_precursor_identity_notation_charge_and_effects_are_documented():
    fmt, val, log = _flat("docs", "input_formats.md"), _flat("docs", "validation.md"), _flat("CHANGELOG.md")
    for t in (fmt, log):
        assert "`_AAAAM[Oxidation (M)]AAK_.2`" in t and "`AAAAM(UniMod:35)AAK2`" in t
    assert "`?`" in fmt and "`?`" in log and "`?`" in val
    for t in (val, log):
        assert "blank on some rows" in t and "without a charge" in t
    assert "Results change only for reports" not in val and "Results change only for reports" not in log
