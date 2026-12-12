"""Regression tests added by the independent RC2 implementation verification.

Each test reproduces one defect found with small synthetic inputs; it failed before the corresponding fix."""
import json

import pandas as pd

from conftest import DIANN_HEADER, diann_row, run_cli, write

HUMAN = ">sp|H1|H1_HUMAN OS=Homo sapiens OX=9606\nMKGLYPAVDPLDSTSRKAAK\n"
BACT = ">B1 OS=Ralstonia pickettii OX=329\nMKAAAAAAAKCCCCCCCRDDDDDDDK\n>B2 OS=Variovorax paradoxus\nMKEEEEEEEKFFFFFFFR\n"


def _fastas(tmp_path, bact=BACT, human=HUMAN):
    h = write(tmp_path / "h.fasta", human)
    b = write(tmp_path / "b.fasta", bact)
    return ["--fasta", f"human:{h}", "--fasta", f"bacterial:discovery:{b}"]


def _tsv(path):
    return pd.read_csv(path, sep="\t")


# ------------------------------------------------------------------ empty peptide sequences are not evidence
def test_empty_peptide_is_not_supporting_evidence(tmp_path):
    """A precursor row without a peptide sequence (empty Stripped.Sequence) must not count as a supporting peptide;
    validation warns about such rows."""
    rows = [diann_row("r1", "B1", "B1", "AAAAAAAK"), diann_row("r1", "B1", "B1", ""), diann_row("r1", "B2", "B2", "")]
    p = write(tmp_path / "r.tsv", DIANN_HEADER + "".join(rows))
    out = tmp_path / "o"
    assert run_cli(["run", "--report", p, *_fastas(tmp_path), "--out", out]) == 0
    G = _tsv(out / "tables" / "protein_group_evidence.tsv").set_index("protein_group")
    assert G.loc["B1", "n_supporting_peptides"] == 1 and G.loc["B1", "n_peptides"] == 1
    assert G.loc["B1", "evidence_class"] == "single_specific_peptide"
    assert G.loc["B2", "n_supporting_peptides"] == 0 and G.loc["B2", "evidence_class"] == "no_specific_peptide"
    P = pd.read_csv(out / "tables" / "peptide_to_group.tsv", sep="\t", keep_default_na=False)
    assert "" not in set(P.peptide)
    v = json.load(open(out / "validation.json"))
    assert any("without a peptide sequence" in w for w in v["warnings"])


def test_pivot_report_has_no_peptide_supported_groups(tmp_path):
    """A Spectronaut protein-group pivot report carries no peptide evidence: no group may be called peptide-supported."""
    p = write(tmp_path / "pivot.tsv", "PG.ProteinAccessions\t[1] S1.PG.Quantity\t[2] S2.PG.Quantity\nB1\t100\t0\nH1\t900\t800\n")
    out = tmp_path / "o"
    assert run_cli(["run", "--report", p, *_fastas(tmp_path), "--out", out]) == 0
    G = _tsv(out / "tables" / "protein_group_evidence.tsv").set_index("protein_group")
    assert G.loc["B1", "n_supporting_peptides"] == 0 and G.loc["B1", "evidence_class"] == "no_specific_peptide"


# ------------------------------------------------------------------ complete bacterial hit lists
def test_genus_lookup_not_truncated_by_hit_cap(tmp_path, cfg):
    """A peptide present in more than 1000 bacterial records must still report every genus containing it; the
    exact-match hit cap made a two-genus peptide look genus-specific when the first 1000 records shared one genus."""
    from bactrace.refdb import load_reference
    from bactrace.specificity import SpecificityAnnotator
    recs = "".join(f">A{i} OS=Alphagenus strain{i}\nMKSHAREDPEPTK{'W' * (i % 7)}R\n" for i in range(1001))
    b = write(tmp_path / "b.fasta", recs + ">BZ OS=Betagenus z\nMKSHAREDPEPTKR\n")
    h = write(tmp_path / "h.fasta", HUMAN)
    db = load_reference([f"human:{h}", f"bacterial:{b}"], cfg)
    A = SpecificityAnnotator(db, cfg).annotate(["SHAREDPEPTK"]).set_index("peptide")
    assert A.loc["SHAREDPEPTK", "n_bacterial_records"] == 1002
    assert A.loc["SHAREDPEPTK", "bacterial_genera"] == "Alphagenus|Betagenus"
    assert A.loc["SHAREDPEPTK", "specificity_class"] == "bacterial_multi_genus"


# ------------------------------------------------------------------ genus specificity needs known genera
def test_placeholder_organism_names_have_no_genus():
    from bactrace.fasta import genus_of, species_of
    assert genus_of("uncultured bacterium") == "" and species_of("uncultured bacterium") == ""
    assert genus_of("Lachnospiraceae bacterium") == ""
    assert genus_of("Clostridiales bacterium") == ""
    assert genus_of("Firmicutes bacterium") == ""
    assert genus_of("bacterium") == ""
    assert genus_of("Ralstonia pickettii") == "Ralstonia" and species_of("Ralstonia pickettii") == "Ralstonia pickettii"
    assert genus_of("Candidatus Saccharibacteria bacterium") == ""
    assert genus_of("Candidatus Pelagibacter ubique") == "Pelagibacter"


def test_peptide_in_record_without_genus_is_not_genus_specific(tmp_path):
    """'Genus-specific' means every bacterial record containing the peptide belongs to one genus. A peptide that also
    occurs in a record without genus information (no OS=, or a placeholder such as 'uncultured bacterium') cannot be
    called genus-specific and must not make a group genus-resolved."""
    b = (">B1 OS=Ralstonia pickettii\nMKSHAREDAAAKRALSONLYKR\n>BX unannotated_record\nMKSHAREDAAAKQQR\n"
         ">B9 OS=uncultured bacterium\nMKUNCULTPEPKAAR\n")
    rows = [diann_row("r1", "B1", "B1", "SHAREDAAAK"), diann_row("r1", "B1", "B1", "RALSONLYK"),
            diann_row("r1", "B9", "B9", "UNCULTPEPK")]
    p = write(tmp_path / "r.tsv", DIANN_HEADER + "".join(rows))
    out = tmp_path / "o"
    assert run_cli(["run", "--report", p, *_fastas(tmp_path, bact=b), "--out", out]) == 0
    A = _tsv(out / "tables" / "peptide_specificity.tsv").set_index("peptide")
    assert A.loc["SHAREDAAAK", "specificity_class"] == "bacterial_genus_unknown"
    assert A.loc["SHAREDAAAK", "n_bacterial_records_without_genus"] == 1
    assert A.loc["RALSONLYK", "specificity_class"] == "bacterial_single_genus"
    assert A.loc["UNCULTPEPK", "specificity_class"] == "bacterial_genus_unknown"   # 'uncultured' is not a genus
    G = _tsv(out / "tables" / "protein_group_evidence.tsv").set_index("protein_group")
    assert G.loc["B1", "n_genus_specific_supporting_peptides"] == 1
    assert G.loc["B1", "evidence_class"] == "multi_peptide_taxonomically_ambiguous"   # was multi_peptide_genus_resolved
    assert pd.isna(G.loc["B9", "genera"]) and G.loc["B9", "taxonomic_level"] == "unmapped"


# ------------------------------------------------------------------ distinct peptide counting under I/L equivalence
def test_il_variants_count_once_as_supporting_evidence(tmp_path):
    """With specificity.il_equivalent (default) I and L are indistinguishable; RALSIPEPK and RALSLPEPK are one piece
    of peptide evidence, not two. Charge states of one peptide are counted once."""
    b = ">B1 OS=Ralstonia a\nMKRALSIPEPKAAK\n>B2 OS=Ralstonia a\nMKRALSLPEPKAAK\n"
    rows = [diann_row("r1", "B1;B2", "B1", "RALSIPEPK"), diann_row("r1", "B1;B2", "B2", "RALSLPEPK"),
            diann_row("r1", "B1;B2", "B1", "RALSIPEPK", charge=3)]
    p = write(tmp_path / "r.tsv", DIANN_HEADER + "".join(rows))
    out = tmp_path / "o"
    assert run_cli(["run", "--report", p, *_fastas(tmp_path, bact=b), "--out", out]) == 0
    G = _tsv(out / "tables" / "protein_group_evidence.tsv").set_index("protein_group")
    assert G.loc["B1;B2", "n_supporting_peptides"] == 1
    assert G.loc["B1;B2", "n_genus_specific_supporting_peptides"] == 1
    assert G.loc["B1;B2", "evidence_class"] == "single_specific_peptide"


# ------------------------------------------------------------------ experiment-wide versus within-run support
def test_experiment_wide_support_distinguished_from_within_run(tmp_path):
    """Multi-peptide classes pool peptides over all runs. A group whose two peptides were never seen in the same run
    must be distinguishable from one with both peptides in one run (n_supporting_peptides_max_single_run), and the
    report must say that the support is pooled across runs."""
    b = ">B1 OS=Ralstonia a\nMKRALSONEPEPKRALSTWOPEPKAAK\n>B2 OS=Ralstonia a\nMKRALSTHREEKRALSFOURKAAK\n"
    rows = [diann_row("run1", "B1", "B1", "RALSONEPEPK"), diann_row("run2", "B1", "B1", "RALSTWOPEPK"),
            diann_row("run1", "B2", "B2", "RALSTHREEK"), diann_row("run1", "B2", "B2", "RALSFOURK")]
    p = write(tmp_path / "r.tsv", DIANN_HEADER + "".join(rows))
    out = tmp_path / "o"
    assert run_cli(["run", "--report", p, *_fastas(tmp_path, bact=b), "--out", out]) == 0
    G = _tsv(out / "tables" / "protein_group_evidence.tsv").set_index("protein_group")
    assert G.loc["B1", "n_supporting_peptides"] == 2 and G.loc["B1", "n_supporting_peptides_max_single_run"] == 1
    assert G.loc["B2", "n_supporting_peptides"] == 2 and G.loc["B2", "n_supporting_peptides_max_single_run"] == 2
    md = open(out / "report.md").read()
    assert "pooled across all runs" in md and "n_supporting_peptides_max_single_run" in md


# ------------------------------------------------------------------ duplicated precursor rows
def test_duplicated_precursor_rows_do_not_inflate_signal(tmp_path):
    """Repeated rows of one precursor in one run (exact duplicates, or one row per fragment ion in a Spectronaut
    export) must not multiply its quantity in the signal fraction; validation warns about them."""
    base = [diann_row("r1", "B1", "B1", "AAAAAAAK", quant=100.0), diann_row("r1", "H1", "H1", "GLYPAVDPLDSTSR", quant=300.0)]
    p = write(tmp_path / "dup.tsv", DIANN_HEADER + "".join(base + [base[0], base[0]]))
    out = tmp_path / "o"
    assert run_cli(["run", "--report", p, *_fastas(tmp_path), "--out", out]) == 0
    q = _tsv(out / "tables" / "run_qc.tsv")
    assert q.bacterial_signal_fraction.iloc[0] == 0.25          # 100 / (100 + 300), not 300 / 600
    s = json.load(open(out / "summary.json"))
    assert s["filters"]["duplicate_precursor_rows_removed"] == 2
    v = json.load(open(out / "validation.json"))
    assert any("duplicated precursor row" in w for w in v["warnings"])
    # Spectronaut long export with one row per fragment ion
    hdr = "R.FileName\tPG.ProteinAccessions\tPEP.StrippedSequence\tEG.PrecursorId\tEG.Qvalue\tPG.QValue (Run-Wise)\tEG.TotalQuantity (Settings)\tF.FrgIon\n"
    rows = "".join(f"S1\tB1\tAAAAAAAK\t_AAAAAAAK_.2\t0.001\t0.001\t100\t{f}\n" for f in ("y3", "y4", "y5"))
    rows += "S1\tH1\tGLYPAVDPLDSTSR\t_GLYPAVDPLDSTSR_.2\t0.001\t0.001\t300\ty3\n"
    p2 = write(tmp_path / "sn.tsv", hdr + rows)
    out2 = tmp_path / "o2"
    assert run_cli(["run", "--report", p2, *_fastas(tmp_path), "--out", out2]) == 0
    assert _tsv(out2 / "tables" / "run_qc.tsv").bacterial_signal_fraction.iloc[0] == 0.25


# ------------------------------------------------------------------ malformed inputs fail cleanly
import pytest  # noqa: E402


@pytest.mark.parametrize("name,cfg,code", [
    ("q_as_string", {"filters": {"q_precursor_max": "0.01"}}, 2),
    ("section_null", {"entrapment": None}, 2),
    ("top_level_list", [], 2),
    ("int_as_text", {"specificity": {"min_supporting_peptides_multi": "two"}}, 2),
    ("section_as_number", {"filters": 3}, 2),
    ("q_as_bool", {"filters": {"q_pg_run_max": True}}, 2),
])
def test_mistyped_config_values_exit_2_without_traceback(tmp_path, capsys, name, cfg, code):
    p = write(tmp_path / "r.tsv", DIANN_HEADER + diann_row("r1", "B1", "B1", "AAAAAAAK"))
    c = write(tmp_path / f"{name}.json", json.dumps(cfg))
    assert run_cli(["run", "--report", p, *_fastas(tmp_path), "--config", c, "--out", tmp_path / "o"]) == code
    err = capsys.readouterr().err
    assert "Traceback" not in err and err.strip().splitlines()[-1].startswith("ERROR:")


def test_config_error_messages_not_rewrapped(tmp_path):
    """ConfigError messages from validate_config reach the user unchanged (not wrapped as a type error)."""
    from bactrace.config import load_config
    from bactrace.errors import ConfigError
    p = write(tmp_path / "c.json", json.dumps({"config_version": 1}))
    with pytest.raises(ConfigError) as e:
        load_config(p)
    assert str(e.value) == "configuration version 2 required; remove historical estimator settings"


def test_malformed_report_and_metadata_fail_cleanly(tmp_path, capsys):
    """A comma-separated report and an empty (0-byte) metadata file must give an ERROR message, not a traceback."""
    good = write(tmp_path / "r.tsv", DIANN_HEADER + diann_row("r1", "B1", "B1", "AAAAAAAK"))
    csv = write(tmp_path / "r.csv", DIANN_HEADER.replace("\t", ",") + diann_row("r1", "B1", "B1", "AAAAAAAK").replace("\t", ","))
    assert run_cli(["run", "--report", csv, *_fastas(tmp_path), "--out", tmp_path / "o1"]) == 1
    v = json.load(open(tmp_path / "o1" / "validation.json"))
    assert any("tab-separated" in e for e in v["errors"])
    empty = write(tmp_path / "empty meta.tsv", "")
    assert run_cli(["run", "--report", good, *_fastas(tmp_path), "--metadata", empty, "--out", tmp_path / "o2"]) == 1
    assert run_cli(["validate", "--metadata", empty]) == 1
    err = capsys.readouterr().err
    assert "Traceback" not in err


# ------------------------------------------------------------------ removed statistical outputs stay removed
def test_no_entrapment_bound_or_fdp_helpers_in_package():
    """RC2 removed scaled FDP estimates, confidence bounds and adaptive thresholds. No public function of the package
    may still provide them (the Poisson upper-bound helper used for zero-entrapment bounds was a leftover)."""
    import importlib
    import inspect
    bad = []
    for m in ("cli", "config", "entrapment", "contamination", "fasta", "metadata", "pipeline", "refdb", "reporting",
              "reports", "specificity", "stats", "validate"):
        mod = importlib.import_module(f"bactrace.{m}")
        for name, obj in vars(mod).items():
            if callable(obj) and getattr(obj, "__module__", "") == mod.__name__ and not name.startswith("_"):
                low = name.lower()
                if any(t in low for t in ("upper", "lower_bound", "fdp", "adaptive", "calibrat", "scaled")):
                    bad.append(f"{m}.{name}")
                doc = (inspect.getdoc(obj) or "").lower()
                if "upper confidence bound" in doc:
                    bad.append(f"{m}.{name} (docstring)")
    assert bad == []


# ------------------------------------------------------------------ user-facing wording
def test_user_facing_wording_no_overclaims():
    """Metadata and examples must not suggest FDP estimation or universal peptide uniqueness, and the historical RC1
    demo record must not read as output of the current software."""
    import os
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    rd = lambda *p: open(os.path.join(root, *p), encoding="utf-8").read()  # noqa: E731
    for f in ("pyproject.toml", "CITATION.cff"):
        assert "false discovery proportion" not in rd(f).lower(), f
    assert "unique peptide" not in rd("examples", "synthetic", "README.md").lower()
    doc = json.loads(rd("examples", "public_demo_pxd055981", "expected_summary.json"))["_doc"]
    assert doc.lower().startswith("historical") and "BacTrace" in doc and "predecessor" in doc


# ------------------------------------------------------------------ committed checksums verify the committed files
def test_expected_output_sha256sums_match_committed_files():
    import hashlib
    import os
    d = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "examples", "synthetic", "expected_output")
    lines = [x for x in open(os.path.join(d, "SHA256SUMS")).read().splitlines() if x.strip()]
    listed = {}
    for x in lines:
        h, rel = x.split("  ", 1)
        listed[rel] = h
    present = {os.path.relpath(os.path.join(r, f), d) for r, _, fs in os.walk(d) for f in fs} - {"SHA256SUMS"}
    assert set(listed) == present
    bad = [rel for rel, h in listed.items() if hashlib.sha256(open(os.path.join(d, rel), "rb").read()).hexdigest() != h]
    assert bad == []


# ------------------------------------------------------------------ MISSING versus MEASURED acquisitions
def test_measured_run_without_passing_rows_is_not_missing(tmp_path):
    """A run that is present in the report but whose rows all fail the q filters was acquired: it must be MEASURED
    (zero identifications after filtering), not MISSING_ACQUISITION. Only metadata runs absent from the report are
    missing; blank denominators count measured blanks only."""
    rows = [diann_row("S1", "B1", "B1", "AAAAAAAK"), diann_row("S1", "H1", "H1", "GLYPAVDPLDSTSR", quant=900.0),
            diann_row("S2_ALLFAIL", "B1", "B1", "AAAAAAAK", q=0.5), diann_row("S2_ALLFAIL", "H1", "H1", "GLYPAVDPLDSTSR", q=0.5),
            diann_row("BLANK1", "B1", "B1", "AAAAAAAK", quant=10.0),
            diann_row("BLANK_EMPTY", "H1", "H1", "GLYPAVDPLDSTSR", q=0.9)]
    p = write(tmp_path / "r.tsv", DIANN_HEADER + "".join(rows))
    m = write(tmp_path / "m.tsv", "run\tis_blank\nS1\t0\nS2_ALLFAIL\t0\nBLANK1\t1\nBLANK_EMPTY\t1\nS9_NEVER\t0\nBLANK_NEVER\t1\n")
    out = tmp_path / "o"
    assert run_cli(["run", "--report", p, *_fastas(tmp_path), "--metadata", m, "--out", out]) == 0
    q = _tsv(out / "tables" / "run_qc.tsv").set_index("run")
    assert q.loc["S2_ALLFAIL", "acquisition_state"] == "MEASURED"
    assert q.loc["BLANK_EMPTY", "acquisition_state"] == "MEASURED"
    assert q.loc["S2_ALLFAIL", "n_precursors"] == 0 and q.loc["S2_ALLFAIL", "bacterial_quantity"] == 0
    assert bool(q.loc["S2_ALLFAIL", "zero_bacterial_signal"])
    assert q.loc["S9_NEVER", "acquisition_state"] == "MISSING_ACQUISITION"
    assert q.loc["BLANK_NEVER", "acquisition_state"] == "MISSING_ACQUISITION"
    assert pd.isna(q.loc["S9_NEVER", "bacterial_quantity"])
    s = json.load(open(out / "summary.json"))
    assert s["qc"]["n_missing_acquisitions"] == 2 and s["qc"]["n_measured_runs"] == 4
    bl = _tsv(out / "tables" / "blank_comparison.tsv").set_index("protein_group")
    assert bl.loc["B1", "n_blank_runs"] == 2          # BLANK1 and BLANK_EMPTY; never-acquired blank excluded


# ------------------------------------------------------------------ signal level for reports without precursor quantities
def test_pivot_report_signal_uses_protein_group_quantities(tmp_path):
    """A protein-group pivot report has no precursor quantities. With the default precursor signal level every run was
    reported with total quantity 0 and zero_bacterial_signal=True although bacterial protein-group quantity was present.
    The protein-group quantities must be used (with a note), and blank quantities must be taken once per group and run."""
    p = write(tmp_path / "pivot.tsv", "PG.ProteinAccessions\t[1] S1.PG.Quantity\t[2] S2.PG.Quantity\t[3] BL.PG.Quantity\n"
                                      "B1\t100\t0\t5\nH1\t900\t800\t50\n")
    m = write(tmp_path / "m.tsv", "run\tis_blank\nS1\t0\nS2\t0\nBL\t1\n")
    out = tmp_path / "o"
    assert run_cli(["run", "--report", p, *_fastas(tmp_path), "--metadata", m, "--out", out]) == 0
    q = _tsv(out / "tables" / "run_qc.tsv").set_index("run")
    assert q.loc["S1", "total_quantity"] == 1000 and q.loc["S1", "bacterial_quantity"] == 100
    assert abs(q.loc["S1", "bacterial_signal_fraction"] - 0.1) < 1e-12 and not bool(q.loc["S1", "zero_bacterial_signal"])
    assert q.loc["S2", "total_quantity"] == 800 and bool(q.loc["S2", "zero_bacterial_signal"])
    s = json.load(open(out / "summary.json"))
    assert s["qc"]["n_zero_bacterial_signal_runs"] == 1
    assert any("protein-group quantities" in n for n in s["notes"])
    bl = _tsv(out / "tables" / "blank_comparison.tsv").set_index("protein_group")
    assert bl.loc["B1", "max_blank_quantity"] == 5 and bl.loc["B1", "median_sample_quantity"] == 100


# ------------------------------------------------------------------ non-numeric q-values / quantities are reported
def test_non_numeric_q_and_quantity_values_are_reported(tmp_path):
    """Text in a numeric column was silently read as NaN (the row then fails the q filter or drops out of the signal
    sums). Validation must warn; recognised missing-value tokens (empty, NaN, Filtered) must not trigger the warning."""
    rows = [diann_row("r1", "B1", "B1", "AAAAAAAK", q="0.001"), diann_row("r1", "B2", "B2", "EEEEEEEK", q="n/a"),
            diann_row("r1", "H1", "H1", "GLYPAVDPLDSTSR", quant="high")]
    p = write(tmp_path / "r.tsv", DIANN_HEADER + "".join(rows))
    out = tmp_path / "o"
    assert run_cli(["validate", "--report", p, *_fastas(tmp_path), "--out", out]) == 0
    v = json.load(open(out / "validation.json"))
    assert v["status"] == "PASS_WITH_WARNINGS"
    w = [x for x in v["warnings"] if "non-numeric" in x]
    assert any("q_precursor" in x for x in w) and any("precursor_quantity" in x for x in w)
    clean = [diann_row("r1", "B1", "B1", "AAAAAAAK", quant="NaN"), diann_row("r1", "B2", "B2", "EEEEEEEK", quant="Filtered"),
             diann_row("r1", "H1", "H1", "GLYPAVDPLDSTSR", quant="")]
    p2 = write(tmp_path / "r2.tsv", DIANN_HEADER + "".join(clean))
    out2 = tmp_path / "o2"
    assert run_cli(["validate", "--report", p2, *_fastas(tmp_path), "--out", out2]) == 0
    v2 = json.load(open(out2 / "validation.json"))
    assert not any("non-numeric" in x for x in v2["warnings"])


# ------------------------------------------------------------------ packaged data readable from a zip (wheel on sys.path)
def test_contaminant_lists_load_when_package_is_imported_from_zip(tmp_path):
    """importlib.resources returns zipfile.Path objects for a zipped package (wheel or zipapp on sys.path); they are not
    orderable, and sorting them raised TypeError, so every run failed. The packaged lists must load from a zip."""
    import os
    import subprocess
    import sys
    import zipfile
    src = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src")
    zp = tmp_path / "bactrace_pkg.zip"
    with zipfile.ZipFile(zp, "w") as z:
        for root, dirs, files in os.walk(os.path.join(src, "bactrace")):
            dirs[:] = [d for d in dirs if d != "__pycache__"]
            for f in files:
                full = os.path.join(root, f)
                z.write(full, os.path.relpath(full, src))
    code = ("import sys; sys.path.insert(0, sys.argv[1]); import bactrace; assert bactrace.__file__.startswith(sys.argv[1]); "
            "from bactrace.contamination import available_lists, flagger_from_config; from bactrace.config import load_config; "
            "print(sorted(available_lists())); flagger_from_config(load_config())")
    r = subprocess.run([sys.executable, "-I", "-c", code, str(zp)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert "salter2014_table1_v2" in r.stdout
