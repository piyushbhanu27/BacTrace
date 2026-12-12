"""Precursor identity, duplicate rows and repeated protein assignments (1.0.0 precursor-identity fix).

Reports without a native precursor-identifier column used stripped sequence + charge as the precursor identity, so the
duplicate-row removal deleted distinct MODIFIED precursors sharing a stripped sequence and charge. Every test function here
failed on the code before the fix (release-1.0.0 head 667f815); within test_e, the cases with a native precursor-id
column (DIA-NN Precursor.Id, Spectronaut EG.PrecursorId / FG.Id) are controls that passed before as well."""
import argparse
import json

import pandas as pd
import pytest

from conftest import run_cli, write

HUMAN = ">sp|H1|H1_HUMAN OS=Homo sapiens OX=9606\nMKGLYPAVDPLDSTSRKAAK\n"
BACT = ">B1 OS=Ralstonia pickettii OX=329\nMKAAAAMAAKCCCCCCCRDDDDDDDK\n>B2 OS=Variovorax paradoxus\nMKEEEEEEEKFFFFFFFR\n"
OX = "_AAAAM[Oxidation (M)]AAK_"     # two distinct modified precursors of AAAAMAAK at charge 2
UN = "_AAAAMAAK_"
SN_BASE = ["R.FileName", "PG.ProteinAccessions", "PEP.StrippedSequence", "FG.Charge", "EG.Qvalue",
           "PG.QValue (Run-Wise)", "EG.TotalQuantity (Settings)"]


def _fastas(tmp_path):
    h = write(tmp_path / "h.fasta", HUMAN)
    b = write(tmp_path / "b.fasta", BACT)
    return ["--fasta", f"human:{h}", "--fasta", f"bacterial:discovery:{b}"]


def _table(path, cols, rows):
    return write(path, "\t".join(cols) + "\n" + "".join("\t".join(str(x) for x in r) + "\n" for r in rows))


def _sn(path, rows, extra=("EG.ModifiedSequence",)):
    """Spectronaut long report; each row: (run, protein group, stripped, charge, quantity, *extra values)."""
    return _table(path, SN_BASE + list(extra),
                  [[r[0], r[1], r[2], r[3], "0.001", "0.001", r[4], *r[5:]] for r in rows])


def _read(path, fmt="auto"):
    from bactrace.reports import read_report
    return read_report(str(path), fmt)


def _validate(path):
    from bactrace.config import default_config
    from bactrace.validate import validate
    return validate(argparse.Namespace(report=str(path), format="auto", fasta=[], metadata=None), default_config())


def _filter(df):
    from bactrace.config import default_config
    from bactrace.entrapment import apply_filters
    return apply_filters(df, default_config())


def _run_qc(tmp_path, report):
    out = tmp_path / "o"
    assert run_cli(["run", "--report", report, *_fastas(tmp_path), "--out", out]) == 0
    return (pd.read_csv(out / "tables" / "run_qc.tsv", sep="\t").iloc[0], json.load(open(out / "summary.json")),
            json.load(open(out / "validation.json")))


HUMAN_ROW = ("S1", "H1", "GLYPAVDPLDSTSR", 2, 300, "_GLYPAVDPLDSTSR_")


# ------------------------------------------------------------------ (a) distinct modified precursors are kept
def test_a_modified_variants_with_same_stripped_sequence_and_charge_are_distinct(tmp_path):
    """No precursor-id column: two differently modified precursors of one stripped sequence at one charge in one run
    are two precursors: both are counted, both quantities are summed, apply_filters keeps both and validation does
    not call them duplicates."""
    p = _sn(tmp_path / "r.tsv", [("S1", "B1", "AAAAMAAK", 2, 100, OX), ("S1", "B1", "AAAAMAAK", 2, 200, UN), HUMAN_ROW])
    df, _ = _read(p)
    assert df.precursor_id.tolist()[:2] == [OX + ".2", UN + ".2"]     # Spectronaut native notation (see test_g)
    rows, rec = _filter(df)
    assert len(rows) == 3 and "duplicate_precursor_rows_removed" not in rec
    v = _validate(p)
    assert not any("duplicated precursor row" in w for w in v["warnings"]) and v["status"] == "PASS"
    q, s, val = _run_qc(tmp_path, p)
    assert q.n_bacterial_precursors == 2 and q.n_precursors == 3
    assert q.bacterial_quantity == 300 and q.total_quantity == 600 and q.bacterial_signal_fraction == 0.5
    assert "duplicate_precursor_rows_removed" not in s["filters"]
    assert not any("duplicated precursor row" in w for w in val["warnings"])


# ------------------------------------------------------------------ (b) genuine duplicates removed once
def test_b_genuine_duplicate_rows_are_removed_once_and_do_not_inflate_signal(tmp_path):
    """One row per fragment ion (same run, precursor, protein assignment and quantity) is one precursor measurement:
    the two extra rows are removed and counted; the distinct modified variant next to it stays."""
    frag = [("S1", "B1", "AAAAMAAK", 2, 100, OX, f) for f in ("y3", "y4", "y5")]
    p = _sn(tmp_path / "r.tsv", frag + [("S1", "B1", "AAAAMAAK", 2, 200, UN, "y3"), HUMAN_ROW + ("y3",)],
            extra=("EG.ModifiedSequence", "F.FrgIon"))
    rows, rec = _filter(_read(p)[0])
    assert len(rows) == 3 and rec["duplicate_precursor_rows_removed"] == 2
    assert any("2 duplicated precursor row" in w for w in _validate(p)["warnings"])
    q, s, _ = _run_qc(tmp_path, p)
    assert s["filters"]["duplicate_precursor_rows_removed"] == 2
    assert q.bacterial_quantity == 300 and q.total_quantity == 600      # 100 once (not 300) + 200; human 300


# ------------------------------------------------------------------ (c) no modification information
def test_c_missing_modification_field_falls_back_to_stripped_sequence_with_note(tmp_path):
    """Without a native id and without a modified sequence (column absent, or empty for a row) the identity is
    stripped sequence + charge, and a note / validation warning says that modified variants cannot be distinguished."""
    p = _sn(tmp_path / "nomod.tsv", [("S1", "B1", "AAAAMAAK", 2, 100), ("S1", "B1", "CCCCCCCR", 3, 50)], extra=())
    df, notes = _read(p)
    assert df.precursor_id.tolist() == ["AAAAMAAK2", "CCCCCCCR3"]
    assert any("2 row(s) is stripped sequence + charge" in n and "cannot distinguish modified" in n for n in notes)
    v = _validate(p)
    assert any("cannot distinguish modified" in w for w in v["warnings"]) and v["status"] == "PASS_WITH_WARNINGS"
    # modified-sequence column present but empty for one row: only that row falls back
    p2 = _sn(tmp_path / "partial.tsv", [("S1", "B1", "AAAAMAAK", 2, 100, OX), ("S1", "B1", "CCCCCCCR", 3, 50, "")])
    df2, notes2 = _read(p2)
    assert df2.precursor_id.tolist() == [OX + ".2", "CCCCCCCR3"]
    assert any(n.startswith("precursor identity of 1 row(s) is stripped sequence + charge") for n in notes2)
    assert any(n.startswith("precursor identity of 1 row(s) is modified sequence + charge") for n in notes2)


# ------------------------------------------------------------------ (d) native precursor id, per-row fallback
def test_d_native_precursor_id_is_used_and_blank_values_fall_back_per_row(tmp_path):
    p = _sn(tmp_path / "sn.tsv", [("S1", "B1", "AAAAMAAK", 2, 100, OX, OX + ".2", "fg-a"),
                                  ("S1", "B1", "AAAAMAAK", 2, 200, UN, "", "fg-b"),
                                  ("S1", "B1", "CCCCCCCR", 2, 50, "_CCCCCCCR_", "", ""),
                                  ("S1", "B1", "DDDDDDDK", 2, 50, "", "", "")],
            extra=("EG.ModifiedSequence", "EG.PrecursorId", "FG.Id"))
    df, notes = _read(p)
    # EG.PrecursorId; blank -> FG.Id; both blank -> modified sequence + "." + charge; nothing -> stripped + charge
    assert df.precursor_id.tolist() == [OX + ".2", "fg-b", "_CCCCCCCR_.2", "DDDDDDDK2"]
    assert len(_filter(df)[0]) == 4
    # DIA-NN: Precursor.Id used; a missing value falls back to Modified.Sequence + charge
    cols = ["Run", "Protein.Group", "Protein.Ids", "Stripped.Sequence", "Modified.Sequence", "Precursor.Charge",
            "Precursor.Id", "Q.Value", "Precursor.Quantity"]
    d = _table(tmp_path / "dn.tsv", cols, [["S1", "B1", "B1", "AAAAMAAK", "AAAAM(UniMod:35)AAK", 2, "AAAAM(UniMod:35)AAK2", 0.001, 100],
                                          ["S1", "B1", "B1", "AAAAMAAK", "AAAAMAAK", 2, "", 0.001, 200]])
    dd, _ = _read(d)
    assert dd.precursor_id.tolist() == ["AAAAM(UniMod:35)AAK2", "AAAAMAAK2"]
    assert not dd.precursor_id.isna().any()


# ------------------------------------------------------------------ (e) both supported formats
DIANN_COLS = ["Run", "Protein.Group", "Protein.Ids", "Stripped.Sequence", "Modified.Sequence", "Precursor.Charge",
              "Precursor.Id", "Q.Value", "Precursor.Quantity"]


@pytest.mark.parametrize("case", ["diann_precursor_id", "diann_modified_only", "sn_EG.PrecursorId", "sn_FG.Id",
                                  "sn_EG.ModifiedSequence", "sn_EG.ModifiedPeptide"])
def test_e_two_modified_variants_are_two_precursors_in_every_supported_format(tmp_path, case):
    p = tmp_path / "r.tsv"
    if case.startswith("diann"):
        mods = ["AAAAM(UniMod:35)AAK", "AAAAMAAK"]
        cols = DIANN_COLS if case == "diann_precursor_id" else [c for c in DIANN_COLS if c != "Precursor.Id"]
        rows = [["S1", "B1", "B1", "AAAAMAAK", m, 2] + ([m + "2"] if "Precursor.Id" in cols else []) + [0.001, q]
                for m, q in zip(mods, (100, 200))]
        _table(p, cols, rows)
        fmt = "diann"
    else:
        col = case[3:]
        ids = {"EG.PrecursorId": [OX + ".2", UN + ".2"], "FG.Id": [OX + ".2", UN + ".2"],
               "EG.ModifiedSequence": [OX, UN], "EG.ModifiedPeptide": [OX, UN]}[col]
        _sn(p, [("S1", "B1", "AAAAMAAK", 2, 100, ids[0]), ("S1", "B1", "AAAAMAAK", 2, 200, ids[1])], extra=(col,))
        fmt = "spectronaut"
    df, _ = _read(p, fmt)
    assert df.precursor_id.nunique() == 2 and df.peptide.tolist() == ["AAAAMAAK", "AAAAMAAK"]
    rows, rec = _filter(df)
    assert len(rows) == 2 and "duplicate_precursor_rows_removed" not in rec
    assert not any("duplicated precursor row" in w for w in _validate(p)["warnings"])


# ------------------------------------------------------------------ (f) repeated protein assignments
def test_f_precursor_assigned_to_two_protein_groups_counts_once_in_run_total(tmp_path):
    """One precursor in one run reported under two protein groups (two rows): both assignments are kept for
    assignment-based counting, but its quantity enters the run total and the bacterial sum once."""
    pid = ("EG.PrecursorId",)
    p = _sn(tmp_path / "two_bact.tsv", [("S1", "B1", "AAAAMAAK", 2, 100, UN + ".2"),
                                       ("S1", "B2", "AAAAMAAK", 2, 100, UN + ".2"),
                                       ("S1", "H1", "GLYPAVDPLDSTSR", 2, 300, "_GLYPAVDPLDSTSR_.2")], extra=pid)
    q, s, _ = _run_qc(tmp_path, p)
    assert "duplicate_precursor_rows_removed" not in s["filters"] and s["filters"]["rows_out"] == 3
    assert q.total_quantity == 400 and q.bacterial_quantity == 100 and q.bacterial_signal_fraction == 0.25
    assert q.n_bacterial_groups == 2 and q.n_bacterial_precursors == 1
    G = pd.read_csv(tmp_path / "o" / "tables" / "protein_group_evidence.tsv", sep="\t").set_index("protein_group")
    assert G.loc["B1", "n_shared_peptides"] == 1 and G.loc["B2", "n_shared_peptides"] == 1
    # bacterial + human assignment: once in the total; counted as bacterial signal through its bacterial-only row
    p2 = _sn(tmp_path / "bact_human.tsv", [("S1", "B1", "AAAAMAAK", 2, 100, UN + ".2"),
                                          ("S1", "H1", "AAAAMAAK", 2, 100, UN + ".2"),
                                          ("S1", "H1", "GLYPAVDPLDSTSR", 2, 300, "_GLYPAVDPLDSTSR_.2")], extra=pid)
    out2 = tmp_path / "o2"
    assert run_cli(["run", "--report", p2, *_fastas(tmp_path), "--out", out2]) == 0
    q2 = pd.read_csv(out2 / "tables" / "run_qc.tsv", sep="\t").iloc[0]
    assert q2.total_quantity == 400 and q2.bacterial_quantity == 100 and q2.bacterial_signal_fraction == 0.25


def test_f_cross_engine_quantity_counts_a_shared_precursor_once():
    from bactrace.entrapment import cross_engine
    a = pd.DataFrame(dict(run="r1", peptide=["P1", "P1", "P2", "P3"], precursor_id=["P12", "P12", "P22", "P32"],
                          protein_group=["B1", "B2", "B1", "B1"], precursor_quantity=[25.0, 25.0, 20.0, 30.0]))
    b = pd.DataFrame(dict(run="r1", peptide=["P1", "P2", "P3"], precursor_id=["P12", "P22", "P32"],
                          protein_group=["B1", "B1", "B1"], precursor_quantity=[25.0, 20.0, 30.0]))
    assert cross_engine(a, b)["spearman_rho"] == pytest.approx(1.0)   # P1 = 25 (not 50) in both


# ================================================================== independent-validation findings on 84cb2f3
# The tests below (g-l) failed on 84cb2f3 (Python 3.13, pandas 3.1.1) and pass after the correction. They assert
# identity STRINGS and quantities, never what a pandas version does with NaN in string concatenation, so they hold
# for pandas 2 and pandas 3 alike. All data are synthetic.
SN_ID = ("EG.ModifiedSequence", "EG.PrecursorId")


# ------------------------------------------------------------------ (g) Spectronaut native notation in the fallback
def test_g_spectronaut_blank_native_id_falls_back_to_the_native_notation(tmp_path):
    """EG.PrecursorId is '_SEQ_.2' (modified sequence, '.', charge). A row of the same precursor with a blank
    EG.PrecursorId (here: under a second protein group) gets the same identity, so the precursor counts once
    (validation fixture F2)."""
    p = _sn(tmp_path / "f2.tsv", [("S1", "B1", "AAAAMAAK", 2, 200, UN, UN + ".2"),
                                  ("S1", "B2", "AAAAMAAK", 2, 200, UN, ""),
                                  ("S1", "H1", "LLLLLLLK", 2, 1000, "_LLLLLLLK_", "_LLLLLLLK_.2")], extra=SN_ID)
    df, notes = _read(p)
    assert df.precursor_id.tolist() == ["_AAAAMAAK_.2", "_AAAAMAAK_.2", "_LLLLLLLK_.2"]
    assert "precursor identity of 1 row(s) is modified sequence + charge (no native precursor id)" in notes
    q, s, _ = _run_qc(tmp_path, p)
    assert q.n_precursors == 2 and q.n_bacterial_precursors == 1
    assert q.total_quantity == 1200 and q.bacterial_quantity == 200


def test_g_exact_duplicate_written_in_both_notations_is_removed_once(tmp_path):
    """The same precursor and protein assignment, once with its native id and once with a blank native id, is one
    duplicate row: removed once, counted once, reported once by validation (Spectronaut and DIA-NN)."""
    p = _sn(tmp_path / "sn.tsv", [("S1", "B1", "AAAAMAAK", 2, 200, UN, UN + ".2"),
                                  ("S1", "B1", "AAAAMAAK", 2, 200, UN, ""),
                                  ("S1", "H1", "LLLLLLLK", 2, 600, "_LLLLLLLK_", "_LLLLLLLK_.2")], extra=SN_ID)
    rows, rec = _filter(_read(p)[0])
    assert rec["duplicate_precursor_rows_removed"] == 1 and len(rows) == 2
    assert any(w.startswith("1 duplicated precursor row(s)") for w in _validate(p)["warnings"])
    q, s, _ = _run_qc(tmp_path, p)
    assert s["filters"]["duplicate_precursor_rows_removed"] == 1
    assert q.total_quantity == 800 and q.bacterial_quantity == 200 and q.n_precursors == 2
    # DIA-NN, charge written as '2.0' in the text report: the fallback still equals Precursor.Id
    d = _table(tmp_path / "dn.tsv", DIANN_COLS, [["S1", "B1", "B1", "AAAAMAAK", "AAAAMAAK", "2.0", "AAAAMAAK2", 0.001, 200],
                                                ["S1", "B1", "B1", "AAAAMAAK", "AAAAMAAK", "2.0", "", 0.001, 200]])
    dd, _ = _read(d)
    assert dd.precursor_id.tolist() == ["AAAAMAAK2", "AAAAMAAK2"]
    assert _filter(dd)[1]["duplicate_precursor_rows_removed"] == 1


# ------------------------------------------------------------------ (h) DIA-NN fallback (parquet, float charge)
def test_h_diann_parquet_blank_precursor_id_with_float_charge_column(tmp_path):
    """A DIA-NN parquet whose Precursor.Charge column is floating point (as when it contains a missing value): the
    fallback Modified.Sequence + charge is 'AAAAMAAK2' (DIA-NN Precursor.Id notation), not 'AAAAMAAK2.0', so the
    precursor gets one identity; the row without a charge gets 'AAAAMAAK?'."""
    p = tmp_path / "r.parquet"
    pd.DataFrame({"Run": ["S1"] * 3, "Protein.Group": ["B1", "B2", "B1"], "Protein.Ids": ["B1", "B2", "B1"],
                  "Stripped.Sequence": ["AAAAMAAK"] * 3, "Modified.Sequence": ["AAAAMAAK"] * 3,
                  "Precursor.Charge": [2.0, 2.0, float("nan")], "Precursor.Id": ["AAAAMAAK2", None, None],
                  "Q.Value": [0.001] * 3, "Precursor.Quantity": [100.0, 100.0, 7.0]}).to_parquet(p)
    df, notes = _read(p)
    assert df.precursor_id.tolist() == ["AAAAMAAK2", "AAAAMAAK2", "AAAAMAAK?"]
    rows, _ = _filter(df)
    from bactrace.contamination import signal_by_run
    assert signal_by_run(rows).to_dict() == {"S1": 107.0}        # 100 once (two groups) + 7
    assert rows.groupby("run").precursor_id.nunique().to_dict() == {"S1": 2}


# ------------------------------------------------------------------ (i) rows without a charge keep their quantity
def test_i_blank_charge_rows_keep_their_quantity(tmp_path):
    """Validation fixture F5 (no native id, no modified sequence, one blank charge): identity 'AAAAMAAK?' and the
    run total stays 220 (100 + 50 + 70; the second AAAAMAAK2 row is a duplicate as before); fixture F8 (parquet,
    float charge with NaN): both rows kept, total 30."""
    cols = ["Run", "Protein.Group", "Protein.Ids", "Stripped.Sequence", "Precursor.Charge", "Q.Value", "Precursor.Quantity"]
    p = _table(tmp_path / "f5.tsv", cols, [["S1", "B1", "B1", "AAAAMAAK", 2, 0.001, 100],
                                           ["S1", "B1", "B1", "AAAAMAAK", 2, 0.001, 200],
                                           ["S1", "B1", "B1", "AAAAMAAK", "", 0.001, 50],
                                           ["S1", "B1", "B1", "AAAAMAAK", 3, 0.001, 70]])
    df, notes = _read(p)
    assert df.precursor_id.tolist() == ["AAAAMAAK2", "AAAAMAAK2", "AAAAMAAK?", "AAAAMAAK3"]
    assert "missing or non-integer charge written as '?' in the precursor identity of 1 row(s)" in notes
    from bactrace.contamination import signal_by_run
    rows, rec = _filter(df)
    assert rec["duplicate_precursor_rows_removed"] == 1
    assert signal_by_run(rows).to_dict() == {"S1": 220.0}
    f8 = tmp_path / "f8.parquet"
    pd.DataFrame({"Run": ["S1", "S1"], "Protein.Group": ["B1", "B1"], "Protein.Ids": ["B1", "B1"],
                  "Stripped.Sequence": ["AAAAMAAK"] * 2, "Modified.Sequence": ["AAAAMAAK"] * 2,
                  "Precursor.Charge": [2.0, float("nan")], "Q.Value": [0.001, 0.001],
                  "Precursor.Quantity": [10.0, 20.0]}).to_parquet(f8)
    d8, _ = _read(f8)
    assert d8.precursor_id.tolist() == ["AAAAMAAK2", "AAAAMAAK?"]
    assert signal_by_run(_filter(d8)[0]).to_dict() == {"S1": 30.0}


def test_i_rows_without_any_identity_are_kept_counted_and_noted(tmp_path):
    """Rows with no native id, no modified and no stripped sequence have no precursor identity. They are not merged
    with each other (not duplicates), each adds its quantity to the run total, and a note gives their number."""
    p = _sn(tmp_path / "noid.tsv", [("S1", "B1", "", 2, 50, ""), ("S1", "B1", "", 2, 70, ""),
                                    ("S1", "H1", "LLLLLLLK", 2, 300, "_LLLLLLLK_")])
    df, notes = _read(p)
    assert df.precursor_id.isna().tolist() == [True, True, False]
    assert any(n.startswith("precursor identity of 2 row(s) cannot be formed") for n in notes)
    rows, rec = _filter(df)
    assert len(rows) == 3 and "duplicate_precursor_rows_removed" not in rec
    from bactrace.contamination import signal_by_run
    assert signal_by_run(rows).to_dict() == {"S1": 420.0}
    assert not any("duplicated precursor row" in w for w in _validate(p)["warnings"])


# ------------------------------------------------------------------ (j) each row counted once in the notes
def test_j_identity_notes_count_each_row_once(tmp_path):
    """Fixture F8: two rows with a modified sequence (one without a charge). Exactly one identity note covers both
    rows; there is no stripped-sequence note and no validation warning about missing modification information."""
    p = tmp_path / "f8.parquet"
    pd.DataFrame({"Run": ["S1", "S1"], "Protein.Group": ["B1", "B1"], "Protein.Ids": ["B1", "B1"],
                  "Stripped.Sequence": ["AAAAMAAK"] * 2, "Modified.Sequence": ["AAAAMAAK"] * 2,
                  "Precursor.Charge": [2.0, float("nan")], "Q.Value": [0.001, 0.001],
                  "Precursor.Quantity": [10.0, 20.0]}).to_parquet(p)
    _, notes = _read(p)
    ident = [n for n in notes if n.startswith("precursor identity of")]
    assert ident == ["precursor identity of 2 row(s) is modified sequence + charge (no native precursor id)"]
    assert "missing or non-integer charge written as '?' in the precursor identity of 1 row(s)" in notes
    assert not any("cannot distinguish modified" in n for n in notes)
    assert not any("cannot distinguish modified" in w for w in _validate(p)["warnings"])
    # mixed report: 1 native, 1 modified, 1 stripped (no charge), 1 without identity: each fallback row in one note
    q = _sn(tmp_path / "mix.tsv", [("S1", "B1", "AAAAMAAK", 2, 1, UN, UN + ".2"),
                                   ("S1", "B1", "CCCCCCCR", 2, 1, "_CCCCCCCR_", ""),
                                   ("S1", "B1", "DDDDDDDK", "", 1, "", ""),
                                   ("S1", "B1", "", 2, 1, "", "")], extra=SN_ID)
    df2, n2 = _read(q)
    assert df2.precursor_id.tolist()[:3] == [UN + ".2", "_CCCCCCCR_.2", "DDDDDDDK?"]
    ident2 = [n for n in n2 if n.startswith("precursor identity of")]
    assert len(ident2) == 3 and all(n.startswith("precursor identity of 1 row(s) ") for n in ident2)
    assert [n[len("precursor identity of 1 row(s) "):][:14] for n in ident2] == [
        "is modified se", "is stripped se", "cannot be form"]
    assert sum(int(n.split(" row(s)")[0].rsplit(" ", 1)[1]) for n in ident2) == 3   # = rows without native id
    v = _validate(q)["warnings"]
    assert sum("cannot distinguish modified" in w for w in v) == 1 and any(
        w.startswith("precursor identity of 1 row(s) is stripped") for w in v)


# ------------------------------------------------------------------ (k) identity strings, any pandas version
@pytest.mark.parametrize("dtype", ["object", "str", "string", "float", "Int64"])
def test_k_charge_token_strings_do_not_depend_on_dtype_or_pandas_version(dtype):
    """'str' is object dtype under pandas 2 and the NaN-backed string dtype under pandas 3; the tokens are equal."""
    from bactrace.reports import charge_tokens
    if dtype == "float":
        s, expected = pd.Series([2.0, float("nan"), 3.0, 2.5]), ["2", "?", "3", "?"]
    elif dtype == "Int64":
        s, expected = pd.Series([2, None, 3], dtype="Int64"), ["2", "?", "3"]
    else:
        vals = ["2", "2.0", " 3 ", "", None, "nan", "x", "2.5"]
        s = pd.Series(vals, dtype={"object": object, "str": str, "string": "string"}[dtype])
        expected = ["2", "2", "3", "?", "?", "?", "?", "?"]
    assert charge_tokens(s).tolist() == expected


def test_k_identity_strings_from_a_text_report(tmp_path):
    """No identity is NaN or contains 'nan' because of a missing charge (pandas 3 propagates NaN through string
    concatenation; pandas 2 writes 'nan'); both give exactly these strings now."""
    cols = [c for c in DIANN_COLS if c != "Precursor.Id"]
    p = _table(tmp_path / "r.tsv", cols, [["S1", "B1", "B1", "AAAAMAAK", "AAAAM(UniMod:35)AAK", "", 0.001, 1],
                                          ["S1", "B1", "B1", "AAAAMAAK", "AAAAMAAK", "2", 0.001, 1],
                                          ["S1", "B1", "B1", "CCCCCCCR", "", "nan", 0.001, 1]])
    df, _ = _read(p)
    assert df.precursor_id.tolist() == ["AAAAM(UniMod:35)AAK?", "AAAAMAAK2", "CCCCCCCR?"]
    s = _sn(tmp_path / "s.tsv", [("S1", "B1", "AAAAMAAK", "", 1, OX), ("S1", "B1", "AAAAMAAK", 3, 1, OX)])
    assert _read(s)[0].precursor_id.tolist() == [OX + ".?", OX + ".3"]


# ------------------------------------------------------------------ documentation
def test_precursor_identity_documented_and_known_issue_removed():
    import os
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

    def flat(*p):
        return " ".join(open(os.path.join(root, *p), encoding="utf-8").read().split())

    fmt, val, log = flat("docs", "input_formats.md"), flat("docs", "validation.md"), flat("CHANGELOG.md")
    assert "**Precursor identity**" in fmt and "modified peptide sequence plus the charge" in fmt
    assert "cannot distinguish modified variants" in fmt and "One precursor assigned to several protein groups" in fmt
    assert "That explanation was incorrect." in val and "no true duplicate rows" in val
    assert "That explanation was incorrect: the report had no true duplicate rows." in log
    assert "## Known limitations" not in val and "### Known limitations" not in log   # the removed known-issue sections
    for t in (val, log):
        assert "characterisation test records" not in t and "behaviour unchanged; documented" not in t
