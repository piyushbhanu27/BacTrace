"""I/L equivalence, exact human matches, one-substitution screen, shared peptides, mixed groups, taxonomic ambiguity."""
import copy

import pandas as pd

from bactrace.refdb import load_reference
from bactrace.specificity import PeptideIndex, SpecificityAnnotator, add_row_roles, classify_groups, peptide_class
from bactrace.reports import read_report
from conftest import DIANN_HEADER, diann_row, write


def test_il_equivalence_index():
    ix = PeptideIndex(["MKGLYPAVDPLDSTSRK"], ["H1"], fold_il=True)
    strict = PeptideIndex(["MKGLYPAVDPLDSTSRK"], ["H1"], fold_il=False)
    assert ix.exact("GIYPAVDPLDSTSR") == {"H1"}
    assert strict.exact("GIYPAVDPLDSTSR") == set()


def test_one_substitution_hamming_exactly_one():
    ix = PeptideIndex(["MKLGPYTLDRAAK", "MKQQQQQQQQK"], ["H1", "H2"])
    w = ix.one_substitution("LGPYTMDR")
    assert list(w) == ["LGPYTLDR"] and w["LGPYTLDR"] == {"H1"}
    assert ix.one_substitution("LGPYTLDR") == {}          # exact is not a one-substitution hit
    assert ix.one_substitution("LGPWWMDR") == {}          # distance 3


def test_one_substitution_does_not_cross_protein_boundaries():
    ix = PeptideIndex(["AAAAK", "LGPYT"], ["H1", "H2"])
    assert ix.one_substitution("AAAKLGPY") == {}


def _db(tmp_path, cfg):
    h = write(tmp_path / "h.fasta", ">sp|H1|H1_HUMAN OS=Homo sapiens OX=9606\nMKGLYPAVDPLDSTSRKLGPYTLDRAAK\n")
    c = write(tmp_path / "c.fasta", ">CONT_1 OS=crap\nMKGGGGSSSSRK\n")
    b = write(tmp_path / "b.fasta", ">B1 [Ralstonia a]\nMKSHAREDPEPKUNIQUERALSKAAK\n>B2 [Variovorax b]\nMKSHAREDPEPKVARIOVAXONEKVARIOVAXTWOK\n"
                                    ">B3 [Escherichia c]\nMKGIYPAVDPLDSTSRKECOLIUNIQUEKAK\n>B4 [Megasphaera d]\nMKLGPYTMDRMEGAUNIQUEKAAK\n")
    return load_reference([f"human:{h}", f"contaminant:{c}", f"bacterial:{b}"], cfg)


def test_peptide_annotation_classes(tmp_path, cfg):
    db = _db(tmp_path, cfg)
    A = SpecificityAnnotator(db, cfg).annotate(["GIYPAVDPLDSTSR", "LGPYTMDR", "SHAREDPEPK", "UNIQUERALSK", "GGGGSSSSR", "NOTTHEREK"]).set_index("peptide")
    assert A.loc["GIYPAVDPLDSTSR", "specificity_class"] == "exact_human_match"
    assert A.loc["GIYPAVDPLDSTSR", "human_exact_strict"] == False  # noqa: E712  (I/L only)
    assert A.loc["LGPYTMDR", "specificity_class"] == "one_substitution_from_human"
    assert A.loc["LGPYTMDR", "human_one_substitution_first"] == "M6L"
    assert A.loc["SHAREDPEPK", "specificity_class"] == "bacterial_multi_genus"
    assert A.loc["SHAREDPEPK", "bacterial_genera"] == "Ralstonia|Variovorax"
    assert A.loc["UNIQUERALSK", "specificity_class"] == "bacterial_single_genus"
    assert A.loc["GGGGSSSSR", "specificity_class"] == "exact_contaminant_match"
    assert A.loc["NOTTHEREK", "specificity_class"] == "not_found_in_bacterial_reference"


def test_one_substitution_screen_optional(tmp_path, cfg):
    c2 = copy.deepcopy(cfg)
    c2["specificity"]["one_substitution_screen"] = False
    db = _db(tmp_path, c2)
    A = SpecificityAnnotator(db, c2).annotate(["LGPYTMDR"]).set_index("peptide")
    assert A.loc["LGPYTMDR", "specificity_class"] == "bacterial_single_genus"


def _groups(tmp_path, cfg, rows):
    db = _db(tmp_path, cfg)
    p = write(tmp_path / "r.tsv", DIANN_HEADER + "".join(rows))
    rep, _ = read_report(p)
    rep = add_row_roles(rep, db)
    ann = SpecificityAnnotator(db, cfg).annotate(rep.peptide.unique())
    G, PG = classify_groups(rep, ann, db, cfg)
    return G.set_index("protein_group"), PG


def test_group_classes_mixed_shared_ambiguous(tmp_path, cfg):
    rows = [diann_row("r1", "B1", "B1", "UNIQUERALSK"), diann_row("r1", "B1", "B1;B2", "SHAREDPEPK"),
            diann_row("r1", "B3", "B3", "GIYPAVDPLDSTSR"), diann_row("r1", "B3", "B3", "ECOLIUNIQUEK"),
            diann_row("r1", "B4", "B4", "LGPYTMDR"), diann_row("r1", "B4", "B4", "MEGAUNIQUEK"),
            diann_row("r1", "B2", "B2", "VARIOVAXONEK"), diann_row("r1", "B2", "B2", "VARIOVAXTWOK"),
            diann_row("r1", "B2;H1", "B2;H1", "SHAREDPEPK"),
            diann_row("r1", "H1", "H1", "GLYPAVDPLDSTSR")]
    G, PG = _groups(tmp_path, cfg, rows)
    assert G.loc["B2", "evidence_class"] == "multi_peptide_genus_resolved"
    assert G.loc["B1", "evidence_class"] == "multi_peptide_taxonomically_ambiguous"   # one specific + one shared peptide
    assert G.loc["B3", "evidence_class"] == "single_specific_peptide"                  # I/L exact human match removed
    assert G.loc["B4", "evidence_class"] == "single_specific_peptide"                  # one-substitution peptide blocks support
    assert G.loc["B2;H1", "evidence_class"] == "mixed_with_human_or_contaminant"
    assert "H1" not in G.index                                                          # host-only groups not classified
    # shared peptide recognition: SHAREDPEPK occurs in two protein groups of the report
    assert int(PG[PG.peptide == "SHAREDPEPK"].n_protein_groups_in_report.iloc[0]) == 2
    assert G.loc["B1", "n_shared_peptides"] == 1


def test_peptide_class_order():
    base = dict(human_exact=False, contaminant_exact=False, human_one_substitution=False, contaminant_one_substitution=False,
                n_bacterial_records=1, n_bacterial_genera=1)
    assert peptide_class({**base, "human_exact": True, "contaminant_exact": True}) == "exact_human_match"
    assert peptide_class({**base, "n_bacterial_genera": 0}) == "bacterial_genus_unknown"
