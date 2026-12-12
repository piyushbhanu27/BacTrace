"""FASTA parsing, duplicates, control characters, reference manifests, seeded entrapment."""
import json

import pytest

from bactrace.errors import InputValidationError
from bactrace.fasta import accession_of, genus_of, read_fasta
from bactrace.refdb import (digest, generate_entrapment, load_reference, parse_input_spec,
                                    write_reference_outputs)
from conftest import write


def test_fasta_parsing_basic(tmp_path):
    p = write(tmp_path / "a.fasta", ">sp|P12345|X_HUMAN Prot OS=Homo sapiens OX=9606\nACDE\nFGHK*\n>WP_1.1 thing [Variovorax sp. X]\nMKR\n")
    recs, rep = read_fasta(p)
    assert [r.accession for r in recs] == ["P12345", "WP_1.1"]
    assert recs[0].sequence == "ACDEFGHK"
    assert recs[1].organism == "Variovorax sp. X" and genus_of(recs[1].organism) == "Variovorax"
    assert rep.n_records == 2 and rep.n_empty == 0


def test_accession_of():
    assert accession_of("sp|Q9|N_HUMAN") == "Q9"
    assert accession_of("gb|EHM1.1|") == "EHM1.1"
    assert accession_of("WP_000001.1") == "WP_000001.1"


def test_duplicate_records_reported(tmp_path):
    p = write(tmp_path / "d.fasta", ">A\nMKAAAK\n>A\nMKAAAK\n>B\nMKAAAK\n")
    recs, rep = read_fasta(p)
    assert rep.n_records == 3
    assert rep.duplicate_accessions == ["A"]
    assert rep.n_distinct_sequences == 1 and rep.n_duplicate_sequence_records == 2


def test_control_characters_removed_and_counted(tmp_path):
    p = tmp_path / "c.fasta"
    p.write_bytes(b">A\r\nMKA\x1aAAK\r\n>B\nMKCCK\n")
    recs, rep = read_fasta(p)
    assert recs[0].sequence == "MKAAAK"
    assert rep.n_with_control_chars == 1 and rep.n_control_chars_removed == 1


def test_header_hidden_behind_0x1A_is_a_record(tmp_path):
    """Regression: a header preceded by a 0x1A byte must start a new record, not be merged into the previous one."""
    p = tmp_path / "h.fasta"
    p.write_bytes(b">A\nMKAAAK\n\x1a>B hidden\nMKCCCK\n")
    recs, rep = read_fasta(p)
    assert [r.accession for r in recs] == ["A", "B"]
    assert recs[0].sequence == "MKAAAK"
    assert rep.n_headers_behind_control_chars == 1


def test_empty_sequence_strict(tmp_path):
    p = write(tmp_path / "e.fasta", ">A\n>B\nMK\n")
    recs, rep = read_fasta(p)
    assert rep.n_empty == 1
    with pytest.raises(InputValidationError):
        read_fasta(p, strict=True)


def test_input_spec_parsing_with_spaces():
    assert parse_input_spec("human:/x y/h.fasta") == ("human", "not_applicable", "/x y/h.fasta")
    assert parse_input_spec("bacterial:candidate:/a b/c:d.fasta") == ("bacterial", "candidate", "/a b/c:d.fasta")
    with pytest.raises(InputValidationError):
        parse_input_spec("bacteria:/x.fasta")


def test_auto_role_classification_and_manifest(tmp_path, cfg):
    p = write(tmp_path / "mixed db.fasta",
              ">sp|P1|A_HUMAN h OS=Homo sapiens OX=9606\nMKLLLLLLLR\n>CONT_1 c OS=crap\nMKGGGGGGR\n"
              ">WP_9 b [Ralstonia pickettii]\nMKAAAAAAAR\n>ENTRAP_1_WP_9 e\nMKAAAAAAAR\n>WP_10 b2 [Ralstonia pickettii]\nMKAAAAAAAR\n")
    db = load_reference([f"auto:{p}"], cfg)
    roles = {r.accession: r.role for r in db.records}
    assert roles == {"P1": "human", "CONT_1": "contaminant", "WP_9": "bacterial", "ENTRAP_1_WP_9": "entrapment", "WP_10": "bacterial"}
    man = write_reference_outputs(db, cfg, str(tmp_path / "ref out"))
    assert man["roles"]["bacterial"]["n_records"] == 2
    assert man["roles"]["bacterial"]["n_distinct_sequences"] == 1      # deduplication counted
    assert man["sequences_shared_across_roles"] == {"bacterial+entrapment": 1}
    assert len(man["inputs"][0]["sha256"]) == 64
    assert json.load(open(tmp_path / "ref out" / "reference_manifest.json"))["manifest_version"] == 1


def test_db_kind_preserved(tmp_path, cfg):
    p = write(tmp_path / "b.fasta", ">WP_1 x [Ralstonia a]\nMKAAAAAAAR\n")
    db = load_reference([f"bacterial:candidate:{p}"], cfg)
    assert db.records[0].db_kind == "candidate"
    assert db.kinds_of_ids("WP_1") == {"candidate"}


def test_reproducible_seeds_and_composition(cfg):
    from bactrace.refdb import RefRecord
    t = [RefRecord("WP_%d" % i, "WP_%d" % i, "bacterial", "", "", "", "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVK",
                   "x", "discovery") for i in range(3)]
    a = generate_entrapment(t, "shuffle", 2, seed=11)
    b = generate_entrapment(list(reversed(t)), "shuffle", 2, seed=11)
    c = generate_entrapment(t, "shuffle", 2, seed=12)
    sa = {r.accession: r.sequence for r in a}
    assert sa == {r.accession: r.sequence for r in b}          # order independent, same seed -> identical
    assert sa != {r.accession: r.sequence for r in c}          # different seed -> different
    for r in a:
        assert sorted(r.sequence) == sorted(t[0].sequence)    # composition preserved
        assert [i for i, x in enumerate(r.sequence) if x in "KR"] == [i for i, x in enumerate(t[0].sequence) if x in "KR"]


def test_digest_rules():
    assert digest("AAAAAAKPGGGGGGGR", "K*,R*", 0, 6, 30) == {"AAAAAAK", "PGGGGGGGR"}
    assert digest("AAAAAAKPGGGGGGGR", "trypsin/P", 0, 6, 30) == {"AAAAAAKPGGGGGGGR"}

