"""Module 2: reference database construction and manifests.

A reference database is a set of FASTA inputs, each with a declared ROLE
(human | bacterial | contaminant | entrapment | auto) and, for bacterial inputs, a DATABASE KIND
(discovery = broad reference chosen before seeing the data; candidate = preselected proteins/taxa chosen with
knowledge of earlier results). The kind is carried into every downstream table because entrapment and
specificity statements are only valid relative to the database that was searched.

role 'auto' classifies each record by the ordered header regular expressions in the config
(`reference.header_role_rules`); records that match no rule receive `reference.auto_default_role`.
"""
import hashlib
import json
import os
import re
from collections import defaultdict
from dataclasses import dataclass

import numpy as np
import pandas as pd

from .errors import InputValidationError
from .fasta import genus_of, read_fasta, sequence_set_fingerprint, sha256_file, species_of, write_fasta

ROLES = ("human", "bacterial", "contaminant", "entrapment")
DB_KINDS = ("discovery", "candidate", "not_applicable")


def seq_hash(seq):
    return hashlib.sha256(seq.encode()).hexdigest()[:16]


@dataclass
class RefRecord:
    accession: str
    token: str
    role: str
    organism: str
    genus: str
    species: str
    sequence: str
    source: str
    db_kind: str
    paired_source: str = ""


def parse_input_spec(spec):
    """'role:path' or 'role:kind:path' (role auto|human|bacterial|contaminant|entrapment). Paths may contain spaces
    and colons after the prefix."""
    m = re.match(r"^(auto|human|bacterial|contaminant|entrapment)(?::(discovery|candidate))?:(.+)$", spec)
    if not m:
        raise InputValidationError(f"FASTA input '{spec}' must be ROLE:PATH or bacterial:KIND:PATH with ROLE in "
                                   f"auto/human/bacterial/contaminant/entrapment and KIND in discovery/candidate")
    role, kind, path = m.group(1), m.group(2), m.group(3)
    return role, kind or ("discovery" if role in ("bacterial", "auto") else "not_applicable"), path


class ReferenceDB:
    """In-memory reference with accession -> records lookups."""

    def __init__(self, records, inputs, fasta_reports, taxonomy_overrides=0):
        self.records = records
        self.inputs = inputs
        self.fasta_reports = fasta_reports
        self.n_taxonomy_overrides = taxonomy_overrides
        self.by_id = defaultdict(list)
        for r in records:
            self.by_id[r.accession].append(r)
            if r.token != r.accession:
                self.by_id[r.token].append(r)

    # ------------------------------------------------------------------ lookups
    def roles_of_id(self, pid):
        recs = self.by_id.get(pid.strip())
        if not recs:
            return {"unknown"}
        return {r.role for r in recs}

    def roles_of_ids(self, ids):
        out = set()
        for p in split_ids(ids):
            out |= self.roles_of_id(p)
        return out

    def bacterial_taxa_of_ids(self, ids):
        gen, sp = set(), set()
        for p in split_ids(ids):
            for r in self.by_id.get(p, []):
                if r.role == "bacterial":
                    if r.genus:
                        gen.add(r.genus)
                    if r.species:
                        sp.add(r.species)
        return gen, sp

    def kinds_of_ids(self, ids):
        out = set()
        for p in split_ids(ids):
            for r in self.by_id.get(p, []):
                if r.role == "bacterial":
                    out.add(r.db_kind)
        return out

    def sequences(self, role):
        return [r.sequence for r in self.records if r.role == role]

    def records_of(self, role):
        return [r for r in self.records if r.role == role]


def split_ids(ids):
    if ids is None or (isinstance(ids, float) and ids != ids):
        return []
    return [p.strip() for p in str(ids).split(";") if p.strip()]


def _classify_auto(header, rules, default_role):
    for pat, role in rules:
        if re.search(pat, header):
            return role
    return default_role


def load_reference(specs, cfg, taxonomy_tsv=None):
    """specs: list of 'role[:kind]:path'. Returns ReferenceDB."""
    rcfg = cfg["reference"]
    rules = [(r["pattern"], r["role"]) for r in rcfg["header_role_rules"]]
    default_role = rcfg["auto_default_role"]
    if default_role not in ROLES:
        raise InputValidationError(f"reference.auto_default_role must be one of {ROLES}")
    records, inputs, reports = [], [], []
    for spec in specs:
        role, kind, path = parse_input_spec(spec)
        if not os.path.isfile(path):
            raise InputValidationError(f"FASTA file not found: {path}")
        recs, rep = read_fasta(path, strict=bool(rcfg.get("strict_fasta", False)))
        if rep.n_records == 0:
            raise InputValidationError(f"{path}: no FASTA records found")
        reports.append(rep.as_dict())
        counts = defaultdict(int)
        for fr in recs:
            rr = role if role != "auto" else _classify_auto(fr.header, rules, default_role)
            counts[rr] += 1
            k = kind if rr == "bacterial" else "not_applicable"
            org = fr.organism
            if rr == "human" and not org:
                org = "Homo sapiens"
            ps = ""
            if rr == "entrapment":
                mm = re.match(r"^ENTRAP_\d+_(.+)$", fr.accession)
                ps = mm.group(1) if mm else ""
            records.append(RefRecord(accession=fr.accession, token=fr.token, role=rr, organism=org,
                                     genus=genus_of(org) if rr == "bacterial" else "",
                                     species=species_of(org) if rr == "bacterial" else "", sequence=fr.sequence,
                                     source=os.path.basename(path), db_kind=k, paired_source=ps))
        inputs.append(dict(spec_role=role, db_kind=kind, path=path, basename=os.path.basename(path),
                           sha256=sha256_file(path), n_records=rep.n_records, records_by_role=dict(counts)))
    n_over = 0
    if taxonomy_tsv:
        n_over = apply_taxonomy(records, taxonomy_tsv)
    return ReferenceDB(records, inputs, reports, n_over)


def apply_taxonomy(records, path):
    """Optional TSV with columns accession, genus[, species, organism] overriding header-derived taxonomy."""
    t = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    if "accession" not in t.columns or "genus" not in t.columns:
        raise InputValidationError(f"{path}: taxonomy table needs columns 'accession' and 'genus'")
    m = {r.accession: r for r in t.itertuples(index=False)}
    n = 0
    for rec in records:
        row = m.get(rec.accession)
        if row is not None and rec.role == "bacterial":
            rec.genus = row.genus
            if "species" in t.columns and row.species:
                rec.species = row.species
            if "organism" in t.columns and row.organism:
                rec.organism = row.organism
            n += 1
    return n


# ---------------------------------------------------------------------- digestion and entrapment
def digest(seq, rule="K*,R*", missed=1, min_len=7, max_len=30):
    """In-silico digest. rule 'K*,R*' cleaves after every K/R (DIA-NN --cut K*,R*); 'trypsin/P' does not cleave
    before P. Returns a set of peptides."""
    if rule == "K*,R*":
        pieces = re.findall(r"[^KR]*[KR]|[^KR]+$", seq)
    elif rule == "trypsin/P":
        pieces = re.findall(r"(?:[^KR]|[KR](?=P))*[KR](?!P)|(?:[^KR]|[KR](?=P))+$", seq)
    else:
        raise ValueError(f"unknown digestion rule {rule}")
    out = set()
    for i in range(len(pieces)):
        for j in range(i, min(i + missed + 1, len(pieces))):
            p = "".join(pieces[i:j + 1])
            if min_len <= len(p) <= max_len:
                out.add(p)
    return out


def _segments(seq):
    """Tryptic segments: split after K/R; a P following K/R stays with that segment's C terminus."""
    return re.findall(r"[^KR]*[KR]P?|[^KR]+$", seq)


def _derived_rng(seed, accession, copy):
    h = int(hashlib.sha256(accession.encode()).hexdigest()[:12], 16)
    return np.random.default_rng([int(seed), h, int(copy)])


def make_entrapment_sequence(seq, method, rng):
    out = []
    for seg in _segments(seq):
        tail = ""
        body = seg
        m = re.search(r"[KR]P?$", seg)
        if m:
            tail = seg[m.start():]
            body = seg[:m.start()]
        if method == "shuffle":
            b = list(body)
            rng.shuffle(b)
            body = "".join(b)
        elif method == "reverse":
            body = body[::-1]
        else:
            raise ValueError(f"unknown entrapment method {method}")
        out.append(body + tail)
    return "".join(out)


def generate_entrapment(target_records, method="shuffle", fold=1, seed=1, prefix="ENTRAP"):
    """Seeded entrapment generation from target (normally bacterial) records. Each target receives `fold` copies
    named '{prefix}_{copy}_{accession}'. Residue composition and segment termini are preserved, so precursor
    masses of tryptic peptides are preserved. The random stream of every record depends only on
    (seed, accession, copy), so the result is independent of input order."""
    out = []
    for r in target_records:
        for k in range(1, fold + 1):
            rng = _derived_rng(seed, r.accession, k)
            s = make_entrapment_sequence(r.sequence, method, rng)
            out.append(RefRecord(accession=f"{prefix}_{k}_{r.accession}", token=f"{prefix}_{k}_{r.accession}",
                                 role="entrapment", organism="", genus="", species="", sequence=s,
                                 source=f"generated:{method}:fold{fold}:seed{seed}", db_kind="not_applicable",
                                 paired_source=r.accession))
    return out


def reference_composition_ratio(db, cfg):
    """Theoretical reference peptide ratio r = distinct entrapment peptides / distinct bacterial peptides, after removing
    entrapment peptides identical to any target (human, contaminant, bacterial) peptide. Also returns the
    protein-record ratio. Both bases describe reference composition only; neither is used to scale observed counts."""
    dg = cfg["reference"]["digestion"]
    kw = dict(rule=dg["rule"], missed=dg["missed_cleavages"], min_len=dg["min_length"], max_len=dg["max_length"])
    pep = {k: set() for k in ROLES}
    for r in db.records:
        pep[r.role] |= digest(r.sequence, **kw)
    ent = pep["entrapment"] - pep["bacterial"] - pep["human"] - pep["contaminant"]
    nb = len(pep["bacterial"])
    n_ent_rec = sum(1 for r in db.records if r.role == "entrapment")
    n_bac_rec = sum(1 for r in db.records if r.role == "bacterial")
    return dict(
        peptide_basis=dict(n_entrapment_peptides=len(ent), n_bacterial_peptides=nb,
                           r=(len(ent) / nb) if nb else None,
                           n_entrapment_peptides_identical_to_targets=len(pep["entrapment"]) - len(ent)),
        protein_record_basis=dict(n_entrapment_records=n_ent_rec, n_bacterial_records=n_bac_rec,
                                  r=(n_ent_rec / n_bac_rec) if n_bac_rec else None),
        digestion=kw)


def build_manifest(db, cfg, extra=None):
    by_role = defaultdict(list)
    for r in db.records:
        by_role[r.role].append(r)
    seq_roles = defaultdict(set)
    for r in db.records:
        seq_roles[r.sequence].add(r.role)
    cross = defaultdict(int)
    for s, rs in seq_roles.items():
        if len(rs) > 1:
            cross["+".join(sorted(rs))] += 1
    roles = {}
    for role in ROLES:
        rs = by_role.get(role, [])
        seqs = [r.sequence for r in rs]
        roles[role] = dict(n_records=len(rs), n_distinct_sequences=len(set(seqs)),
                           n_duplicate_sequence_records=len(rs) - len(set(seqs)),
                           sequence_set_sha256=sequence_set_fingerprint(seqs) if seqs else None,
                           n_genera=len({r.genus for r in rs if r.genus}) if role == "bacterial" else None,
                           n_records_without_genus=sum(1 for r in rs if not r.genus) if role == "bacterial" else None,
                           db_kinds=sorted({r.db_kind for r in rs}) if role == "bacterial" else None)
    m = dict(manifest_version=1, inputs=db.inputs, fasta_validation=db.fasta_reports, roles=roles,
             sequences_shared_across_roles=dict(cross), taxonomy_overrides_applied=db.n_taxonomy_overrides,
             combined_sequence_set_sha256=sequence_set_fingerprint([r.sequence for r in db.records]))
    if extra:
        m.update(extra)
    return m


def records_table(db):
    return pd.DataFrame([dict(accession=r.accession, token=r.token, role=r.role, db_kind=r.db_kind, organism=r.organism,
                              genus=r.genus, species=r.species, length=len(r.sequence), seq_sha16=seq_hash(r.sequence),
                              source=r.source, paired_source=r.paired_source) for r in db.records])


def write_reference_outputs(db, cfg, out_dir, entrapment=None, write_fasta_out=False, extra_fields=None):
    os.makedirs(out_dir, exist_ok=True)
    extra = dict(extra_fields or {})
    if entrapment:
        extra["entrapment_generation"] = entrapment
    extra["reference_composition"] = reference_composition_ratio(db, cfg) if any(r.role == "entrapment" for r in db.records) else None
    man = build_manifest(db, cfg, extra)
    with open(os.path.join(out_dir, "reference_manifest.json"), "w") as fh:
        json.dump(man, fh, indent=1, sort_keys=True)
    records_table(db).to_csv(os.path.join(out_dir, "reference_records.tsv"), sep="\t", index=False)
    if write_fasta_out:
        write_fasta([(f"{r.token} role={r.role} OS={r.organism}" if r.organism else f"{r.token} role={r.role}", r.sequence)
                     for r in db.records], os.path.join(out_dir, "combined_reference.fasta"))
    return man
