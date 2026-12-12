"""Module 3: peptide specificity and protein-group evidence classes.

All specificity statements are DATABASE-RELATIVE: "absent from the screened human / contaminant references and
unique to one genus within the supplied bacterial references". They are not statements of universal taxonomic
uniqueness. Matching is I/L-equivalent by default (I and L are isobaric); strict (I != L) matches are reported too.
"""
from collections import defaultdict

import numpy as np
import pandas as pd

from .refdb import split_ids


def il(s):
    return s.replace("I", "L")


class PeptideIndex:
    """Substring index over protein sequences joined with '#'. Exact and Hamming<=1 search."""

    def __init__(self, seqs, labels, fold_il=True):
        self.fold = fold_il
        self.labels = list(labels)
        parts, starts, pos = [], [], 0
        for s in seqs:
            starts.append(pos)
            s2 = il(s) if fold_il else s
            parts.append(s2)
            pos += len(s2) + 1
        self.S = "#".join(parts)
        self.starts = np.asarray(starts, dtype=np.int64)

    def _lab(self, i):
        return self.labels[int(np.searchsorted(self.starts, i, side="right") - 1)]

    def exact(self, pep, max_hits=1000):
        """Labels of all sequences containing pep. max_hits=None returns every hit (used for the bacterial index,
        where a truncated hit list would under-count the genera containing a peptide)."""
        p = il(pep) if self.fold else pep
        out, i = set(), self.S.find(p)
        while i != -1 and (max_hits is None or len(out) < max_hits):
            out.add(self._lab(i))
            i = self.S.find(p, i + 1)
        return out

    def one_substitution(self, pep, max_hits=200):
        """Windows of equal length at Hamming distance exactly 1 (I/L-folded when fold_il). Pigeonhole: one half
        of the peptide must match exactly. Returns {window: set(labels)}."""
        p = il(pep) if self.fold else pep
        n = len(p)
        if n < 2:
            return {}
        h = n // 2
        out = {}
        for off, frag in ((0, p[:h]), (h, p[h:])):
            st = 0
            while True:
                i = self.S.find(frag, st)
                if i < 0:
                    break
                s0 = i - off
                if s0 >= 0 and s0 + n <= len(self.S):
                    w = self.S[s0:s0 + n]
                    if "#" not in w:
                        d = sum(a != b for a, b in zip(p, w))
                        if d == 1:
                            out.setdefault(w, set()).add(self._lab(s0))
                            if len(out) >= max_hits:
                                return out
                st = i + 1
        return out


def first_substitution(p, w):
    k = next(j for j in range(len(p)) if p[j] != w[j])
    return f"{p[k]}{k + 1}{w[k]}"


class SpecificityAnnotator:
    def __init__(self, db, cfg):
        sc = cfg["specificity"]
        self.fold = bool(sc["il_equivalent"])
        self.one_sub = bool(sc["one_substitution_screen"])
        hum = db.records_of("human")
        con = db.records_of("contaminant")
        bac = db.records_of("bacterial")
        ent = db.records_of("entrapment")
        self.h = PeptideIndex([r.sequence for r in hum], [r.accession for r in hum], self.fold)
        self.h_strict = PeptideIndex([r.sequence for r in hum], [r.accession for r in hum], False)
        self.c = PeptideIndex([r.sequence for r in con], [r.accession for r in con], self.fold)
        self.b = PeptideIndex([r.sequence for r in bac], list(range(len(bac))), self.fold)
        self.e = PeptideIndex([r.sequence for r in ent], [r.accession for r in ent], self.fold)
        self.bac = bac
        self.n_human = len(hum)
        self.n_cont = len(con)

    def annotate(self, peptides):
        rows = []
        for p in sorted(set(x for x in peptides if x)):
            hx = self.h.exact(p)
            hs = self.h_strict.exact(p)
            cx = self.c.exact(p)
            hits = [self.bac[i] for i in self.b.exact(p, max_hits=None)]   # complete: genus counts must not be truncated
            genera = sorted({r.genus for r in hits if r.genus})
            species = sorted({r.species for r in hits if r.species})
            kinds = sorted({r.db_kind for r in hits})
            r = dict(peptide=p, length=len(p),
                     human_exact=bool(hx), human_exact_strict=bool(hs), human_exact_accessions=";".join(sorted(hx))[:300],
                     contaminant_exact=bool(cx), contaminant_exact_accessions=";".join(sorted(cx))[:300],
                     entrapment_exact=bool(self.e.exact(p)),
                     n_bacterial_records=len(hits), n_bacterial_records_without_genus=sum(1 for x in hits if not x.genus),
                     bacterial_genera="|".join(genera), n_bacterial_genera=len(genera),
                     bacterial_species="|".join(species), n_bacterial_species=len(species), bacterial_db_kinds="|".join(kinds))
            if self.one_sub:
                hw = {} if hx else self.h.one_substitution(p)
                cw = {} if cx else self.c.one_substitution(p)
                r["human_one_substitution"] = bool(hw)
                r["human_one_substitution_windows"] = ";".join(sorted(hw))[:300]
                r["human_one_substitution_first"] = first_substitution(il(p) if self.fold else p, sorted(hw)[0]) if hw else ""
                r["human_one_substitution_accessions"] = ";".join(sorted({a for v in hw.values() for a in v}))[:300]
                r["contaminant_one_substitution"] = bool(cw)
            else:
                r["human_one_substitution"] = None
                r["human_one_substitution_windows"] = ""
                r["human_one_substitution_first"] = ""
                r["human_one_substitution_accessions"] = ""
                r["contaminant_one_substitution"] = None
            r["specificity_class"] = peptide_class(r)
            rows.append(r)
        cols = ["peptide", "length", "specificity_class", "human_exact", "human_exact_strict", "human_exact_accessions",
                "human_one_substitution", "human_one_substitution_first", "human_one_substitution_windows",
                "human_one_substitution_accessions", "contaminant_exact", "contaminant_one_substitution",
                "contaminant_exact_accessions", "entrapment_exact", "n_bacterial_records",
                "n_bacterial_records_without_genus", "n_bacterial_genera",
                "bacterial_genera", "n_bacterial_species", "bacterial_species", "bacterial_db_kinds"]
        return pd.DataFrame(rows, columns=cols)


def peptide_class(r):
    """Ordered peptide-level specificity class (first match wins)."""
    if r["human_exact"]:
        return "exact_human_match"
    if r["contaminant_exact"]:
        return "exact_contaminant_match"
    if r.get("human_one_substitution"):
        return "one_substitution_from_human"
    if r.get("contaminant_one_substitution"):
        return "one_substitution_from_contaminant"
    if r["n_bacterial_records"] == 0:
        return "not_found_in_bacterial_reference"
    if r["n_bacterial_genera"] > 1:
        return "bacterial_multi_genus"
    if r["n_bacterial_genera"] == 0 or r.get("n_bacterial_records_without_genus", 0):
        # some bacterial record containing the peptide has no genus: genus specificity cannot be established
        return "bacterial_genus_unknown"
    return "bacterial_single_genus"


def _genus_specific(a):
    """Every bacterial record containing the peptide belongs to one (known) genus."""
    return a.n_bacterial_genera == 1 and not a.get("n_bacterial_records_without_genus", 0)


def _true(v):
    """True only for a real True value (None / NaN = not assessed)."""
    return v is not None and v == v and bool(v)


GROUP_CLASSES = [
    "not_bacterial",
    "entrapment_only",
    "contains_entrapment",
    "mixed_with_human_or_contaminant",
    "no_specific_peptide",
    "single_specific_peptide",
    "multi_peptide_taxonomically_ambiguous",
    "multi_peptide_genus_resolved",
]


def composition(roles):
    """Protein-group composition from the set of member roles."""
    if "unknown" in roles:
        return "contains_unknown_accession"
    if "bacterial" not in roles:
        if roles == {"entrapment"}:
            return "entrapment_only"
        if "entrapment" in roles:
            return "entrapment_mixed"
        return "host_or_contaminant_only"
    if roles == {"bacterial"}:
        return "bacterial_only"
    if "entrapment" in roles:
        return "bacterial_with_entrapment"
    return "bacterial_with_human_or_contaminant"


def add_row_roles(df, db):
    """Adds pid_roles (precursor-level, from protein_ids) and pg_composition (from protein_group)."""
    u = df["protein_ids"].drop_duplicates()
    m = {p: "+".join(sorted(db.roles_of_ids(p))) for p in u}
    df["pid_roles"] = df["protein_ids"].map(m).astype(object)
    ug = df["protein_group"].drop_duplicates()
    mg = {g: composition(db.roles_of_ids(g)) for g in ug}
    df["pg_composition"] = df["protein_group"].map(mg).astype(object)
    if len(df) == 0:  # keep string columns string-typed for empty reports (pandas 2.x .str accessor)
        df["pid_roles"] = pd.Series([], dtype=object)
        df["pg_composition"] = pd.Series([], dtype=object)
    return df


def classify_groups(df, ann, db, cfg):
    """df: filtered, decoy-free normalised rows with pid_roles / pg_composition. ann: peptide annotation.
    Returns (group table, peptide-to-group table)."""
    sc = cfg["specificity"]
    min_multi = int(sc["min_supporting_peptides_multi"])
    min_gs = int(sc["min_genus_specific_peptides_resolved"])
    block_1sub = bool(sc["one_substitution_blocks_support"])
    key = il if bool(sc["il_equivalent"]) else (lambda s: s)
    A = ann.set_index("peptide")
    sub = df[df.pg_composition.ne("host_or_contaminant_only")]
    pep_groups = df.groupby("peptide")["protein_group"].nunique()
    rows, prow = [], []
    for pg, g in sub.groupby("protein_group", sort=True):
        comp = g.pg_composition.iloc[0]
        genera, species = db.bacterial_taxa_of_ids(pg)
        kinds = db.kinds_of_ids(pg)
        # rows without a peptide sequence (missing Stripped.Sequence, protein-level pivot reports) carry no peptide
        # evidence and are never counted as peptides
        peps = sorted(set(p for p in g.peptide if isinstance(p, str) and p))
        eng_b = set(p for p in g.loc[g.pid_roles.eq("bacterial"), "peptide"] if isinstance(p, str) and p)
        supp, gen_spec, exact_h, near_h = [], [], [], []
        for p in peps:
            a = A.loc[p] if p in A.index else None
            is_eb = p in eng_b
            hx = bool(a is not None and (bool(a.human_exact) or bool(a.contaminant_exact)))
            n1 = bool(a is not None and (_true(a.human_one_substitution) or _true(a.contaminant_one_substitution)))
            if hx:
                exact_h.append(p)
            if n1:
                near_h.append(p)
            ok = is_eb and not hx and not (block_1sub and n1)
            if ok:
                supp.append(p)
                if a is not None and _genus_specific(a):
                    gen_spec.append(p)
            prow.append(dict(protein_group=pg, peptide=p, engine_bacterial_only=is_eb, exact_human_or_contaminant=hx,
                             one_substitution_from_human_or_contaminant=n1, supporting=ok,
                             n_protein_groups_in_report=int(pep_groups.get(p, 0)),
                             specificity_class=a.specificity_class if a is not None else "not_annotated",
                             bacterial_genera=a.bacterial_genera if a is not None else ""))
        absent = [p for p in eng_b if not (p in A.index and (A.loc[p].human_exact or A.loc[p].contaminant_exact))]
        # distinct peptide evidence: with I/L equivalence, sequences differing only by I/L are one peptide
        n_supp, n_gs = len({key(p) for p in supp}), len({key(p) for p in gen_spec})
        # peptide counts and classes pool all runs (experiment-wide); record the best single-run support as well so that
        # pooled multi-peptide support is never mistaken for multi-peptide support within one acquisition
        supp_set = set(supp)
        n_supp_run = max((len({key(p) for p in set(r.peptide) if p in supp_set}) for _, r in g.groupby("run")), default=0)
        lca = "unmapped" if not genera else ("multi_genus" if len(genera) > 1 else ("species" if len(species) == 1 else "genus"))
        if comp in ("entrapment_only", "entrapment_mixed", "bacterial_with_entrapment"):
            cls = "contains_entrapment" if comp != "entrapment_only" else "entrapment_only"
        elif comp == "contains_unknown_accession":
            cls = "not_bacterial"
        elif comp == "bacterial_with_human_or_contaminant":
            cls = "mixed_with_human_or_contaminant"
        elif not supp:
            cls = "no_specific_peptide"
        elif n_supp < min_multi:
            cls = "single_specific_peptide"
        elif n_gs >= min_gs and len({A.loc[p].bacterial_genera for p in gen_spec}) == 1:
            cls = "multi_peptide_genus_resolved"
        else:
            cls = "multi_peptide_taxonomically_ambiguous"
        q = g["q_precursor"].min()
        rows.append(dict(protein_group=pg, composition=comp, evidence_class=cls, genera="|".join(sorted(genera)),
                         n_genera=len(genera), species="|".join(sorted(species)), taxonomic_level=lca,
                         bacterial_db_kinds="|".join(sorted(kinds)), n_peptides=len(peps),
                         n_engine_bacterial_only_peptides=len(eng_b),
                         n_engine_bacterial_only_absent_from_human_contaminant=len(absent),
                         n_supporting_peptides=n_supp, n_supporting_peptides_max_single_run=n_supp_run,
                         n_genus_specific_supporting_peptides=n_gs,
                         n_exact_human_or_contaminant_peptides=len(exact_h), n_one_substitution_peptides=len(near_h),
                         n_shared_peptides=int(sum(pep_groups.get(p, 0) > 1 for p in peps)),
                         supporting_peptides=" ".join(supp), exact_match_peptides=" ".join(exact_h),
                         one_substitution_peptides=" ".join(near_h),
                         n_runs=int(g.run.nunique()), best_q_precursor=float(q) if q == q else np.nan,
                         best_q_pg_run=float(g.q_pg_run.min()) if g.q_pg_run.notna().any() else np.nan,
                         best_q_pg_global=float(g.q_pg_global.min()) if g.q_pg_global.notna().any() else np.nan))
    cols = ["protein_group", "composition", "evidence_class", "genera", "n_genera", "species", "taxonomic_level",
            "bacterial_db_kinds", "n_peptides", "n_engine_bacterial_only_peptides",
            "n_engine_bacterial_only_absent_from_human_contaminant", "n_supporting_peptides",
            "n_supporting_peptides_max_single_run", "n_genus_specific_supporting_peptides", "n_exact_human_or_contaminant_peptides", "n_one_substitution_peptides",
            "n_shared_peptides", "supporting_peptides", "exact_match_peptides", "one_substitution_peptides", "n_runs",
            "best_q_precursor", "best_q_pg_run", "best_q_pg_global"]
    G = pd.DataFrame(rows, columns=cols)
    PG = pd.DataFrame(prow, columns=["protein_group", "peptide", "engine_bacterial_only", "exact_human_or_contaminant",
                                     "one_substitution_from_human_or_contaminant", "supporting",
                                     "n_protein_groups_in_report", "specificity_class", "bacterial_genera"])
    return G, PG


def summary(G, PG):
    b = G[G.composition.eq("bacterial_only")]
    pb = PG[PG.protein_group.isin(set(b.protein_group))]
    return dict(
        n_groups_with_bacterial_or_entrapment_member=int(len(G)),
        n_bacterial_only_groups=int(len(b)),
        n_peptides_in_bacterial_only_groups=int(pb.peptide.nunique()),
        n_engine_bacterial_peptides_absent_from_human_contaminant_in_bacterial_only_groups=int(
            pb[pb.engine_bacterial_only & ~pb.exact_human_or_contaminant].peptide.nunique()),
        n_bacterial_only_groups_ge2_absent_peptides=int((b.n_engine_bacterial_only_absent_from_human_contaminant >= 2).sum()),
        n_bacterial_only_groups_ge2_supporting_peptides=int((b.n_supporting_peptides >= 2).sum()),
        evidence_class_counts={k: int(v) for k, v in G.evidence_class.value_counts().sort_index().items()},
        composition_counts={k: int(v) for k, v in G.composition.value_counts().sort_index().items()},
    )


def taxonomic_summary(G):
    rows = []
    b = G[G.composition.isin(["bacterial_only", "bacterial_with_human_or_contaminant"])]
    for _, r in b.iterrows():
        gl = r.genera.split("|") if r.genera else ["(unassigned)"]
        for gname in gl:
            rows.append(dict(genus=gname, ambiguous=len(gl) > 1, evidence_class=r.evidence_class))
    if not rows:
        return pd.DataFrame(columns=["genus", "n_groups", "n_groups_unambiguous", "n_multi_peptide_genus_resolved"])
    t = pd.DataFrame(rows)
    out = t.groupby("genus").agg(n_groups=("evidence_class", "size"),
                                 n_groups_unambiguous=("ambiguous", lambda x: int((~x).sum())),
                                 n_multi_peptide_genus_resolved=("evidence_class", lambda x: int((x == "multi_peptide_genus_resolved").sum())))
    return out.reset_index().sort_values(["n_groups", "genus"], ascending=[False, True])
