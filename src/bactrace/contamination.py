"""Module 5: contamination-aware interpretation and technical QC.

Outputs are EVIDENCE FLAGS, never verdicts. A genus appearing in a contaminant list shows only that the genus
has been reported as a reagent/laboratory contaminant; detection in a blank, association with acquisition order
or with proteome depth are further pieces of evidence that the user must interpret.
"""
import json
import os
from importlib import resources

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from .errors import ConfigError


# Code-side registry of list / synonym-table status. The packaged list files of earlier versions
# (salter2014_table1_v1, extended_reagent_list_v1, genus_synonyms_v1) are byte-identical to the validated release
# candidate (commit c9368fd), and tests pin their SHA-256. Their own "status" text is therefore historical; the status
# that applies now, with any correction of that text, is recorded here and shown by `bactrace list-contaminant-lists`.
# Selection and flagging are unaffected.
LIST_REGISTRY = {
    "salter2014_table1_v1": dict(
        status="SUPERSEDED-BUT-REPRODUCIBLE", superseded_by="salter2014_table1_v2",
        note=("differs from published Table 1: includes Geobacillus and Staphylococcus (not in Table 1); lacks "
              "Abiotrophia, Brevibacillus, Brochothrix, Facklamia, Streptococcus")),
    "extended_reagent_list_v1": dict(status="SUPERSEDED-BUT-REPRODUCIBLE", superseded_by="extended_reagent_list_v2"),
    "genus_synonyms_v1": dict(status="SUPERSEDED-BUT-REPRODUCIBLE", superseded_by="genus_synonyms_v2"),
}


def list_status(list_id, file_status=""):
    """Status shown to users: the registry entry if there is one, else the status text in the list file."""
    r = LIST_REGISTRY.get(list_id)
    if r is None:
        return file_status
    note = f"; {r['note']}" if r.get("note") else ""
    return (f"{r['status']} (superseded by {r['superseded_by']}{note}; kept so that earlier results can be "
            "reproduced; see docs/contaminant_lists.md)")


def available_synonym_tables():
    d = resources.files("bactrace").joinpath("data", "contaminant_genera")
    out = {}
    for f in sorted(d.iterdir(), key=lambda t: t.name):
        if f.name.endswith(".json"):
            j = json.loads(f.read_text())
            if "synonyms" in j:
                out[j["list_id"]] = j
    return out


def available_lists():
    d = resources.files("bactrace").joinpath("data", "contaminant_genera")
    out = {}
    for f in sorted(d.iterdir(), key=lambda t: t.name):   # Traversables (e.g. zipfile.Path) are not orderable
        if f.name.endswith(".json"):
            j = json.loads(f.read_text())
            if "genera" in j:
                out[j["list_id"]] = j
    return out


def load_list(list_id_or_path):
    if os.path.isfile(str(list_id_or_path)):
        with open(list_id_or_path) as fh:
            j = json.load(fh)
        for k in ("list_id", "label", "genera"):
            if k not in j:
                raise ConfigError(f"{list_id_or_path}: contaminant list needs keys list_id, label, genera")
        return j
    L = available_lists()
    if list_id_or_path not in L:
        raise ConfigError(f"unknown contaminant list '{list_id_or_path}'; available: {sorted(L)}")
    return L[list_id_or_path]


class GenusFlagger:
    """Ordered contaminant lists plus synonyms. flag(genera) -> (kind none|partial|all, label string).

    Genus names are matched case-insensitively (the lists and the synonym table are keyed by case-folded name);
    canonical_genera() returns the spelling used in the list."""

    def __init__(self, list_ids, synonym_id=None, apply_all_synonyms=False):
        self.lists = [load_list(x) for x in list_ids]
        self._canon = []        # per list: case-folded genus -> spelling in the list (first occurrence wins)
        for l in self.lists:
            m = {}
            for g in l["genera"]:
                m.setdefault(g.casefold(), g)
            self._canon.append(m)
        self.syn = {}
        self.synonym_id = synonym_id
        if synonym_id:
            s = load_list_synonyms(synonym_id)
            for e in s["synonyms"]:
                if e["apply_by_default"] or apply_all_synonyms:
                    self.syn[e["current"].casefold()] = e
        self.versions = {l["list_id"]: l.get("version", "") for l in self.lists}

    def _match(self, g):
        """(flag label, canonical genus spelling from the list), or ("", "") when the genus is not listed."""
        k = g.casefold()
        for l, canon in zip(self.lists, self._canon):
            if k in canon:
                return l["label"], canon[k]
        e = self.syn.get(k)
        if e is not None:
            kl = e["listed_as"].casefold()
            for l, canon in zip(self.lists, self._canon):
                if kl in canon:
                    return e["flag_label"], canon[kl]
        return "", ""

    def genus_label(self, g):
        return self._match(g)[0]

    def canonical_genera(self, genera):
        """Spellings, as written in the contaminant list, of the listed genera among `genera` (input order, no repeats;
        a genus matched through a synonym is reported under the name used in the list)."""
        out = []
        for g in genera:
            if g:
                c = self._match(g)[1]
                if c and c not in out:
                    out.append(c)
        return out

    def flag(self, genera):
        gs = [g for g in genera if g]
        if not gs:
            return "none", ""
        labs = [self.genus_label(g) for g in gs]
        listed = [x for x in labs if x]
        if not listed:
            return "none", ""
        kind = "all" if len(listed) == len(gs) else "partial"
        lab = ",".join(sorted(set(listed)))
        return kind, (lab if kind == "all" else "partial:" + lab)


def load_list_synonyms(sid):
    if os.path.isfile(str(sid)):
        with open(sid) as fh:
            return json.load(fh)
    d = resources.files("bactrace").joinpath("data", "contaminant_genera", f"{sid}.json")
    if not d.is_file():
        raise ConfigError(f"unknown synonym table '{sid}'")
    return json.loads(d.read_text())


def flagger_from_config(cfg):
    c = cfg["contamination"]
    return GenusFlagger(c["lists"], c.get("synonyms"), c.get("apply_all_synonyms", False))


def flag_table(df, genus_col, flagger, sep="|", canonical_column=False):
    """Adds contaminant_flag_kind and contaminant_flag columns to a copy of df. With canonical_column, also adds
    contaminant_genus_canonical: the listed genera among the row's genera, spelled as in the contaminant list and
    joined by `sep` (empty if none is listed)."""
    out = df.copy()
    gl = [[g for g in str(x).split(sep)] if isinstance(x, str) else [] for x in out[genus_col]]
    res = [flagger.flag(g) for g in gl]
    out["contaminant_flag_kind"] = [r[0] for r in res]
    out["contaminant_flag"] = [r[1] for r in res]
    if canonical_column:
        out["contaminant_genus_canonical"] = [sep.join(flagger.canonical_genera(g)) for g in gl]
    return out


# ------------------------------------------------------------------------------ run-level QC
def signal_by_run(rows, level="precursor"):
    """Summed quantity per run. level 'precursor': sum of precursor quantities, each (run, precursor_id) counted once
    even when the precursor has several rows (one per protein-group / protein assignment); if those rows disagree, the
    largest quantity is used. 'protein_group': sum over protein groups of the (run-level) protein-group quantity, each
    group counted once per run.
    Rows without a precursor identity (precursor_id NaN: no native id, no modified and no stripped sequence; see
    reports._precursor_identity) cannot be matched to other rows: each such row adds its own quantity to the run
    total (as before the precursor-identity fix) instead of being dropped as a NaN group key."""
    if level == "protein_group":
        return rows.groupby(["run", "protein_group"])["pg_quantity"].max().groupby("run").sum()
    ident = rows["precursor_id"].notna()
    per_precursor = (rows[ident].groupby(["run", "precursor_id"])["precursor_quantity"].max()
                     .groupby(level="run").sum())
    unidentified = rows[~ident].groupby("run")["precursor_quantity"].sum()
    out = per_precursor.add(unidentified, fill_value=0) if len(unidentified) else per_precursor
    out.index.name = "run"
    return out


def run_qc(rows_all, rows_bact, meta, level="precursor"):
    """Per-run QC: depth (precursors identified), bacterial signal, relative bacterial signal fraction.
    rows_all: filtered, decoy-free rows (all classes); rows_bact: subset assigned to bacterial-only protein ids.
    Runs in the metadata without rows IN THE REPORT are reported as missing (NOT zero). A run that is present in the
    report but has no row left after decoy removal and q filtering was acquired: it is MEASURED with zero
    identifications (acquisition state is taken from the unfiltered report, column meta.in_report)."""
    tot = rows_all.groupby("run").agg(n_precursors=("precursor_id", "nunique"), n_protein_groups=("protein_group", "nunique"))
    tot["total_quantity"] = signal_by_run(rows_all, level)
    bac = rows_bact.groupby("run").agg(n_bacterial_precursors=("precursor_id", "nunique"),
                                       n_bacterial_groups=("protein_group", "nunique"))
    bac["bacterial_quantity"] = signal_by_run(rows_bact, level)
    q = meta.set_index("run")[["sample_id", "group", "block", "acq_order", "is_blank"]].join(tot).join(bac)
    if "in_report" in meta.columns:
        measured = meta.set_index("run")["in_report"].reindex(q.index).fillna(False).astype(bool)
    else:  # metadata not reconciled with the report: fall back to the presence of filtered rows
        measured = q.n_precursors.notna()
    q["acquisition_state"] = np.where(measured, "MEASURED", "MISSING_ACQUISITION")
    for c in ("n_precursors", "n_protein_groups", "total_quantity", "n_bacterial_precursors", "n_bacterial_groups",
              "bacterial_quantity"):
        q[c] = q[c].where(q.acquisition_state == "MISSING_ACQUISITION", q[c].fillna(0))
    q["bacterial_signal_fraction"] = q.bacterial_quantity / q.total_quantity
    q["zero_bacterial_signal"] = (q.acquisition_state == "MEASURED") & (q.bacterial_quantity.fillna(0) == 0)
    return q.reset_index()


def order_depth_diagnostics(qc):
    """Spearman associations of bacterial signal with acquisition order and proteome depth (samples only)."""
    s = qc[(qc.acquisition_state == "MEASURED") & (~qc.is_blank)]
    rows = []
    for y in ("bacterial_signal_fraction", "n_bacterial_groups"):
        for x in ("acq_order", "n_precursors"):
            d = s[[x, y]].dropna()
            if len(d) >= 4 and d[x].nunique() > 1 and d[y].nunique() > 1:
                rho, p = spearmanr(d[x], d[y])
            else:
                rho, p = np.nan, np.nan
            rows.append(dict(outcome=y, predictor=x, n_runs=int(len(d)), spearman_rho=rho, p_value=p,
                             interpretation_flag=("association_with_" + ("acquisition_order" if x == "acq_order" else "proteome_depth"))
                             if (p == p and p < 0.05) else ""))
    if s.block.ne("").any():
        for blk, g in s.groupby("block"):
            rows.append(dict(outcome="bacterial_signal_fraction", predictor=f"block={blk} median", n_runs=int(len(g)),
                             spearman_rho=np.nan, p_value=np.nan, interpretation_flag="",
                             median_value=float(g.bacterial_signal_fraction.median()) if len(g) else np.nan))
    return pd.DataFrame(rows)


def blank_comparison(rows_bact, meta, quantity="precursor_quantity"):  # noqa: D401
    """Per bacterial protein group: detection in blank runs vs samples, with maximum blank and median sample quantity.
    n_blank_runs counts MEASURED blanks only (blank runs listed in the metadata but absent from the report are missing
    acquisitions, not blanks without detection)."""
    measured = meta.in_report if "in_report" in meta.columns else True
    blanks = set(meta.loc[meta.is_blank & measured, "run"])
    cols = ["protein_group", "n_blank_runs_detected", "n_blank_runs", "n_sample_runs_detected", "max_blank_quantity",
            "median_sample_quantity", "blank_to_sample_ratio", "detected_in_blank"]
    if rows_bact.empty:
        return pd.DataFrame(columns=cols)
    # a protein-group quantity is repeated on every precursor row of the group: take it once per group and run
    q = rows_bact.groupby(["protein_group", "run"])[quantity].agg("max" if quantity == "pg_quantity" else "sum").reset_index()
    q["blank"] = q.run.isin(blanks)
    out = []
    for pg, g in q.groupby("protein_group"):
        b, s = g[g.blank], g[~g.blank]
        mb = float(b[quantity].max()) if len(b) else np.nan
        ms = float(s[quantity].median()) if len(s) else np.nan
        out.append(dict(protein_group=pg, n_blank_runs_detected=int(len(b)), n_blank_runs=len(blanks),
                        n_sample_runs_detected=int(len(s)), max_blank_quantity=mb, median_sample_quantity=ms,
                        blank_to_sample_ratio=(mb / ms) if (len(b) and ms and ms == ms) else np.nan,
                        detected_in_blank=bool(len(b))))
    return pd.DataFrame(out, columns=cols)


def missingness(rows_bact, meta, group_col="group"):
    """Per protein group detection counts per group label among measured sample runs."""
    samples = meta[(~meta.is_blank) & meta.in_report] if "in_report" in meta else meta[~meta.is_blank]
    gmap = samples.set_index("run")[group_col].to_dict()
    gsize = samples[group_col].value_counts().to_dict()
    det = rows_bact[rows_bact.run.isin(gmap)].groupby("protein_group").run.apply(lambda r: set(r))
    rows = []
    for pg, rs in det.items():
        r = dict(protein_group=pg, n_runs_detected=len(rs), n_sample_runs=len(samples))
        for gl, n in sorted(gsize.items()):
            k = sum(1 for x in rs if gmap[x] == gl)
            r[f"detected_{gl or 'all'}"] = k
            r[f"n_{gl or 'all'}"] = n
        r["fraction_missing"] = 1 - len(rs) / len(samples) if len(samples) else np.nan
        rows.append(r)
    return pd.DataFrame(rows)
