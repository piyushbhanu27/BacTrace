"""Count-based entrapment diagnostics. No FDP calibration or confidence bounds."""
import numpy as np
import pandas as pd

ASSUMPTIONS = [
    "Counts use rows assigned exclusively to bacterial or entrapment references after configured filters.",
    "Distinct identities are counted separately within each assignment class. Overlap is reported; the denominator counts class-unit pairs, not unique identities across classes.",
    "The observed entrapment fraction is descriptive, not a calibrated error estimate or proof of FDR control. Zero observed entrapments do not establish zero errors.",
    "Reference composition ratios describe theoretical sequence counts, not identification opportunities; they are not used to scale observed counts.",
    "Host, mixed, unknown and decoy assignments are excluded. Foreign-species controls depend on experimental design and do not establish exchangeability.",
]

def unit_class(pid_roles):
    """bacterial | entrapment | host | mixed (precursor-level, from the roles of all protein ids)."""
    roles = set(pid_roles.split("+"))
    if roles == {"bacterial"}:
        return "bacterial"
    if roles == {"entrapment"}:
        return "entrapment"
    if roles <= {"human", "contaminant"}:
        return "host"
    if "unknown" in roles:
        return "unknown"
    if roles & {"human", "contaminant"}:
        return "mixed_host"
    return "mixed_bacterial_entrapment"


def apply_filters(df, cfg):
    """Returns (filtered rows, filter record). Decoys removed first and counted."""
    f = cfg["filters"]
    rec = dict(rows_in=int(len(df)), decoy_rows_removed=int(df.decoy.sum()))
    d = df[~df.decoy]
    for col, key in (("q_precursor", "q_precursor_max"), ("q_precursor_global", "q_precursor_global_max"),
                     ("q_pg_run", "q_pg_run_max"), ("q_pg_global", "q_pg_global_max")):
        thr = f.get(key)
        if thr is None:
            continue
        if d[col].isna().all() and len(d):
            rec[f"{key}_not_applied"] = f"column {col} not available in this report"
            continue
        d = d[d[col] <= thr]
        rec[key] = thr
    # one row per precursor x run x protein assignment: repeated rows (exact duplicates, fragment-level exports) would
    # otherwise multiply the precursor's quantity in every signal sum. precursor_id distinguishes modified forms
    # (native id, else modified sequence + charge in native notation; see reports._precursor_identity), so distinct
    # modified precursors sharing a stripped sequence and charge are not duplicates, and one precursor written once with
    # and once without its native id is one precursor.
    dup = duplicated_precursor_rows(d)
    if dup.any():
        rec["duplicate_precursor_rows_removed"] = int(dup.sum())
        d = d[~dup]
    rec["rows_out"] = int(len(d))
    return d, rec


DUPLICATE_KEY = ["run", "precursor_id", "protein_group", "protein_ids"]


def duplicated_precursor_rows(d):
    """Rows repeating an earlier row's (run, precursor identity, protein assignment). Rows without a precursor identity
    (NaN) are never duplicates of each other: nothing shows that they are the same precursor."""
    if not len(d):
        return pd.Series([], dtype=bool)
    return d.duplicated(subset=DUPLICATE_KEY, keep="first") & d["precursor_id"].notna()


UNIT_KEYS = {"precursor_run": ["run", "precursor_id"], "precursor": ["precursor_id"],
             "peptide": ["peptide"], "protein_group": ["protein_group"]}
COUNT_COLUMNS = ["n_bacterial_target", "n_entrapment", "denominator", "n_conflicting_units",
                 "n_missing_identity_rows", "n_excluded_assignment_rows", "observed_entrapment_fraction"]

def _counts(rows, level):
    keys = UNIT_KEYS[level]
    roles = rows.pid_roles.map(unit_class)
    valid = roles.isin(["bacterial", "entrapment"])
    b = rows.loc[valid, keys].copy()
    b["assignment"] = roles[valid]
    good = b[keys].notna().all(axis=1) & b[keys].astype(str).apply(lambda x: x.str.strip().ne("")).all(axis=1)
    u = b.loc[good].drop_duplicates()
    t = set(u.loc[u.assignment.eq("bacterial"), keys].itertuples(index=False, name=None))
    e = set(u.loc[u.assignment.eq("entrapment"), keys].itertuples(index=False, name=None))
    n = len(t) + len(e)
    return dict(n_bacterial_target=len(t), n_entrapment=len(e), denominator=n,
                n_conflicting_units=len(t & e), n_missing_identity_rows=int((~good).sum()),
                n_excluded_assignment_rows=int((~valid).sum()), observed_entrapment_fraction=len(e)/n if n else np.nan)

def entrapment_assessment(rows_filtered, cfg):
    """Use only filtered, decoy-free observations."""
    f = rows_filtered.loc[~rows_filtered.decoy].copy()
    summary = pd.DataFrame([dict(set="as filtered (configured q thresholds)", level=level, **_counts(f, level))
                            for level in cfg["entrapment"]["levels"]], columns=["set", "level", *COUNT_COLUMNS])
    per_run = pd.DataFrame([dict(run=run, level="precursor (within run)", **_counts(g, "precursor"))
                            for run,g in f.groupby("run")], columns=["run", "level", *COUNT_COLUMNS])
    return summary, per_run

# ---------------------------------------------------------------------------------- cross-engine
def _run_peptide_quantity(rows):
    """Quantity per (run, peptide): each identified (run, precursor) once (largest quantity of its rows); a row without
    a precursor identity (NaN) is not dropped but adds its own quantity."""
    keys = ["run", "peptide"]
    ident = rows["precursor_id"].notna()
    q = rows[ident].groupby(keys + ["precursor_id"]).precursor_quantity.max().groupby(level=keys).sum()
    u = rows[~ident].groupby(keys).precursor_quantity.sum()
    return q.add(u, fill_value=0) if len(u) else q


def cross_engine(a, b, label_a="A", label_b="B"):
    """Peptide-level comparison of two normalised, filtered, decoy-free tables restricted to bacterial-assigned rows.
    Per-run detection agreement (percent, Cohen's kappa) over the union of peptides and common runs, and the
    Spearman correlation of log quantities for (run, peptide) pairs detected by both."""
    from scipy.stats import spearmanr
    pa, pb = set(a.peptide), set(b.peptide)
    runs = sorted(set(a.run) & set(b.run))
    res = dict(engine_a=label_a, engine_b=label_b, n_peptides_a=len(pa), n_peptides_b=len(pb), n_peptides_both=len(pa & pb),
               n_runs_common=len(runs))
    if not runs or not (pa | pb):
        res.update(percent_agreement=np.nan, cohen_kappa=np.nan, spearman_rho=np.nan, n_pairs_quantified=0)
        return res
    U = sorted(pa | pb)
    da = set(zip(a.run, a.peptide))
    db_ = set(zip(b.run, b.peptide))
    x = np.array([(r, p) in da for r in runs for p in U])
    y = np.array([(r, p) in db_ for r in runs for p in U])
    po = float(np.mean(x == y))
    pe = float(x.mean() * y.mean() + (1 - x.mean()) * (1 - y.mean()))
    kappa = (po - pe) / (1 - pe) if pe < 1 else np.nan
    # each (run, precursor) contributes its quantity once, also when it is assigned to several bacterial groups
    qa, qb = _run_peptide_quantity(a), _run_peptide_quantity(b)
    j = pd.concat([qa.rename("a"), qb.rename("b")], axis=1, join="inner").dropna()
    j = j[(j.a > 0) & (j.b > 0)]
    rho = float(spearmanr(j.a, j.b)[0]) if len(j) >= 3 else np.nan
    res.update(percent_agreement=po, cohen_kappa=kappa, spearman_rho=rho, n_pairs_quantified=int(len(j)))
    return res
