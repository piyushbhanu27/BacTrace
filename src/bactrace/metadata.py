"""Sample and acquisition metadata.

Required column: run (must equal the search-engine run name without extension).
Optional columns: sample_id, group, block, acq_order, is_blank, instrument, plus any numeric covariates named in
the configuration (stats.covariates). Group labels are free text; nothing about any particular study is assumed.
"""
import pandas as pd

from .errors import InputValidationError
from .reports import norm_run

TRUE = {"1", "true", "yes", "y", "blank", "t"}


def read_metadata(path, cfg=None):
    import os
    if not os.path.isfile(path):
        raise InputValidationError(f"metadata file not found: {path}")
    try:
        t = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except ValueError as e:   # includes pandas EmptyDataError / ParserError
        raise InputValidationError(f"{path}: cannot be read as a tab-separated metadata table ({e})")
    if "run" not in t.columns:
        raise InputValidationError(f"{path}: metadata needs a 'run' column; found {list(t.columns)}")
    t["run"] = t["run"].map(norm_run)
    if t.run.eq("").any():
        raise InputValidationError(f"{path}: empty run name in metadata")
    if t.run.duplicated().any():
        raise InputValidationError(f"{path}: duplicated run(s) {sorted(t.run[t.run.duplicated()].unique())[:5]}")
    if "sample_id" not in t.columns:
        t["sample_id"] = t["run"]
    if "is_blank" in t.columns:
        t["is_blank"] = t["is_blank"].str.strip().str.lower().isin(TRUE)
    else:
        t["is_blank"] = False
    if "group" not in t.columns:
        t["group"] = ""
    if "block" not in t.columns:
        t["block"] = ""
    if "acq_order" in t.columns:
        bad = t.acq_order.ne("") & pd.to_numeric(t.acq_order, errors="coerce").isna()
        if bad.any():
            raise InputValidationError(f"{path}: acq_order must be numeric; bad values {t.acq_order[bad].tolist()[:5]}")
        t["acq_order"] = pd.to_numeric(t.acq_order, errors="coerce")
    else:
        t["acq_order"] = float("nan")
    if cfg is not None:
        for c in cfg.get("stats", {}).get("covariates", []):
            if c not in ("depth", "block", "acq_order") and c not in t.columns:
                raise InputValidationError(f"{path}: covariate '{c}' named in the config is not a metadata column")
    return t


def metadata_from_report(runs):
    """Minimal metadata when none is supplied: every run is a sample, no groups, no blanks."""
    runs = sorted(set(runs))
    return pd.DataFrame(dict(run=runs, sample_id=runs, group="", block="", acq_order=float("nan"), is_blank=False))


def reconcile(meta, report_runs):
    """Returns (meta restricted to report runs, notes). Runs in metadata but absent from the report are kept and marked
    as missing acquisitions (they are NOT zero); runs in the report but not in the metadata are an error."""
    rr = set(report_runs)
    extra = sorted(rr - set(meta.run))
    if extra:
        raise InputValidationError(f"{len(extra)} run(s) in the report are not in the metadata, e.g. {extra[:5]}")
    meta = meta.copy()
    meta["in_report"] = meta.run.isin(rr)
    notes = []
    miss = meta[~meta.in_report]
    if len(miss):
        notes.append(f"{len(miss)} metadata run(s) have no rows in the report (treated as MISSING, not as zero): {miss.run.tolist()[:5]}")
    return meta, notes
