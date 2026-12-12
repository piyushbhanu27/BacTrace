"""Module 1: search-engine report readers.

Every supported format is converted to ONE normalised long table (one row per precursor x run):

  run, protein_group, protein_ids, peptide, modified_peptide, charge, precursor_id, decoy,
  q_precursor, q_precursor_global, q_pg_run, q_pg_global, precursor_quantity, pg_quantity, engine

Missing optional columns become NaN and are listed in the validation notes; missing REQUIRED columns raise
InputValidationError with the list of columns that were found. Tested formats:
  diann      DIA-NN main report (report.parquet of DIA-NN >= 1.9 / 2.x, or report.tsv)
  spectronaut  Spectronaut long-format (normal) report TSV exported with precursor-level columns
  spectronaut_pg_pivot  Spectronaut protein-group pivot report (quantification only; no peptide evidence)
"""
import os
import re

import numpy as np
import pandas as pd

from .errors import InputValidationError

NORMALISED = ["run", "protein_group", "protein_ids", "peptide", "modified_peptide", "charge", "precursor_id", "decoy",
              "q_precursor", "q_precursor_global", "q_pg_run", "q_pg_global", "precursor_quantity", "pg_quantity"]

DIANN_MAP = {
    "run": ["Run", "File.Name"],
    "protein_group": ["Protein.Group"],
    "protein_ids": ["Protein.Ids", "Protein.Group"],
    "peptide": ["Stripped.Sequence"],
    "modified_peptide": ["Modified.Sequence"],
    "charge": ["Precursor.Charge"],
    "precursor_id": ["Precursor.Id"],
    "decoy": ["Decoy"],
    "q_precursor": ["Q.Value"],
    "q_precursor_global": ["Global.Q.Value"],
    "q_pg_run": ["PG.Q.Value"],
    "q_pg_global": ["Global.PG.Q.Value"],
    "precursor_quantity": ["Precursor.Normalised", "Precursor.Quantity"],
    "pg_quantity": ["PG.MaxLFQ", "PG.Normalised", "PG.Quantity"],
}
DIANN_REQUIRED = ["run", "protein_group", "peptide", "q_precursor"]

SPECTRONAUT_MAP = {
    "run": ["R.FileName", "R.Raw File Name", "R.Label"],
    "protein_group": ["PG.ProteinAccessions", "PG.ProteinGroups"],
    "protein_ids": ["PG.ProteinAccessions", "PG.ProteinGroups"],
    "peptide": ["PEP.StrippedSequence"],
    "modified_peptide": ["EG.ModifiedSequence", "EG.ModifiedPeptide", "EG.PrecursorId"],
    "charge": ["FG.Charge"],
    "precursor_id": ["EG.PrecursorId", "FG.Id"],
    "decoy": ["EG.IsDecoy"],
    "q_precursor": ["EG.Qvalue", "FG.Qvalue"],
    "q_precursor_global": ["EG.GlobalPrecursorQvalue", "EG.Global Qvalue"],
    "q_pg_run": ["PG.QValue (Run-Wise)", "PG.Qvalue (Run-Wise)", "PG.RunWiseQvalue"],
    "q_pg_global": ["PG.Qvalue", "PG.QValue", "PG.QValue (Experiment-Wide)"],
    "precursor_quantity": ["EG.TotalQuantity (Settings)", "FG.Quantity", "FG.MS2Quantity"],
    "pg_quantity": ["PG.Quantity", "PG.MS2Quantity"],
}
SPECTRONAUT_REQUIRED = ["run", "protein_group"]

_MOD = re.compile(r"\[[^\]]*\]|\([^)]*\)|\{[^}]*\}")


def strip_sequence(s):
    """Stripped amino-acid sequence from a modified sequence / precursor id in DIA-NN or Spectronaut notation:
    '_PEPT[Phospho (STY)]IDEK_.2' -> 'PEPTIDEK'; 'PEPC(UniMod:4)K2' -> 'PEPCK'."""
    if s is None or (isinstance(s, float) and s != s):
        return ""
    s = str(s)
    s = re.sub(r"\.\d+$", "", s)          # Spectronaut '.charge'
    s = _MOD.sub("", s)
    s = re.sub(r"\d+$", "", s)            # DIA-NN precursor id 'PEPTIDEK2'
    return re.sub(r"[^A-Z]", "", s.upper())


def norm_run(r):
    """Run name without directory and acquisition extension (.d, .raw, .mzML, .wiff, .dia)."""
    r = str(r).replace("\\", "/").split("/")[-1]
    return re.sub(r"\.(d|raw|mzML|mzml|wiff|wiff2|dia)$", "", r)


def _read_parquet(path, columns=None):
    """Parquet schema (columns=None) or table. A corrupt or non-parquet file is an input error, not a traceback."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    try:
        if columns is None:
            return list(pq.ParquetFile(path).schema_arrow.names)
        return pq.read_table(path, columns=columns).to_pandas()
    except (pa.ArrowException, OSError) as e:
        raise InputValidationError(f"{path}: not a readable parquet file ({type(e).__name__}: {e})")


def _read_header(path):
    if str(path).endswith(".parquet"):
        return _read_parquet(path)
    with open(path, "rt", encoding="utf-8", errors="replace") as fh:
        line = fh.readline().rstrip("\n").rstrip("\r")
    if "\t" in line:
        return line.split("\t")
    if "," in line:
        return [c.strip('"') for c in line.split(",")]
    return [line]


def detect_format(path):
    cols = set(_read_header(path))
    if {"Precursor.Id", "Protein.Group"} <= cols or {"Stripped.Sequence", "Q.Value"} <= cols:
        return "diann"
    if "R.FileName" in cols and ("PEP.StrippedSequence" in cols or "EG.PrecursorId" in cols or "EG.ModifiedSequence" in cols):
        return "spectronaut"
    if "PG.ProteinAccessions" in cols and any(c.endswith(".PG.Quantity") for c in cols):
        return "spectronaut_pg_pivot"
    raise InputValidationError(
        f"{path}: cannot recognise the report format. Expected a DIA-NN main report (columns Run, Precursor.Id, "
        f"Protein.Group, Stripped.Sequence, Q.Value ...) or a Spectronaut long report (R.FileName, PG.ProteinAccessions, "
        f"PEP.StrippedSequence, EG.Qvalue ...). First columns found: {sorted(cols)[:12]}")


def _resolve(cols, mapping, required, path, fmt):
    pick, missing = {}, []
    for k, cands in mapping.items():
        c = next((c for c in cands if c in cols), None)
        if c is None:
            if k in required:
                missing.append(f"{k} (one of {cands})")
        else:
            pick[k] = c
    if missing:
        raise InputValidationError(f"{path}: {fmt} report lacks required column(s): {missing}")
    return pick


def _to_float(x):
    if x.dtype == object or str(x.dtype).startswith("str") or str(x.dtype) == "string":
        x = x.astype(str).str.replace(",", ".", regex=False).replace({"NaN": None, "": None, "Filtered": None, "nan": None})
    return pd.to_numeric(x, errors="coerce").astype(float)


_MISSING_TOKENS = {"", "nan", "NaN", "NA", "Filtered", "None", "<NA>"}


def _note_unparsable(raw, parsed, name, notes):
    """Record text values that are not a recognised missing-value token but could not be read as numbers."""
    if not (raw.dtype == object or str(raw.dtype).startswith("str") or str(raw.dtype) == "string"):
        return
    s = raw.astype(str).str.strip()
    bad = raw.notna() & ~s.isin(_MISSING_TOKENS) & parsed.isna()
    if bad.any():
        notes.append(f"{int(bad.sum())} non-numeric value(s) in '{name}' read as missing (NaN), e.g. {s[bad].iloc[0]!r}")


def _to_bool(x):
    if x.dtype == bool:
        return x
    s = x.astype(str).str.strip().str.lower()
    return s.isin(["1", "true", "1.0", "yes"])


STRIPPED_FALLBACK_NOTE = ("precursor identity of {n} row(s) is stripped sequence + charge (no native precursor id and "
                          "no modified sequence): precursor identity then cannot distinguish modified variants of one "
                          "peptide at one charge")


def _native_id_columns(cols, fmt):
    """Native precursor-identifier columns present in the report, in order of preference."""
    m = {"diann": DIANN_MAP, "spectronaut": SPECTRONAUT_MAP}.get(fmt)
    return [c for c in m["precursor_id"] if c in cols] if m else []


def _present(s):
    """True where a value is non-null and not empty."""
    return s.notna() & ~s.astype(str).str.strip().isin(["", "nan", "NaN", "None", "<NA>"])


MISSING_CHARGE_TOKEN = "?"

# Separator between modified sequence and charge in the NATIVE precursor id of each format, so that the fallback
# identity of a row with a blank native id equals the native id of the same precursor on another row:
#   DIA-NN      Precursor.Id = Modified.Sequence + charge             'AAAAM(UniMod:35)AAK' + '2' -> 'AAAAM(UniMod:35)AAK2'
#   Spectronaut EG.PrecursorId / FG.Id = EG.ModifiedSequence + '.' + charge
#                                                                     '_AAAAM[Oxidation (M)]AAK_' + '.2'
NATIVE_CHARGE_SEPARATOR = {"diann": "", "spectronaut": "."}


def charge_tokens(charge):
    """Charge as an identity token, independent of the pandas version and of the column dtype (text '2', '2.0',
    integer or float 2.0 all give '2'). A missing, unparseable or non-integer charge gives MISSING_CHARGE_TOKEN, so an
    identity never becomes NaN (pandas 3) or contains 'nan' (pandas 2) through string concatenation."""
    s = pd.Series(charge, copy=False)
    if s.dtype == object or str(s.dtype).startswith("str") or str(s.dtype) == "string":
        s = s.astype(object).where(s.notna(), None).map(lambda x: x.strip() if isinstance(x, str) else x)
    num = pd.to_numeric(s, errors="coerce").astype(float)
    ok = num.notna() & np.isfinite(num) & (num == np.round(num))
    as_int = num.where(ok).astype("Int64")
    return pd.Series([MISSING_CHARGE_TOKEN if v is pd.NA else str(int(v)) for v in as_int], index=s.index, dtype=object)


def _concat(a, sep, b):
    """Element-wise a + sep + b on Python strings (no pandas string semantics involved)."""
    return pd.Series([f"{x}{sep}{y}" for x, y in zip(a, b)], index=a.index, dtype=object)


def _precursor_identity(df, cols, fmt, out, notes):
    """Per-row precursor identity (run is kept as a separate key everywhere):
    1. the first non-empty native precursor identifier (DIA-NN Precursor.Id; Spectronaut EG.PrecursorId, then FG.Id);
    2. otherwise the modified peptide sequence + charge, written in the notation of the native id of the format
       (NATIVE_CHARGE_SEPARATOR), so that one precursor gets one identity whether or not its native id is blank;
    3. otherwise (no modification information for the row) the stripped sequence + charge, with a note, because
       distinct modified precursors of one peptide at one charge are then indistinguishable;
    4. otherwise (no native id, no modified and no stripped sequence) no identity (NaN): such rows are kept and each is
       counted separately in run totals (see contamination.signal_by_run), with a note.
    A missing or unparseable charge is the token '?' (charge_tokens). Every row is counted in exactly one note.
    `out` holds the raw charge and the normalised peptide / modified_peptide columns."""
    charge = charge_tokens(out["charge"])
    sep = NATIVE_CHARGE_SEPARATOR.get(fmt, "")
    pid = pd.Series(np.nan, index=out.index, dtype=object)
    has_native = pd.Series(False, index=out.index)
    for c in _native_id_columns(cols, fmt):
        v = df[c]
        take = ~has_native & _present(v)
        pid = pid.where(~take, v.astype(object).map(str))
        has_native = has_native | take
    has_mod = _present(out["modified_peptide"])
    has_pep = _present(out["peptide"])
    use_mod = ~has_native & has_mod
    use_stripped = ~has_native & ~has_mod & has_pep
    unidentified = ~has_native & ~has_mod & ~has_pep
    mod_id = _concat(out["modified_peptide"], sep, charge)
    pid = pid.where(~use_mod, mod_id)
    pid = pid.where(~use_stripped, _concat(out["peptide"], "", charge))
    if use_mod.any():
        notes.append(f"precursor identity of {int(use_mod.sum())} row(s) is modified sequence + charge "
                     "(no native precursor id)")
        # the native notation is derived from the format; report rows of this file that contradict it
        both = has_native & has_mod
        n_diff = int((pid[both] != mod_id[both]).sum()) if both.any() else 0
        if n_diff:
            notes.append(f"{n_diff} row(s) have a native precursor id that differs from modified sequence + charge in "
                         "native notation: a precursor whose native id is blank on some rows may then get two "
                         "identities")
    if use_stripped.any():
        notes.append(STRIPPED_FALLBACK_NOTE.format(n=int(use_stripped.sum())))
    if unidentified.any():
        notes.append(f"precursor identity of {int(unidentified.sum())} row(s) cannot be formed (no native precursor "
                     "id, no modified and no stripped sequence): each such row is kept and counted separately in "
                     "the run totals")
    n_q = int(((use_mod | use_stripped) & charge.eq(MISSING_CHARGE_TOKEN)).sum())
    if n_q:
        notes.append(f"missing or non-integer charge written as '{MISSING_CHARGE_TOKEN}' in the precursor identity of "
                     f"{n_q} row(s)")
    return pid


def read_report(path, fmt="auto", run_filter=None):
    """Read a report into the normalised long table. Returns (DataFrame, notes)."""
    if not os.path.isfile(path):
        raise InputValidationError(f"report not found: {path}")
    if fmt == "auto":
        fmt = detect_format(path)
    notes = [f"format: {fmt}"]
    cols = _read_header(path)
    if fmt == "diann":
        pick = _resolve(cols, DIANN_MAP, DIANN_REQUIRED, path, fmt)
    elif fmt == "spectronaut":
        pick = _resolve(cols, SPECTRONAUT_MAP, SPECTRONAUT_REQUIRED, path, fmt)
        if "peptide" not in pick and "modified_peptide" not in pick:
            raise InputValidationError(f"{path}: Spectronaut report has neither PEP.StrippedSequence nor a modified "
                                       "sequence / precursor id column; export a precursor-level (long) report")
    elif fmt == "spectronaut_pg_pivot":
        return _read_pivot(path, cols, notes)
    else:
        raise InputValidationError(f"unknown report format {fmt}")
    use = sorted(set(pick.values()) | set(_native_id_columns(cols, fmt)))
    if str(path).endswith(".parquet"):
        df = _read_parquet(path, use)
    else:
        with open(path, "rt", encoding="utf-8", errors="replace") as fh:
            first = fh.readline()
        if "\t" not in first:
            raise InputValidationError(f"{path}: the report must be tab-separated (TSV) or parquet; the header line "
                                       "contains no tab character")
        try:
            df = pd.read_csv(path, sep="\t", usecols=use, dtype=str, quoting=3, keep_default_na=False, na_values=[""])
        except ValueError as e:   # includes pandas ParserError / EmptyDataError
            raise InputValidationError(f"{path}: cannot be read as a tab-separated report ({e})")
    if len(df) == 0:
        notes.append("report has 0 rows")
    out = pd.DataFrame(index=df.index)
    for k in NORMALISED:
        if k in pick:
            out[k] = df[pick[k]]
        else:
            out[k] = np.nan
            if k != "precursor_id":   # always built below; _precursor_identity notes how
                notes.append(f"optional field '{k}' not present (NaN)")
    out["run"] = out["run"].map(norm_run)
    for k in ("protein_group", "protein_ids"):
        out[k] = out[k].astype(object).where(out[k].notna(), "").astype(str)
    if "peptide" not in pick:
        out["peptide"] = out["modified_peptide"].map(strip_sequence)
        notes.append("peptide derived from modified sequence / precursor id")
    else:
        out["peptide"] = out["peptide"].map(strip_sequence)
    out["precursor_id"] = _precursor_identity(df, cols, fmt, out, notes)
    for k in ("q_precursor", "q_precursor_global", "q_pg_run", "q_pg_global", "precursor_quantity", "pg_quantity", "charge"):
        raw = out[k]
        out[k] = _to_float(raw)
        _note_unparsable(raw, out[k], k, notes)
    if "decoy" in pick:
        out["decoy"] = _to_bool(out["decoy"])
    else:
        out["decoy"] = False
        notes.append("no decoy column: all rows treated as targets (DIA-NN reports decoys only with --report-decoys)")
    if fmt == "spectronaut":
        out["protein_group"] = out["protein_group"].str.replace(r"\s*;\s*", ";", regex=True)
        out["protein_ids"] = out["protein_ids"].str.replace(r"\s*;\s*", ";", regex=True)
    out["engine"] = fmt
    if run_filter is not None:
        out = out[out.run.isin(run_filter)]
    n_dec = int(out.decoy.sum())
    if n_dec:
        notes.append(f"{n_dec} decoy rows present; they are EXCLUDED from target/entrapment counts")
    return out.reset_index(drop=True), notes


def _read_pivot(path, cols, notes):
    qcols = [c for c in cols if c.endswith(".PG.Quantity")]
    df = pd.read_csv(path, sep="\t", dtype=str, usecols=["PG.ProteinAccessions"] + qcols, quoting=3)
    long = df.melt(id_vars=["PG.ProteinAccessions"], var_name="col", value_name="pg_quantity")
    long["run"] = long["col"].str.replace(r"^\[\d+\]\s*", "", regex=True).str.replace(".PG.Quantity", "", regex=False).map(norm_run)
    out = pd.DataFrame(dict(run=long.run, protein_group=long["PG.ProteinAccessions"].str.replace(r"\s*;\s*", ";", regex=True),
                            protein_ids=long["PG.ProteinAccessions"].str.replace(r"\s*;\s*", ";", regex=True)))
    for k in ("peptide", "modified_peptide", "precursor_id"):
        out[k] = ""
    for k in ("charge", "q_precursor", "q_precursor_global", "q_pg_run", "q_pg_global", "precursor_quantity"):
        out[k] = np.nan
    out["pg_quantity"] = _to_float(long["pg_quantity"])
    _note_unparsable(long["pg_quantity"], out["pg_quantity"], "pg_quantity", notes)
    out["decoy"] = False
    out["engine"] = "spectronaut_pg_pivot"
    out = out[out.pg_quantity.notna() & (out.pg_quantity > 0)]
    notes.append("protein-group pivot: peptide-level specificity and entrapment are NOT available for this input")
    return out.reset_index(drop=True), notes
