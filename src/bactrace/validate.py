"""Module 1: input validation."""
import os
from .entrapment import duplicated_precursor_rows
from .errors import InputValidationError
from .fasta import read_fasta
from .metadata import read_metadata, reconcile
from .refdb import parse_input_spec
from .reports import read_report


def validate(a, cfg):
    """Module 1 checks. Used by the `validate` command and, before any analysis, by `run`, the module subcommands and
    `build-db`. Returns a dict with status PASS / PASS_WITH_WARNINGS / FAIL, errors and warnings."""
    res = dict(status="PASS", errors=[], warnings=[], report=None, fasta=[], metadata=None)
    rep = None
    report, fmt = getattr(a, "report", None), getattr(a, "format", "auto") or "auto"
    fastas, metadata = getattr(a, "fasta", None) or [], getattr(a, "metadata", None)
    if report:
        try:
            rep, notes = read_report(report, fmt)
            res["report"] = dict(path=report, rows=int(len(rep)), runs=int(rep.run.nunique()),
                                 protein_groups=int(rep.protein_group.nunique()), peptides=int(rep.peptide.nunique()),
                                 decoy_rows=int(rep.decoy.sum()), notes=notes)
            if len(rep) == 0:
                res["warnings"].append("report has no rows")
            if len(rep) and rep.engine.iloc[0] != "spectronaut_pg_pivot":
                n_dup = int(duplicated_precursor_rows(rep).sum())
                if n_dup:
                    res["warnings"].append(f"{n_dup} duplicated precursor row(s) (same run, precursor, protein group): "
                                           "each precursor is counted and quantified once per run")
            n_nopep = int((rep.peptide.fillna("").astype(str) == "").sum()) if len(rep) else 0
            if n_nopep and rep.engine.iloc[0] != "spectronaut_pg_pivot":
                res["warnings"].append(f"{n_nopep} report row(s) without a peptide sequence: they carry no peptide evidence "
                                       "and are not counted as peptides")
            res["warnings"] += [n for n in notes if "non-numeric value(s)" in n or "cannot distinguish modified" in n
                                or "differs from modified sequence + charge in native notation" in n]
            for c in ("q_precursor", "q_pg_run"):
                if rep[c].notna().any() and ((rep[c] < 0) | (rep[c] > 1)).any():
                    res["errors"].append(f"{c} has values outside [0, 1]")
        except (InputValidationError, OSError) as e:
            res["errors"].append(str(e))
    roles = []
    for spec in fastas:
        try:
            role, kind, path = parse_input_spec(spec)
            roles.append(role)
            if not os.path.isfile(path):
                raise InputValidationError(f"FASTA file not found: {path}")
            recs, fr = read_fasta(path)
            d = fr.as_dict()
            d.update(role=role, db_kind=kind)
            res["fasta"].append(d)
            if fr.n_records == 0:
                res["errors"].append(f"{path}: no records")
            if fr.n_empty:
                res["warnings"].append(f"{path}: {fr.n_empty} empty sequence(s)")
            if fr.n_with_control_chars:
                res["warnings"].append(f"{path}: control characters removed from {fr.n_with_control_chars} record(s)")
            if fr.duplicate_accessions:
                res["warnings"].append(f"{path}: {len(fr.duplicate_accessions)} duplicated accession(s)")
            if fr.lines_before_first_header:
                res["errors"].append(f"{path}: sequence lines before the first header")
            if fr.n_empty_headers:
                res["errors"].append(f"{path}: {fr.n_empty_headers} record(s) with an empty header")
            if fr.n_invalid_character_records:
                res["errors"].append(f"{path}: {fr.n_invalid_character_records} sequence(s) contain non-letter characters")
        except (InputValidationError, OSError) as e:
            res["errors"].append(str(e))
    if fastas and not any(r in ("bacterial", "auto") for r in roles):
        res["warnings"].append("no bacterial FASTA supplied (no 'bacterial:' or 'auto:' input): no bacterial evidence can be assessed")
    if metadata:
        try:
            m = read_metadata(metadata, cfg)
            res["metadata"] = dict(runs=int(len(m)), blanks=int(m.is_blank.sum()), groups=sorted(set(m.group) - {""}))
            if rep is not None:
                m, notes = reconcile(m, rep.run.unique())
                res["metadata"]["notes"] = notes
        except InputValidationError as e:
            res["errors"].append(str(e))
    if res["errors"]:
        res["status"] = "FAIL"
    elif res["warnings"]:
        res["status"] = "PASS_WITH_WARNINGS"
    return res
