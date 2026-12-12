"""End-to-end workflow: validation -> reference -> specificity -> entrapment -> contamination/QC -> statistics ->
reporting. Each CLI subcommand runs the modules it needs; `run` runs all of them."""
import os

import sys

import numpy as np
import pandas as pd

from . import entrapment as C
from . import contamination as K
from . import reporting as R
from . import specificity as S
from . import stats as ST
from .config import config_hash
from .errors import InputValidationError, ValidationFailed
from .metadata import metadata_from_report, read_metadata, reconcile
from .refdb import reference_composition_ratio, load_reference
from .reports import read_report

ALL_MODULES = ("specificity", "entrapment", "qc", "stats")


def load_inputs(a, cfg, log=print):
    notes = []
    db = load_reference(a.fasta, cfg, getattr(a, "taxonomy", None))
    rep, n = read_report(a.report, getattr(a, "format", "auto") or "auto")
    notes += [f"report: {x}" for x in n]
    if getattr(a, "metadata", None):
        meta = read_metadata(a.metadata, cfg)
    else:
        meta = metadata_from_report(rep.run.unique())
        notes.append("no metadata supplied: all runs treated as samples without groups or blanks")
    meta, n = reconcile(meta, rep.run.unique())
    notes += n
    gcol = cfg["stats"].get("group_column", "group")
    if gcol not in meta.columns:
        if getattr(a, "metadata", None):
            raise InputValidationError(f"stats.group_column '{gcol}' is not a column of the metadata file {a.metadata}")
        meta[gcol] = ""            # no metadata: no group labels, as for the default column
    rep = S.add_row_roles(rep, db)
    n_unknown = int(sum("unknown" in str(x) for x in rep.pid_roles))
    if n_unknown:
        notes.append(f"{n_unknown} report rows reference protein ids absent from the supplied FASTA files (role 'unknown')")
    return db, rep, meta, notes


def check_out_dir(out):
    if os.path.exists(out) and not os.path.isdir(out):
        raise InputValidationError(f"--out {out} exists and is not a directory")


def check_input_files(a):
    """Missing or unreadable input files are argument errors (exit code 2), checked before validation."""
    from .refdb import parse_input_spec
    paths = [("--report", getattr(a, "report", None)), ("--metadata", getattr(a, "metadata", None)),
             ("--taxonomy", getattr(a, "taxonomy", None)), ("--compare-report", getattr(a, "compare_report", None))]
    paths += [("--fasta", parse_input_spec(x)[2]) for x in (getattr(a, "fasta", None) or [])]
    for opt, p in paths:
        if p and not os.path.isfile(p):
            raise InputValidationError(f"{opt} file not found or not a regular file: {p}")
        if p and not os.access(p, os.R_OK):
            raise InputValidationError(f"{opt} file is not readable: {p}")


def validation_gate(a, cfg, W):
    """Run Module 1 validation, write validation.json and stop on FAIL unless --skip-validation was given."""
    from .validate import validate
    check_input_files(a)
    val = validate(a, cfg)
    val["skipped_by_user"] = bool(getattr(a, "skip_validation", False))
    W.json(val, "validation.json")
    for w in val["warnings"]:
        print(f"WARNING: {w}", file=sys.stderr)
    if val["status"] == "FAIL":
        if not val["skipped_by_user"]:
            raise ValidationFailed(val)
        print("WARNING: input validation FAILED but --skip-validation was given; results may be wrong: "
              + "; ".join(val["errors"]), file=sys.stderr)
    return val


def run(a, modules=ALL_MODULES, cfg=None, argv=None, log=print):
    started = R.now_utc()
    check_out_dir(a.out)
    W = R.Writer(a.out)
    val = validation_gate(a, cfg, W)
    db, rep, meta, notes = load_inputs(a, cfg, log)
    if not db.records_of("bacterial"):
        msg = "no bacterial reference sequences supplied: no bacterial evidence can be assessed"
        print(f"WARNING: {msg}", file=sys.stderr)
        notes.insert(0, "WARNING: " + msg)
    dec_free = rep[~rep.decoy]
    F, frec = C.apply_filters(rep, cfg)
    summary = dict(validation=dict(status=val["status"], errors=val["errors"], warnings=val["warnings"],
                                   skipped_by_user=val["skipped_by_user"]),
                   filters=frec, notes=notes, n_runs_in_report=int(rep.run.nunique()), n_metadata_runs=int(len(meta)),
                   n_blank_runs=int(meta.is_blank.sum()))
    G = PG = ANN = None
    flagger = K.flagger_from_config(cfg)

    # ---------------- Module 3: specificity
    if "specificity" in modules or "qc" in modules or "stats" in modules:
        cand = F[F.pg_composition.ne("host_or_contaminant_only")]
        ann = S.SpecificityAnnotator(db, cfg)
        ANN = ann.annotate(cand.peptide.unique())
        G, PG = S.classify_groups(F, ANN, db, cfg)
        G = K.flag_table(G, "genera", flagger)
        summary["specificity"] = S.summary(G, PG)
        summary["specificity"]["database_relative_note"] = (
            "Specificity is relative to the supplied references: absent from the screened human/contaminant FASTA files and "
            "unique within the supplied bacterial FASTA files. It is not universal taxonomic uniqueness.")

    # ---------------- Module 4: entrapment
    if "entrapment" in modules:
        n_ent = sum(1 for r in db.records if r.role == "entrapment")
        if n_ent == 0:
            summary["entrapment"] = dict(assessable=False, reason="no entrapment sequences in the supplied references")
        else:
            er = reference_composition_ratio(db, cfg)
            ES, EP = C.entrapment_assessment(F, cfg)
            W.tsv(ES, "tables/entrapment_summary.tsv")
            W.tsv(EP, "tables/entrapment_per_run.tsv")
            summary["entrapment"] = dict(assessable=True, diagnostic="counts_only", reference_composition=er,
                                          assumptions=C.ASSUMPTIONS)

    # ---------------- Module 5: contamination and QC
    bact_rows = F[F.pid_roles.eq("bacterial")]
    if "qc" in modules or "stats" in modules:
        lvl = cfg["stats"].get("signal_quantity_level", "precursor")
        blank_q = "precursor_quantity"
        if lvl == "precursor" and len(F) and F.precursor_quantity.isna().all() and F.pg_quantity.notna().any():
            # e.g. a protein-group pivot report: no precursor quantities exist, so a precursor-level sum would be 0
            lvl, blank_q = "protein_group", "pg_quantity"
            notes.append("no precursor quantities in the report: run signal and blank comparison use protein-group "
                         "quantities (stats.signal_quantity_level = protein_group)")
        qc = K.run_qc(F, bact_rows, meta, lvl)
        if G is not None:
            listed = set(G.loc[G.contaminant_flag_kind.eq("all"), "protein_group"])
            sub_l = bact_rows[bact_rows.protein_group.isin(listed)]
            sub_n = bact_rows[~bact_rows.protein_group.isin(listed)]
            ql = K.signal_by_run(sub_l, lvl)
            qn = K.signal_by_run(sub_n, lvl)
            meas = qc.acquisition_state.eq("MEASURED")
            qc["contaminant_listed_fraction"] = np.where(meas, qc.run.map(ql).fillna(0) / qc.total_quantity, np.nan)
            qc["not_listed_fraction"] = np.where(meas, qc.run.map(qn).fillna(0) / qc.total_quantity, np.nan)
        W.tsv(qc, "tables/run_qc.tsv")
        if "qc" in modules:
            W.tsv(K.order_depth_diagnostics(qc), "tables/qc_order_depth_diagnostics.tsv")
            BL = K.blank_comparison(bact_rows, meta, blank_q)
            W.tsv(BL, "tables/blank_comparison.tsv")
            W.tsv(K.missingness(bact_rows, meta, cfg["stats"].get("group_column", "group")), "tables/missingness.tsv")
            if G is not None and len(BL):
                G = G.merge(BL[["protein_group", "detected_in_blank", "n_blank_runs_detected"]], on="protein_group", how="left")
        summary["qc"] = dict(n_measured_runs=int(qc.acquisition_state.eq("MEASURED").sum()),
                             n_missing_acquisitions=int(qc.acquisition_state.eq("MISSING_ACQUISITION").sum()),
                             n_zero_bacterial_signal_runs=int(qc.zero_bacterial_signal.sum()),
                             contaminant_lists=flagger.versions, synonym_table=flagger.synonym_id)
        if G is not None:
            summary["qc"]["contaminant_flag_counts"] = {k: int(v) for k, v in G.contaminant_flag_kind.value_counts().items()}

    # ---------------- Module 6: statistics
    if "stats" in modules and cfg["stats"].get("enabled", True):
        rng = np.random.default_rng(cfg["stats"]["seed"])
        ctr = ST.contrasts_from_config(meta, cfg)
        if not ctr:
            summary["stats"] = dict(performed=False, reason="no group labels with at least two groups in the metadata")
        else:
            T = [ST.signal_fraction_tests(qc, cfg, rng)]
            if "contaminant_listed_fraction" in qc:
                T.append(ST.signal_fraction_tests(qc, cfg, rng, "contaminant_listed_fraction", "contaminant-listed genera"))
                T.append(ST.signal_fraction_tests(qc, cfg, rng, "not_listed_fraction", "genera not on contaminant lists"))
            T = pd.concat(T, ignore_index=True)
            W.tsv(T, "tables/stats_signal_fraction.tsv")
            FT = ST.feature_tests(bact_rows, qc, cfg)
            W.tsv(FT, "tables/stats_protein_groups.tsv")
            summary["stats"] = dict(performed=True, contrasts=[c[0] for c in ctr], n_feature_tests=int(len(FT)),
                                    covariates=cfg["stats"].get("covariates", []))
            if not len(T):
                summary["stats"]["n_signal_fraction_rows"] = 0
                summary["stats"]["note"] = ("no contrast has measured, non-blank acquisitions in at least two groups: "
                                            "no signal-fraction comparison was computed")

    # ---------------- cross-engine comparison
    if getattr(a, "compare_report", None):
        rep2, n2 = read_report(a.compare_report)
        rep2 = S.add_row_roles(rep2, db)
        F2, _ = C.apply_filters(rep2, cfg)
        ce = C.cross_engine(bact_rows, F2[F2.pid_roles.eq("bacterial")], rep.engine.iloc[0] if len(rep) else "A",
                            rep2.engine.iloc[0] if len(rep2) else "B")
        ce["compare_report"] = os.path.basename(a.compare_report)
        ce["notes"] = n2
        summary["cross_engine"] = ce
        W.tsv(pd.DataFrame([{k: v for k, v in ce.items() if k != "notes"}]), "tables/cross_engine_comparison.tsv")

    if G is not None:
        W.tsv(ANN, "tables/peptide_specificity.tsv")
        W.tsv(G, "tables/protein_group_evidence.tsv")
        W.tsv(PG, "tables/peptide_to_group.tsv")
        W.tsv(S.taxonomic_summary(G), "tables/taxonomic_summary.tsv")
    W.json(summary, "summary.json")
    import json as _j
    from .config import canonical_json
    W.json(_j.loads(canonical_json(cfg)), "config_used.json")
    inputs = {"report": a.report, "metadata": getattr(a, "metadata", None), "taxonomy": getattr(a, "taxonomy", None),
              "compare_report": getattr(a, "compare_report", None)}
    for i, x in enumerate(db.inputs):
        inputs[f"fasta_{i + 1}"] = x["path"]
    prov = R.provenance(cfg, inputs, argv or [], started, dict(modules=list(modules),
                                                              validation_status=val["status"],
                                                              skip_validation=val["skipped_by_user"]))
    W.json(prov, "provenance.json")
    md = build_report(cfg, summary, G, a)
    W.text(md, "report.md")
    W.text(R.markdown_to_html(md, cfg["report"]["title"]), "report.html")
    W.checksums()
    return summary


def build_report(cfg, s, G, a):
    L = [f"# {cfg['report']['title']}", "",
         "Generated by bactrace. All counts are traceable to `provenance.json` (input checksums, configuration hash "
         f"`{config_hash(cfg)[:16]}`) and to the TSV tables in `tables/`.", "",
         "## Interpretation boundaries", "",
         "- Specificity is database-relative (screened human/contaminant references; supplied bacterial references).",
         "- Observed entrapment fractions are descriptive; no calibrated FDP or FDR control is claimed.",
         "- Contaminant-list membership, blank detection and order/depth associations are evidence flags, not contamination verdicts.",
         "- Taxonomic assignment of a peptide does not by itself establish bacterial origin.", "",
         "## Input validation", "",
         f"- status: {s['validation']['status']}" + (" (FAILED checks overridden with --skip-validation)" if s['validation']['skipped_by_user'] and s['validation']['status'] == 'FAIL' else "")]
    L += [f"- error: {e}" for e in s["validation"]["errors"]] + [f"- warning: {w}" for w in s["validation"]["warnings"]]
    L += ["", "## Inputs and filters", ""]
    for k, v in s["filters"].items():
        L.append(f"- {k}: {v}")
    for n in s["notes"]:
        L.append(f"- note: {n}")
    if "specificity" in s:
        sp = s["specificity"]
        L += ["", "## Peptide specificity and protein-group evidence", ""]
        for k, v in sp.items():
            if isinstance(v, dict):
                L.append(f"- {k}: " + ", ".join(f"{a}={b}" for a, b in v.items()))
            else:
                L.append(f"- {k}: {v}")
        if G is not None and len(G):
            L += ["", "Bacterial-only protein groups with at least two supporting peptides (peptides pooled across all runs; "
                  "`n_supporting_peptides_max_single_run` is the largest number observed within one run):", ""]
            g2 = G[(G.composition == "bacterial_only") & (G.n_supporting_peptides >= 2)]
            L.append(R.md_table(g2, 40, ["protein_group", "genera", "evidence_class", "n_supporting_peptides",
                                         "n_supporting_peptides_max_single_run", "n_genus_specific_supporting_peptides",
                                         "n_one_substitution_peptides", "contaminant_flag"]))
    if "entrapment" in s:
        e = s["entrapment"]
        L += ["", "## Entrapment assessment", ""]
        if not e.get("assessable"):
            L.append(f"Not assessable: {e.get('reason')}")
        else:
            L.append("- Count-only diagnostics; theoretical reference composition is recorded separately in summary.json.")
            p = os.path.join(a.out, "tables", "entrapment_summary.tsv")
            if os.path.isfile(p):
                t = pd.read_csv(p, sep="\t")
                L.append("")
                L.append(R.md_table(t, 40, ["set", "level", "n_bacterial_target", "n_entrapment", "denominator",
                                            "n_conflicting_units", "n_missing_identity_rows", "n_excluded_assignment_rows",
                                            "observed_entrapment_fraction"]))
            L += ["", "Assumptions:", ""] + [f"- {x}" for x in e["assumptions"]]
    if "qc" in s:
        L += ["", "## Contamination-aware QC", ""] + [f"- {k}: {v}" for k, v in s["qc"].items()]
    if "stats" in s:
        L += ["", "## Statistics", ""]
        if not s["stats"].get("performed"):
            L.append(f"Not performed: {s['stats'].get('reason')}")
        else:
            if not s["stats"].get("n_signal_fraction_rows", 1):
                # an empty table is written as a bare newline, which pandas cannot parse
                L.append("Performed, but no signal-fraction comparison could be computed: no contrast has measured, "
                         "non-blank acquisitions in at least two groups.")
            else:
                p = os.path.join(a.out, "tables", "stats_signal_fraction.tsv")
                t = pd.read_csv(p, sep="\t")
                L.append(R.md_table(t, 40, ["feature_set", "zero_policy", "contrast", "n_case", "n_control", "mean_diff_log2",
                                            "ci_lo", "ci_hi", "p_welch", "adjusted_for", "adj_beta", "adj_p"]))
    if "cross_engine" in s:
        L += ["", "## Cross-engine comparison", ""] + [f"- {k}: {v}" for k, v in s["cross_engine"].items()]
    return "\n".join(L) + "\n"
