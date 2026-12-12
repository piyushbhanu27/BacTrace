"""Command-line interface (argparse; no extra dependency)."""
import argparse
import json
import os
import sys

from . import __version__, PACKAGE_NAME
from .errors import ConfigError, InputValidationError, ValidationFailed

SKIP_HELP = ("run the analysis even if input validation FAILS (a warning is printed and the override is recorded in "
             "validation.json, summary.json and provenance.json)")

FASTA_HELP = ("reference FASTA as ROLE:PATH (ROLE = human, bacterial, contaminant, entrapment or auto) or "
              "bacterial:KIND:PATH (KIND = discovery or candidate). Repeat for several files. Paths may contain spaces.")


def _positive_int(text):
    """argparse type: an integer >= 1 (argparse reports a violation with exit status 2)."""
    try:
        v = int(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"invalid integer value: {text!r}")
    if v < 1:
        raise argparse.ArgumentTypeError(f"must be an integer >= 1 (got {v})")
    return v


def _common(p, report=True, fasta=True, metadata=True, out=True):
    if report:
        p.add_argument("--report", required=True, help="search-engine report (DIA-NN report.parquet/.tsv or Spectronaut long report .tsv)")
        p.add_argument("--format", default="auto", choices=["auto", "diann", "spectronaut", "spectronaut_pg_pivot"])
    if fasta:
        p.add_argument("--fasta", action="append", required=True, help=FASTA_HELP)
        p.add_argument("--taxonomy", default=None, help="optional TSV accession, genus[, species, organism] overriding header taxonomy")
    if metadata:
        p.add_argument("--metadata", default=None, help="sample/acquisition metadata TSV (column 'run' required)")
    p.add_argument("--config", default=None, help="JSON configuration (merged over the packaged defaults)")
    if out:
        p.add_argument("--out", required=True, help="output directory")


def build_parser():
    # allow_abbrev=False on the main parser and on every subparser: only full option names are accepted.
    p = argparse.ArgumentParser(prog=PACKAGE_NAME, allow_abbrev=False,
                                description="Evidence assessment of bacterial-assigned protein identifications "
                                "in existing DIA-NN / Spectronaut search outputs. Does not run a search.")
    p.add_argument("--version", action="version", version=f"{PACKAGE_NAME} {__version__}")
    sub = p.add_subparsers(dest="cmd", required=True)

    v = sub.add_parser("validate", help="Module 1: validate report, FASTA and metadata inputs", allow_abbrev=False)
    v.add_argument("--report", default=None, help="search-engine report to check")
    v.add_argument("--format", default="auto", choices=["auto", "diann", "spectronaut", "spectronaut_pg_pivot"])
    v.add_argument("--fasta", action="append", default=[], help=FASTA_HELP)
    v.add_argument("--metadata", default=None, help="metadata TSV to check (column 'run' required)")
    v.add_argument("--config", default=None)
    v.add_argument("--out", default=None, help="optional directory for validation.json")

    b = sub.add_parser("build-db", help="Module 2: reference manifest (dedup, roles, fingerprints), optional seeded entrapment",
                        allow_abbrev=False)
    b.add_argument("--fasta", action="append", required=True, help=FASTA_HELP)
    b.add_argument("--taxonomy", default=None)
    b.add_argument("--generate-entrapment", dest="gen", choices=["shuffle", "reverse"], default=None,
                   help="generate entrapment sequences from the bacterial records")
    b.add_argument("--fold", type=_positive_int, default=1, help="entrapment copies per bacterial record (integer >= 1)")
    b.add_argument("--seed", type=int, default=1, help="random seed for entrapment shuffling")
    b.add_argument("--write-fasta", action="store_true", help="write combined_reference.fasta (inputs + generated entrapment)")
    b.add_argument("--config", default=None)
    b.add_argument("--skip-validation", dest="skip_validation", action="store_true", help=SKIP_HELP)
    b.add_argument("--out", required=True)

    for name, mods, hlp in (("specificity", ("specificity",), "Module 3: peptide specificity and protein-group evidence classes"),
                            ("entrapment", ("specificity", "entrapment"), "Module 4: q filtering and entrapment count diagnostics"),
                            ("qc", ("specificity", "qc"), "Module 5: contamination flags, blanks, order/depth, missingness"),
                            ("stats", ("specificity", "stats"), "Module 6: detection, abundance and signal-fraction statistics"),
                            ("run", ("specificity", "entrapment", "qc", "stats"), "validation + Modules 3-6 + report (Modules 1 and 3-7; Module 2, build-db, is separate)")):
        s = sub.add_parser(name, help=hlp, allow_abbrev=False)
        _common(s)
        s.add_argument("--compare-report", dest="compare_report", default=None,
                       help="second report (other engine/instrument) for cross-engine comparison" if name == "run" else argparse.SUPPRESS)
        s.add_argument("--skip-validation", dest="skip_validation", action="store_true", help=SKIP_HELP)
        s.set_defaults(modules=mods)

    f = sub.add_parser("flag-genera", help="Module 5: contaminant-genus flags for any TSV with a genus column", allow_abbrev=False)
    f.add_argument("--table", required=True)
    f.add_argument("--genus-column", required=True)
    f.add_argument("--separator", default="|", help="separator of several genera in one cell")
    f.add_argument("--lists", nargs="+", default=None, help="contaminant list ids or JSON files (default: from config)")
    f.add_argument("--synonyms", default=None)
    f.add_argument("--config", default=None)
    f.add_argument("--out", required=True, help="output TSV")

    sub.add_parser("list-contaminant-lists", help="show the versioned contaminant-genus lists shipped with the package",
                   allow_abbrev=False)
    c = sub.add_parser("init-config", help="write the default configuration to a file for editing", allow_abbrev=False)
    c.add_argument("--out", required=True)
    return p


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    a = build_parser().parse_args(argv)
    try:
        return _dispatch(a, argv)
    except ValidationFailed as e:
        print("ERROR: input validation failed (details in validation.json; use --skip-validation to override):", file=sys.stderr)
        for x in e.result["errors"]:
            print(f"  - {x}", file=sys.stderr)
        return 1
    except (InputValidationError, ConfigError) as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 2
    except (FileNotFoundError, IsADirectoryError, NotADirectoryError, FileExistsError, PermissionError) as e:
        print(f"ERROR: {e.strerror or e}: {e.filename}", file=sys.stderr)
        return 2


def _dispatch(a, argv):
    from .config import load_config, default_config
    if a.cmd == "init-config":
        with open(a.out, "w") as fh:
            json.dump(default_config(), fh, indent=1)
        print(f"default configuration written to {a.out}")
        return 0
    if a.cmd == "list-contaminant-lists":
        from .contamination import available_lists, available_synonym_tables, list_status
        for k, v in available_lists().items():
            print(f"{k}\tlabel={v['label']}\tversion={v.get('version','')}\t{len(v['genera'])} genera\t"
                  f"{list_status(k, v.get('status',''))}")
        for k, v in available_synonym_tables().items():
            print(f"{k}\tsynonym table\tversion={v.get('version','')}\t{len(v['synonyms'])} entries\t"
                  f"{list_status(k, v.get('status',''))}")
        return 0
    cfg = load_config(getattr(a, "config", None))
    if a.cmd == "validate":
        from .pipeline import check_input_files
        from .validate import validate
        check_input_files(a)          # missing/unreadable files: exit 2, as for run
        if a.out:
            from .pipeline import check_out_dir
            check_out_dir(a.out)
        res = validate(a, cfg)
        print(json.dumps(res, indent=1, default=str))
        if a.out:
            os.makedirs(a.out, exist_ok=True)
            with open(os.path.join(a.out, "validation.json"), "w") as fh:
                json.dump(res, fh, indent=1, default=str)
        return 0 if res["status"] != "FAIL" else 1
    if a.cmd == "build-db":
        from .pipeline import check_out_dir, validation_gate
        from .refdb import generate_entrapment, load_reference, write_reference_outputs
        from .reporting import Writer
        check_out_dir(a.out)
        val = validation_gate(a, cfg, Writer(a.out))
        db = load_reference(a.fasta, cfg, a.taxonomy)
        info = None
        if a.gen:
            bac = db.records_of("bacterial")
            if not bac:
                raise InputValidationError("--generate-entrapment needs at least one bacterial record")
            if db.records_of("entrapment"):
                raise InputValidationError("the inputs already contain entrapment records; do not generate a second set")
            ent = generate_entrapment(bac, a.gen, a.fold, a.seed)
            db.records.extend(ent)
            db.__init__(db.records, db.inputs, db.fasta_reports, db.n_taxonomy_overrides)
            info = dict(method=a.gen, fold=a.fold, seed=a.seed, n_generated=len(ent), source_role="bacterial",
                        note="segment-wise (tryptic) residue shuffling/reversal keeping C-terminal K/R(P); composition preserved")
        man = write_reference_outputs(db, cfg, a.out, info, a.write_fasta,
                                      dict(validation_status=val["status"], skip_validation=val["skipped_by_user"]))
        print(json.dumps({k: v["n_records"] for k, v in man["roles"].items()}))
        return 0
    if a.cmd == "flag-genera":
        import pandas as pd
        from .contamination import GenusFlagger, flag_table
        lists = a.lists or cfg["contamination"]["lists"]
        fl = GenusFlagger(lists, a.synonyms or cfg["contamination"]["synonyms"], cfg["contamination"].get("apply_all_synonyms", False))
        t = pd.read_csv(a.table, sep="\t", dtype=str, keep_default_na=False)
        if a.genus_column not in t.columns:
            raise InputValidationError(f"{a.table}: no column '{a.genus_column}'")
        o = flag_table(t, a.genus_column, fl, a.separator, canonical_column=True)
        o.to_csv(a.out, sep="\t", index=False)
        print(o.contaminant_flag_kind.value_counts().to_string())
        return 0
    from .pipeline import run
    s = run(a, a.modules, cfg, [os.path.basename(sys.argv[0])] + argv)
    print(json.dumps({k: s[k] for k in s if k in ("specificity", "entrapment", "qc", "stats")}, indent=1, default=str)[:4000])
    print(f"outputs written to {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
