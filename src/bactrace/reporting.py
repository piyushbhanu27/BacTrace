"""Module 7: standardised outputs, human-readable report and provenance manifest."""
import datetime as _dt
import hashlib
import html
import json
import os
import platform
import sys

import numpy as np
import pandas as pd

from . import __version__, PACKAGE_NAME
from .config import canonical_json, config_hash
from .fasta import sha256_file


class Writer:
    def __init__(self, out_dir):
        self.out = out_dir
        os.makedirs(out_dir, exist_ok=True)
        self.files = []

    def path(self, rel):
        p = os.path.join(self.out, rel)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        return p

    def tsv(self, df, rel):
        p = self.path(rel)
        df.to_csv(p, sep="\t", index=False, na_rep="NA", float_format="%.6g", lineterminator="\n")
        self.files.append(rel)
        return p

    def json(self, obj, rel):
        p = self.path(rel)
        with open(p, "w", newline="\n") as fh:
            json.dump(obj, fh, indent=1, sort_keys=True, default=_default)
            fh.write("\n")
        self.files.append(rel)
        return p

    def text(self, s, rel):
        p = self.path(rel)
        with open(p, "w", newline="\n") as fh:
            fh.write(s)
        self.files.append(rel)
        return p

    def checksums(self):
        lines = []
        for rel in sorted(set(self.files)):
            lines.append(f"{sha256_file(os.path.join(self.out, rel))}  {rel}")
        with open(os.path.join(self.out, "SHA256SUMS"), "w", newline="\n") as fh:
            fh.write("\n".join(lines) + "\n")


def _default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return None if np.isnan(o) else float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, set):
        return sorted(o)
    return str(o)


def dependency_versions():
    out = {}
    for m in ("numpy", "pandas", "scipy", "pyarrow"):
        try:
            out[m] = __import__(m).__version__
        except Exception:  # pragma: no cover
            out[m] = "not installed"
    return out


def provenance(cfg, inputs, argv, started, extra=None):
    """inputs: dict name -> path (files are hashed)."""
    inp = {}
    for k, p in inputs.items():
        if p and os.path.isfile(p):
            inp[k] = dict(path=p, basename=os.path.basename(p), sha256=sha256_file(p), bytes=os.path.getsize(p))
    d = dict(software=PACKAGE_NAME, version=__version__, python=sys.version.split()[0], platform=platform.platform(),
             dependencies=dependency_versions(), command_line=argv, started_utc=started,
             finished_utc=_dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
             config_sha256=config_hash(cfg), inputs=inp)
    if extra:
        d.update(extra)
    return d


def now_utc():
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


# ------------------------------------------------------------------------------ report
def md_table(df, max_rows=30, cols=None):
    if df is None or len(df) == 0:
        return "_(no rows)_\n"
    d = df[cols] if cols else df
    d = d.head(max_rows)
    def fmt(v):
        if isinstance(v, float):
            return "NA" if v != v else f"{v:.4g}"
        return str(v).replace("|", "/")
    lines = ["| " + " | ".join(map(str, d.columns)) + " |", "|" + "---|" * len(d.columns)]
    for _, r in d.iterrows():
        lines.append("| " + " | ".join(fmt(v) for v in r.values) + " |")
    s = "\n".join(lines) + "\n"
    if len(df) > max_rows:
        s += f"\n_{len(df) - max_rows} more rows in the TSV file._\n"
    return s


def markdown_to_html(md, title):
    """Minimal converter for the report's own Markdown (headings, tables, lists, paragraphs)."""
    out, in_table, in_list = [], False, False
    for line in md.split("\n"):
        if line.startswith("|"):
            cells = [html.escape(c.strip()) for c in line.strip().strip("|").split("|")]
            if set("".join(cells)) <= set("-"):
                continue
            if not in_table:
                out.append("<table>")
                out.append("<tr>" + "".join(f"<th>{c}</th>" for c in cells) + "</tr>")
                in_table = True
            else:
                out.append("<tr>" + "".join(f"<td>{c}</td>" for c in cells) + "</tr>")
            continue
        if in_table:
            out.append("</table>")
            in_table = False
        if line.startswith("- "):
            if not in_list:
                out.append("<ul>")
                in_list = True
            out.append(f"<li>{html.escape(line[2:])}</li>")
            continue
        if in_list:
            out.append("</ul>")
            in_list = False
        if line.startswith("#"):
            n = len(line) - len(line.lstrip("#"))
            out.append(f"<h{n}>{html.escape(line[n:].strip())}</h{n}>")
        elif line.strip():
            out.append(f"<p>{html.escape(line)}</p>")
    if in_table:
        out.append("</table>")
    if in_list:
        out.append("</ul>")
    css = ("body{font-family:sans-serif;max-width:1100px;margin:2em auto;padding:0 1em;color:#222;background:#fff}"
           "table{border-collapse:collapse;font-size:0.85em;margin:1em 0}td,th{border:1px solid #bbb;padding:3px 6px}"
           "th{background:#eee}")
    return (f"<!doctype html><html><head><meta charset='utf-8'><title>{html.escape(title)}</title><style>{css}</style>"
            f"</head><body>{''.join(out)}</body></html>\n")
