"""FASTA parsing and validation.

Records are parsed exactly; problems are reported rather than silently fixed:
- control characters (e.g. 0x1A, carriage returns) are removed from sequences and COUNTED per record;
- duplicate accessions and duplicate sequences are reported;
- empty sequences and non-standard residues are reported.
"""
import gzip
import hashlib
import re
from dataclasses import dataclass, field

from .errors import InputValidationError

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
EXTENDED_AA = STANDARD_AA | set("BJOUXZ")
_CTRL = re.compile(r"[\x00-\x08\x0b-\x1f\x7f]")


@dataclass
class FastaRecord:
    header: str
    sequence: str
    accession: str
    token: str
    organism: str = ""
    n_control_chars_removed: int = 0
    nonstandard_residues: str = ""


@dataclass
class FastaReport:
    path: str
    n_records: int = 0
    n_empty: int = 0
    n_with_control_chars: int = 0
    n_control_chars_removed: int = 0
    n_nonstandard: int = 0
    duplicate_accessions: list = field(default_factory=list)
    n_distinct_sequences: int = 0
    n_duplicate_sequence_records: int = 0
    lines_before_first_header: int = 0
    n_headers_behind_control_chars: int = 0
    n_empty_headers: int = 0
    n_invalid_character_records: int = 0

    def as_dict(self):
        d = dict(self.__dict__)
        d["n_duplicate_accessions"] = len(self.duplicate_accessions)
        d["duplicate_accessions"] = self.duplicate_accessions[:50]
        return d


def accession_of(token):
    """UniProt 'sp|P12345|NAME_HUMAN' -> 'P12345'; 'gb|X|' -> 'X'; plain tokens unchanged."""
    parts = token.split("|")
    if len(parts) >= 2 and parts[1]:
        return parts[1]
    return token


def organism_of(header):
    """Organism from a UniProt 'OS=' field or a trailing NCBI '[Organism]'; '' if absent."""
    m = re.findall(r"OS=(.*?)(?= OX=| GN=| PE=| SV=|$)", header)
    if m:
        return m[-1].strip()
    m = re.findall(r"\[([^\[\]]+)\]", header)
    return m[-1].strip() if m else ""


_HIGHER_RANK_SUFFIXES = ("aceae", "ales")   # family / order names (bacteriological code), not genera


def _name_words(organism):
    o = re.sub(r"\(.*", "", organism).replace("[", "").replace("]", "").split()
    if o and o[0] == "Candidatus":
        o = o[1:]
    return o


def _is_placeholder(o):
    """True when an organism name does not start with a genus: 'uncultured bacterium', 'bacterium', 'Lachnospiraceae
    bacterium', 'Clostridiales bacterium', 'Firmicutes bacterium' (first word lower case, a family/order name, or a
    higher taxon followed by the placeholder epithet 'bacterium')."""
    if not o:
        return True
    first = o[0]
    if not first[:1].isupper():
        return True
    if first.lower().endswith(_HIGHER_RANK_SUFFIXES):
        return True
    return len(o) > 1 and o[1].lower() in ("bacterium", "archaeon")


def genus_of(organism):
    """First word of an organism name, brackets and 'Candidatus' handled; '' if empty or if the name does not start
    with a genus (placeholders such as 'uncultured bacterium' or 'Lachnospiraceae bacterium'). Records without a genus
    are never treated as belonging to a genus; use --taxonomy to supply genera explicitly."""
    if not organism:
        return ""
    o = _name_words(organism)
    return "" if _is_placeholder(o) else o[0]


def species_of(organism):
    if not organism:
        return ""
    o = _name_words(organism)
    if _is_placeholder(o):
        return ""
    return " ".join(o[:2]) if len(o) >= 2 else o[0]


def _open(path):
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace", newline="")


def read_fasta(path, strict=False):
    """Parse a FASTA file. Returns (records, FastaReport).

    strict=True raises InputValidationError on empty sequences, sequence lines before the first header or
    a file without records; otherwise these are counted in the report."""
    rep = FastaReport(path=str(path))
    recs = []
    hdr, chunks = None, []

    def flush():
        raw = "".join(chunks)
        n_ctrl = len(_CTRL.findall(raw))
        seq = _CTRL.sub("", raw).replace(" ", "").replace("\t", "").upper()
        if seq.endswith("*"):
            seq = seq[:-1]
        tok = hdr.split()[0] if hdr.split() else ""
        bad = sorted(set(seq) - STANDARD_AA)
        r = FastaRecord(header=hdr, sequence=seq, accession=accession_of(tok), token=tok, organism=organism_of(hdr),
                        n_control_chars_removed=n_ctrl, nonstandard_residues="".join(bad))
        recs.append(r)

    with _open(path) as fh:
        for line in fh:
            line = line.rstrip("\n").rstrip("\r")
            if not line.startswith(">") and _CTRL.sub("", line).startswith(">"):
                # e.g. a 0x1A byte in front of '>': a naive parser would merge this record into the previous one
                rep.n_headers_behind_control_chars += 1
                line = _CTRL.sub("", line)
            if line.startswith(">"):
                if hdr is not None:
                    flush()
                hdr, chunks = _CTRL.sub("", line[1:]).strip(), []
            elif hdr is None:
                if line.strip():
                    rep.lines_before_first_header += 1
            else:
                chunks.append(line)
        if hdr is not None:
            flush()
    rep.n_records = len(recs)
    seen, dups, seqs = set(), [], {}
    for r in recs:
        if not r.sequence:
            rep.n_empty += 1
        if r.n_control_chars_removed:
            rep.n_with_control_chars += 1
            rep.n_control_chars_removed += r.n_control_chars_removed
        if r.nonstandard_residues:
            rep.n_nonstandard += 1
            if any(not c.isalpha() for c in r.nonstandard_residues):
                rep.n_invalid_character_records += 1
        if not r.token:
            rep.n_empty_headers += 1
        if r.token in seen:
            dups.append(r.token)
        seen.add(r.token)
        seqs[r.sequence] = seqs.get(r.sequence, 0) + 1
    rep.duplicate_accessions = dups
    rep.n_distinct_sequences = len(seqs)
    rep.n_duplicate_sequence_records = rep.n_records - len(seqs)
    if strict:
        if rep.n_records == 0:
            raise InputValidationError(f"{path}: no FASTA records found")
        if rep.n_empty:
            raise InputValidationError(f"{path}: {rep.n_empty} record(s) with an empty sequence")
        if rep.lines_before_first_header:
            raise InputValidationError(f"{path}: {rep.lines_before_first_header} non-empty line(s) before the first '>' header")
    return recs, rep


def sha256_file(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def sequence_set_fingerprint(seqs):
    """Order-independent fingerprint of a set of sequences (sha256 over the sorted distinct sequences)."""
    h = hashlib.sha256()
    for s in sorted(set(seqs)):
        h.update(s.encode())
        h.update(b"\n")
    return h.hexdigest()


def write_fasta(records, path, width=60):
    """records: iterable of (header, sequence)."""
    with open(path, "w", newline="\n") as fh:
        for h, s in records:
            fh.write(">" + h + "\n")
            for i in range(0, len(s), width):
                fh.write(s[i:i + width] + "\n")
