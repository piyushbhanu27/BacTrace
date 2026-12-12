import json
import os
import shutil

import pandas as pd
import pytest

from bactrace.cli import main
from bactrace.config import load_config

HERE = os.path.dirname(os.path.abspath(__file__))
EXAMPLE = os.path.join(os.path.dirname(HERE), "examples", "synthetic", "data")


@pytest.fixture
def cfg():
    return load_config()


@pytest.fixture
def example_dir(tmp_path):
    """Copy of the SYNTHETIC example in a directory whose path contains spaces."""
    d = tmp_path / "dir with spaces" / "synthetic data"
    shutil.copytree(EXAMPLE, d)
    return d


def fasta_args(d):
    return ["--fasta", f"human:{d}/human.fasta", "--fasta", f"contaminant:{d}/contaminants.fasta",
            "--fasta", f"bacterial:discovery:{d}/bacteria.fasta", "--fasta", f"entrapment:{d}/entrapment.fasta"]


def run_cli(args):
    rc = main([str(a) for a in args])
    return rc


@pytest.fixture
def example_run(example_dir, tmp_path):
    out = tmp_path / "out dir"
    rc = run_cli(["run", "--report", example_dir / "report.tsv", *fasta_args(example_dir), "--metadata", example_dir / "metadata.tsv",
                  "--out", out])
    assert rc == 0
    s = json.load(open(out / "summary.json"))
    G = pd.read_csv(out / "tables" / "protein_group_evidence.tsv", sep="\t").set_index("protein_group")
    return out, s, G


def write(path, text):
    os.makedirs(os.path.dirname(str(path)), exist_ok=True)
    with open(path, "w", newline="\n") as fh:
        fh.write(text)
    return str(path)


DIANN_HEADER = "Run\tProtein.Group\tProtein.Ids\tStripped.Sequence\tPrecursor.Id\tDecoy\tQ.Value\tGlobal.Q.Value\tPG.Q.Value\tGlobal.PG.Q.Value\tPrecursor.Quantity\tPrecursor.Normalised\tPG.MaxLFQ\n"


def diann_row(run, pg, ids, pep, q=0.001, pgq=0.001, quant=100.0, decoy=0, charge=2):
    return f"{run}\t{pg}\t{ids}\t{pep}\t{pep}{charge}\t{decoy}\t{q}\t{q}\t{pgq}\t{pgq}\t{quant}\t{quant}\t{quant}\n"
