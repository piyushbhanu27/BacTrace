"""Bounded subset of the PXD055981 DIA-NN 1.9 report: the 200 samples/day, 15 ng human-load series (48 runs).
Writes subset parquet (only columns used by bactrace) and metadata TSVs. Usage: make_subset.py REPORT OUTDIR"""
import os, re, sys
import pyarrow.parquet as pq, pyarrow.compute as pc, pyarrow as pa
src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
cols = ["Run", "Protein.Group", "Protein.Ids", "Stripped.Sequence", "Modified.Sequence", "Precursor.Charge", "Precursor.Id",
        "Q.Value", "Global.Q.Value", "PG.Q.Value", "Global.PG.Q.Value", "Precursor.Quantity", "Precursor.Normalised", "PG.MaxLFQ"]
pf = pq.ParquetFile(src)
parts = []
for i in range(pf.metadata.num_row_groups):
    t = pf.read_row_group(i, columns=cols)
    m = pc.match_substring(t.column("Run"), "_200_DIA_15_")
    parts.append(t.filter(m))
T = pa.concat_tables(parts)
pq.write_table(T, os.path.join(out, "pxd055981_200spd_15ng_subset.parquet"))
runs = sorted(set(T.column("Run").to_pylist()))
# ground-truth design from Experiment_design.xlsx: yeast absent in the '-A' master samples; E. coli ~0.1 x human load everywhere
rows = []
for r in runs:
    m = re.search(r"_(H\dE)_([A-F])_S\d-([A-H]\d+)_1_(\d+)$", r)
    mix, sub, pos, order = m.group(1), m.group(2), m.group(3), int(m.group(4))
    rows.append((r, f"{mix}-{sub}", "yeast_absent" if sub == "A" else "yeast_present", mix, order))
with open(os.path.join(out, "metadata_all48.tsv"), "w") as fh:
    fh.write("run\tsample_id\tgroup\tblock\tacq_order\tis_blank\n")
    for r in rows:
        fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t0\n")
print("rows", T.num_rows, "runs", len(runs), "yeast-absent runs", sum(r[2] == "yeast_absent" for r in rows))

# yeast-free runs only (samples H1E-A, H2E-A, H3E-A)
absent = [r[0] for r in rows if r[2] == "yeast_absent"]
pq.write_table(T.filter(pc.is_in(T.column("Run"), value_set=pa.array(absent))), os.path.join(out, "pxd055981_yeast_absent_12runs.parquet"))
with open(os.path.join(out, "metadata_yeast_absent12.tsv"), "w") as fh:
    fh.write("run\tsample_id\tgroup\tblock\tacq_order\tis_blank\n")
    for r in rows:
        if r[2] == "yeast_absent":
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t0\n")
