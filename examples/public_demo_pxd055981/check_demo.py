"""Compare the key numbers of a demonstration run with expected_summary.json. Usage: check_demo.py OUT_A OUT_B EXPECTED"""
import csv, json, sys

a, b, exp = sys.argv[1], sys.argv[2], json.load(open(sys.argv[3]))
sa, sb = json.load(open(f"{a}/summary.json")), json.load(open(f"{b}/summary.json"))
E = {(r["set"], r["level"]): r for r in csv.DictReader(open(f"{a}/tables/entrapment_summary.tsv"), delimiter="\t")}
F = [r for r in csv.DictReader(open(f"{b}/tables/stats_signal_fraction.tsv"), delimiter="\t")
     if r["feature_set"] == "all bacterial-assigned" and r["zero_policy"] == "keep_zero_with_pseudocount"][0]
got = {
    "A_ecoli_bacterial_only_groups": sa["specificity"]["n_bacterial_only_groups"],
    "A_ecoli_groups_ge2_supporting_peptides": sa["specificity"]["n_bacterial_only_groups_ge2_supporting_peptides"],
    "A_yeast_only_groups_in_yeast_free_runs": sa["specificity"]["evidence_class_counts"].get("entrapment_only", 0),
    "A_yeast_only_peptides_in_yeast_free_runs": int(E[("as filtered (configured q thresholds)", "peptide")]["n_entrapment"]),
    "A_reference_peptide_ratio": round(sa["entrapment"]["reference_composition"]["peptide_basis"]["r"], 3),
    "B_ecoli_bacterial_only_groups": sb["specificity"]["n_bacterial_only_groups"],
    "B_ecoli_groups_flagged_contaminant_listed_genus": sb["qc"]["contaminant_flag_counts"].get("all", 0),
    "B_log2_ecoli_fraction_median_diff_yeast_present_vs_absent": round(float(F["median_diff_log2"]), 3),
}
bad = {k: (v, exp[k]) for k, v in got.items() if v != exp[k]}
for k, v in got.items():
    print(f"{k}\t{v}\texpected {exp[k]}\t{'OK' if k not in bad else 'DIFFERS'}")
sys.exit(1 if bad else 0)
