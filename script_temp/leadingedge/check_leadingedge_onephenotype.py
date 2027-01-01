# Check leadingedge_onephenotype.py for one phenotype: every AREA-linked gene has a risk file (in both
# T21 folders for mode T21, in allLE for mode all), the summary lists them all, every file has the same
# Participants, labels are high/low, and the "high" rows match the leading edge size and cutoff in the summary.
# Usage: python3 check_leadingedge_onephenotype.py <T21|all> <phenotype> <area_results.csv> <export_folder> [padj]
import os
import sys
import pandas as pd

mode, comorbidity_name, area_results, export_folder = sys.argv[1:5]
padjthreshold = float(sys.argv[5]) if len(sys.argv) > 5 else 0.01
adjpcol = "p_value_BenjaminiHochberg"
problems = []

area = pd.read_csv(area_results, usecols=["boolean_attribute", "ranked_by", adjpcol])
expected = set(area.loc[(area["boolean_attribute"] == comorbidity_name) & (area[adjpcol] < padjthreshold), "ranked_by"])
maindir = export_folder + ("completeT21onlyLE_completeT21df/" if mode == "T21" else "allLE/")
folders = {"risk files": maindir + comorbidity_name + "/"}
if mode == "T21":
    folders["alldf risk files"] = export_folder + "completeT21onlyLE_alldf/" + comorbidity_name + "/"
summary_file = maindir + "per_phenotype_summaries/summarydf_" + comorbidity_name + ".csv"

if not os.path.exists(summary_file):
    print("FAIL " + mode + " " + comorbidity_name + ": no summary file " + summary_file)
    sys.exit(1)
summary = pd.read_csv(summary_file, index_col=0).set_index("gene_id")
suffix = "__" + comorbidity_name + "__risk.csv"
found = {name: ({f[:-len(suffix)] for f in os.listdir(d) if f.endswith(suffix)} if os.path.isdir(d) else set())
         for name, d in folders.items()}

for name, got in [("summary", set(summary.index))] + list(found.items()):
    miss = expected - got
    extra = got - expected
    if miss:
        problems.append(name + ": missing " + str(len(miss)) + " of " + str(len(expected)) + " genes, e.g. " + sorted(miss)[0])
    if extra:
        problems.append(name + ": " + str(len(extra)) + " genes not linked in the AREA file, e.g. " + sorted(extra)[0])

n_rows = {name: set() for name in folders}
for name, d in folders.items():
    for g in sorted(expected & found[name]):
        risk_col = g + "__" + comorbidity_name + "__risk"
        df = pd.read_csv(d + g + suffix, index_col=0)
        n_rows[name].add(len(df))
        if not set(df[risk_col]) <= {"high", "low"}:
            problems.append(name + " " + g + ": risk labels other than high/low")
            continue
        s = summary.loc[g]
        high = df[df[risk_col] == "high"]
        if len(high) == 0:
            problems.append(name + " " + g + ": no high-risk Participants")
            continue
        cut = high[g].min() if s["riskdirection"] == "high" else high[g].max()
        if name == "risk files":  # leading-edge Participants themselves
            if len(high) != s["total_samples"]:
                problems.append(g + ": " + str(len(high)) + " high rows but summary total_samples " + str(s["total_samples"]))
            if abs(cut - s["cutoff"]) > 1e-9 * max(1.0, abs(cut)):
                problems.append(g + ": cutoff in file " + str(cut) + " vs summary " + str(s["cutoff"]))
        else:  # cutoff applied to everyone: high must be exactly the people past the cutoff
            past = df[g] >= s["cutoff"] if s["riskdirection"] == "high" else df[g] <= s["cutoff"]
            if not (past == (df[risk_col] == "high")).all():
                problems.append(name + " " + g + ": high labels do not match the cutoff")
    if len(n_rows[name]) > 1:
        problems.append(name + ": files have different numbers of Participants: " + str(sorted(n_rows[name])))

print(mode + " " + comorbidity_name + ": " + str(len(expected)) + " linked genes; " +
      "; ".join(name + " " + str(len(found[name])) + " (Participants per file " + str(sorted(n_rows[name])) + ")" for name in folders) +
      "; riskdirection " + repr(summary["riskdirection"].value_counts().to_dict()))
if problems:
    print("FAIL " + mode + " " + comorbidity_name + " (" + str(len(problems)) + " problems):")
    for p in problems[:30]:
        print("  " + p)
    sys.exit(1)
print("OK " + mode + " " + comorbidity_name)
