# After the leading-edge array job: join the per-phenotype summaries into summarydf.csv in each output
# folder (same layout the notebook wrote), and check that every task in the task list finished.
# Usage: python3 combine_leadingedge_summaries.py <leadingedge_tasks.tsv> <export_folder>
import os
import sys
import pandas as pd

tasks = pd.read_csv(sys.argv[1], sep="\t")
export_folder = sys.argv[2]
folder_for = {"T21": "completeT21onlyLE_completeT21df/", "all": "allLE/"}
problems = []

for mode, group in tasks.groupby("mode"):
    maindir = export_folder + folder_for[mode]
    parts = []
    for ph in group["phenotype"]:
        f = maindir + "per_phenotype_summaries/summarydf_" + ph + ".csv"
        if not os.path.exists(f):
            problems.append(mode + " " + ph + ": no summary (task did not finish)")
            continue
        parts.append(pd.read_csv(f, index_col=0))
    if parts:
        combined = pd.concat(parts, ignore_index=True)
        combined.to_csv(maindir + "summarydf.csv")
        print(mode + ": wrote " + maindir + "summarydf.csv (" + str(len(parts)) + " phenotypes, " + str(len(combined)) + " genes; " +
              repr(combined["riskdirection"].value_counts().to_dict()) + ")")

print(str(len(tasks)) + " tasks in " + sys.argv[1])
if problems:
    print("FAIL (" + str(len(problems)) + " unfinished):")
    for p in problems:
        print("  " + p)
    sys.exit(1)
print("ALL OK: every task has a summary")
