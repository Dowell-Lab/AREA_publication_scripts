# Build leadingedge_tasks.tsv: one row per leading-edge task (mode, phenotype, AREA file, binary file),
# for every phenotype with at least one gene at BH < padj in each AREA run. Tab-separated because some
# phenotype names contain commas. Row order = SLURM array index (row 1 = task 0).
# Usage: python3 make_leadingedge_tasks.py <local_dir_with_area_files> [padj]
#   (reads local copies of the AREA files; writes baffin paths into the task list)
import sys
import pandas as pd

local_dir = sys.argv[1].rstrip("/") + "/"
padj = float(sys.argv[2]) if len(sys.argv) > 2 else 0.01
area_dir = "/Shares/down/public/INLCUDE_2024/AREA_paper_2025/output_data/AREA_output/"
selfannotateddir = "/Shares/down/public/INLCUDE_2024/kallisto_20241030/selfannoated/"
runs = [
    # mode, AREA file, binary attribute file, which phenotypes
    ("T21", "254T21_WG_filterednormcounts_filteredconfounding_MONDO_area_scores_20260115-141713.adjpval.csv", "full_MONDO_binary_attribute.csv", None),
    ("all", "new_400all_WG_filterednormcounts_filteredconfounding_MONDO_area_scores_20260122-171401.adjpval.csv", "full_MONDO_binary_attribute.csv", None),
    ("T21", "T21_minexp1_mincomobid5T21_HParea_scores_20250918-190536.adjpval.csv", "full_HP_binary_attribute.csv", ["HP_Hypotonia"]),
]
rows = []
for mode, area_file, binary_file, only in runs:
    a = pd.read_csv(local_dir + area_file, usecols=["boolean_attribute", "p_value_BenjaminiHochberg"])
    n = a[a["p_value_BenjaminiHochberg"] < padj].groupby("boolean_attribute").size()
    for ph, k in n.items():
        if only is None or ph in only:
            rows.append({"mode": mode, "phenotype": ph, "area_file": area_dir + area_file,
                         "binary_file": selfannotateddir + binary_file, "n_genes": int(k)})
tasks = pd.DataFrame(rows)
tasks.to_csv("leadingedge_tasks.tsv", sep="\t", index=False)
print(str(len(tasks)) + " tasks; array indices 0-" + str(len(tasks) - 1) + "; " + str(tasks["n_genes"].sum()) + " gene-phenotype pairs")
print(tasks.groupby("mode")["n_genes"].agg(["count", "sum", "max"]))
