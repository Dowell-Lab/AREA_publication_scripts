##Participant Leading Edge Analysis for one phenotype (gene-comorbid pairs)##
# Script version of leadingedgeallareaT21.ipynb (runleadingedgealllinkedgenes) for a single phenotype,
# so it works for HP terms as well as MONDO and can run as one task of an array job.
#   mode T21: filterbycompleteT21=True  -> completeT21onlyLE_completeT21df/ and completeT21onlyLE_alldf/
#   mode all: filterbycompleteT21=False -> allLE/ (every Participant with RNA)
# Changes from the notebook:
#   - mode, phenotype table, AREA file, phenotype and output folder are arguments
#   - negative enrichment: "high" risk is the leading edge itself (rows peak..end of the high-to-low sort);
#     the notebook used index > n - peak, which only matches by chance
#   - completeT21onlyLE_alldf files: risk is set by the expression cutoff (the notebook compared row
#     position to the expression value)
#   - summary goes to summarydf_<phenotype>.csv; combine_leadingedge_summaries.py joins them into summarydf.csv
# Output files keep the notebook's format, so summarycounts.py / leadingedgemembership.ipynb can read them.
#
# Usage: python3 leadingedge_onephenotype.py <T21|all> <phenotype> <area_results.csv> <binary_attribute.csv> <export_folder> [padj]
#   e.g. python3 leadingedge_onephenotype.py T21 HP_Hypotonia \
#          /Shares/down/.../T21_minexp1_mincomobid5T21_HParea_scores_20250918-190536.adjpval.csv \
#          /Shares/down/public/INLCUDE_2024/kallisto_20241030/selfannoated/full_HP_binary_attribute.csv \
#          /Shares/down/public/INLCUDE_2024/AREA_paper_2025/output_data/leadingedge/ 0.01
import os
import sys
import numpy as np
import pandas as pd

mode = sys.argv[1]
if mode not in ("T21", "all"):
    sys.exit("mode must be T21 or all, not " + mode)
comorbidity_name = sys.argv[2]
area_results = sys.argv[3]
binary_file = sys.argv[4]
export_folder = sys.argv[5]
padjthreshold = float(sys.argv[6]) if len(sys.argv) > 6 else 0.01
adjpcol = "p_value_BenjaminiHochberg"

selfannotateddir = "/Shares/down/public/INLCUDE_2024/kallisto_20241030/selfannoated/"
values_file = os.environ.get("VALUES_FILE", selfannotateddir + "kallisto_200401lines_participants_normcounts.csv")
simplewhich_file = os.environ.get("SIMPLEWHICH_FILE", selfannotateddir + "simple_which_T21.csv")
genedf_file = os.environ.get("GENEDF_FILE", "/Shares/down/public/INLCUDE_2024/kallisto_20241030/metadata/gencode.v27.chr_patch_hapl_scaff.annotation.gtf.df")
max_genes = int(os.environ.get("MAX_GENES", "0"))  # >0 only for testing

trapz = getattr(np, "trapezoid", None) or np.trapz


def area_score_norm(ar_ticks):
    '''GSEA like enrichment score using the comorbidity occurrence in the rank as our set (as in the notebook)'''
    ar_score = np.array([1 if i > 0 else 0 for i in ar_ticks])
    total = float(np.sum(ar_score))
    if total == 0:
        return [0, np.zeros(len(ar_score)), np.zeros(len(ar_score)), np.zeros(len(ar_score))]
    binwidth = 1.0 / float(len(ar_score))
    normalized_ar_score = np.multiply(np.divide(ar_score, total), binwidth)
    cumscore = np.cumsum(normalized_ar_score)
    trend = np.append(np.arange(0, 1, 1.0 / float(len(cumscore) - 1)), 1.0)
    trend = np.multiply(trend, binwidth)
    actual_es = (trapz(cumscore) - trapz(trend)) * 2
    return [actual_es, normalized_ar_score, trend, cumscore]


def run_participant_leading_edge_analysis(gene_id, comorbidity_name, merged_data, outdir):
    df = merged_data[['Participant', gene_id, comorbidity_name]].copy()
    df_sorted = df.sort_values(gene_id, ascending=False).reset_index(drop=True)  # HIGH to LOW expression
    thiscomorbidity_binary = df_sorted[comorbidity_name].tolist()
    actual_es, normalized_ar_score, trend, cumscore = area_score_norm(thiscomorbidity_binary)

    running_enrichment = cumscore - trend[:len(cumscore)]
    mean_dist = np.mean(running_enrichment)
    median_dist = np.median(running_enrichment)
    max_dist = np.max(running_enrichment)
    max_enrichment_pos = int(np.argmax(np.abs(running_enrichment)))
    max_enrichment_score = running_enrichment[max_enrichment_pos]

    n = len(df_sorted)
    if actual_es > 0:
        # comorbid Participants enriched at HIGH expression: leading edge = top rows up to the peak
        leading_edge = np.arange(n) <= max_enrichment_pos
    else:
        # comorbid Participants enriched at LOW expression: leading edge = peak to the bottom
        leading_edge = np.arange(n) >= max_enrichment_pos
    risk_col = gene_id + "__" + comorbidity_name + "__risk"
    df_sorted[risk_col] = np.where(leading_edge, "high", "low")
    risky = df_sorted.loc[leading_edge, gene_id]
    cuttoff = risky.min() if actual_es > 0 else risky.max()

    os.makedirs(outdir + comorbidity_name + "/", exist_ok=True)
    df_sorted.to_csv(outdir + comorbidity_name + "/" + risk_col + ".csv")
    n_true_le = int(df_sorted.loc[leading_edge, comorbidity_name].astype(int).sum())
    return {'area_enrichment_score': actual_es, 'peak_position': max_enrichment_pos + 1,
            'peak_enrichment_score': max_enrichment_score, 'cuttoff': cuttoff,
            'mean_dist': mean_dist, 'median_dist': median_dist, 'max_dist': max_dist,
            'n_leading_edge': int(leading_edge.sum()), 'n_leading_edge_true': n_true_le}


if __name__ == "__main__":
    for f in [area_results, binary_file, values_file, simplewhich_file, genedf_file]:
        if not os.path.exists(f):
            sys.exit("Missing input: " + f)

    simplewhich = pd.read_csv(simplewhich_file, index_col=0)
    completeT21Participates = simplewhich[simplewhich["genotype"] == "T21"]

    area_resultsdf = pd.read_csv(area_results)
    area_sig = area_resultsdf[(area_resultsdf["boolean_attribute"] == comorbidity_name) & (area_resultsdf[adjpcol] < padjthreshold)]
    if len(area_sig) == 0:
        sys.exit(comorbidity_name + " has no genes with " + adjpcol + " < " + str(padjthreshold) + " in " + area_results)
    area_sig = area_sig.sort_values(adjpcol)
    genedf = pd.read_csv(genedf_file)
    genedfchr21 = genedf[genedf["chrom"] == "chr21"]
    # same order as the notebook: genes off chr21 first, then chr21
    gene_ids = list(area_sig.loc[~area_sig["ranked_by"].isin(genedfchr21["gene_id"]), "ranked_by"].unique()) + \
               list(area_sig.loc[area_sig["ranked_by"].isin(genedfchr21["gene_id"]), "ranked_by"].unique())
    if max_genes > 0:
        gene_ids = gene_ids[:max_genes]
    print(comorbidity_name + ": " + str(len(gene_ids)) + " genes with " + adjpcol + " < " + str(padjthreshold), flush=True)

    oricount_matrix = pd.read_csv(values_file, index_col=0, usecols=lambda c: c in ["Unnamed: 0", "Participant"] or c in set(gene_ids))
    oricomorbid_matrix_all = pd.read_csv(binary_file, index_col=0)
    missing = [g for g in gene_ids if g not in oricount_matrix.columns]
    if missing:
        sys.exit(str(len(missing)) + " genes not in " + values_file + ", e.g. " + missing[0])

    all_comorbid = oricomorbid_matrix_all[oricomorbid_matrix_all["Participant"].isin(oricount_matrix["Participant"])]
    all_merged_data = pd.merge(oricount_matrix, all_comorbid[["Participant", comorbidity_name]], on='Participant')
    if mode == "T21":
        merged_data = all_merged_data[all_merged_data["Participant"].isin(completeT21Participates["Participant"])]
        outdir = export_folder + "completeT21onlyLE_completeT21df/"
        newoutdir = export_folder + "completeT21onlyLE_alldf/"
        os.makedirs(newoutdir + comorbidity_name + "/", exist_ok=True)
    else:
        merged_data = all_merged_data
        outdir = export_folder + "allLE/"
        newoutdir = None
    print(mode + " Participants: " + str(len(merged_data)) + ", with " + comorbidity_name + ": " +
          str(int(merged_data[comorbidity_name].astype(int).sum())) + "; all Participants: " + str(len(all_merged_data)), flush=True)
    summary_rows = []
    for k, gene_id in enumerate(gene_ids):
        r = run_participant_leading_edge_analysis(gene_id, comorbidity_name, merged_data, outdir)
        riskdirection = "high" if r["area_enrichment_score"] > 0 else "low"
        summary_rows.append({
            "gene_id": gene_id, "comorbid": comorbidity_name,
            "cutoff": r["cuttoff"], "riskdirection": riskdirection,
            "peak_enrichment_score": r["peak_enrichment_score"],
            "area_enrichment_score": r["area_enrichment_score"],
            "median_dist": r["median_dist"], "mean_dist": r["mean_dist"], "max_dist": r["max_dist"],
            "total_samples": r["n_leading_edge"], "total_samples_true": r["n_leading_edge_true"]})

        if newoutdir is None:
            continue
        # T21 cutoff applied to every Participant with RNA (D21, T21, mosaic, ...)
        risk_col = gene_id + "__" + comorbidity_name + "__risk"
        df = all_merged_data[['Participant', gene_id, comorbidity_name]].copy()
        df_sorted = df.sort_values(gene_id, ascending=False).reset_index(drop=True)
        if riskdirection == "high":
            df_sorted[risk_col] = np.where(df_sorted[gene_id] >= r["cuttoff"], "high", "low")
        else:
            df_sorted[risk_col] = np.where(df_sorted[gene_id] <= r["cuttoff"], "high", "low")
        df_sorted.to_csv(newoutdir + comorbidity_name + "/" + risk_col + ".csv")
        if (k + 1) % 500 == 0:
            print(str(k + 1) + "/" + str(len(gene_ids)) + " genes done", flush=True)

    summarydf = pd.DataFrame(summary_rows)
    os.makedirs(outdir + "per_phenotype_summaries/", exist_ok=True)
    summary_file = outdir + "per_phenotype_summaries/summarydf_" + comorbidity_name + ".csv"
    summarydf.to_csv(summary_file)
    print("Wrote " + summary_file + " (" + str(len(summarydf)) + " genes)", flush=True)
