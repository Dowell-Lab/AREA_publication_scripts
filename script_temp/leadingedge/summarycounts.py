import sys
import pandas as pd
import os
from functools import reduce
import itertools
from tqdm import tqdm   
from time import perf_counter
from math import factorial

def comb(n, k):
    if k < 0 or n < 0:
        raise ValueError("n and k must be non-negative")
    if k > n:
        return 0
    k = min(k, n - k)  # symmetry
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - (k - i)
        den *= i
    return num // den

#read in the files
selfannotateddir = "/Shares/down/public/INLCUDE_2024/kallisto_20241030/selfannoated/"
ledir = "/Shares/down/public/INLCUDE_2024/AREA_paper_2025/output_data/leadingedge/"

diseasedata = pd.read_csv(selfannotateddir+"MONDOdisease_genotype_counts_MONDO.csv")
simple_which_df = pd.read_csv(selfannotateddir+"simple_which_T21.csv")
include_participant_with_RNAdf = pd.read_csv(selfannotateddir+"include_participant_with_RNA.csv", names=["Participant"])


mondo = selfannotateddir+"full_MONDO_binary_attribute.csv"
values_file = selfannotateddir+"kallisto_200401lines_participants_normcounts.csv"

#define the file paths
base_path = "/Shares/down/public/INLCUDE_2024/AREA_paper_2025/output_data/AREA_output/" #change based on which patients/chrom we are using
area_results_file_T21 = base_path+"254T21_WG_filterednormcounts_filteredconfounding_MONDO_area_scores_20260115-141713.adjpval.csv"
area_results_file_all = base_path+"new_400all_WG_filterednormcounts_filteredconfounding_MONDO_area_scores_20260122-171401.adjpval.csv"


area_results_T21df = pd.read_csv(area_results_file_T21)
area_results_alldf = pd.read_csv(area_results_file_all)
area_results = pd.concat([area_results_T21df, area_results_alldf])
area_bools = area_results["boolean_attribute"].unique()
area_geneids = area_results["ranked_by"].unique()
comorbidsfromcompleteT21 = area_results_T21df["boolean_attribute"].unique()
comorbidsfromall = area_results_alldf["boolean_attribute"].unique()

genedf = pd.read_csv(
    "/Shares/down/public/INLCUDE_2024/kallisto_20241030/metadata/gencode.v27.chr_patch_hapl_scaff.annotation.gtf.df",
)
genedf_switchnames = genedf[["gene_id", "gene_name"]].drop_duplicates()
genedfchr21 = genedf[genedf["chrom"]=="chr21"]
genedfchr21 = genedfchr21.sort_values("start")

simple_which_df_with_RNA = simple_which_df[
    simple_which_df["Participant"].isin(
            include_participant_with_RNAdf["Participant"]
        )
    ]
    
    # n per genotype (number of rows / participants per genotype)
n_per_genotype = (
        simple_which_df_with_RNA
            .groupby("genotype")["Participant"].size().reset_index(name="n")
    )


def counts_per_comorbid_per_genotype(diseasedata, n_per_genotype, onecomorbid = "MONDO_Alzheimer_disease"):
    dfallvars = diseasedata[["genotype", onecomorbid]]
    dfallvars = n_per_genotype.merge(dfallvars, on="genotype")
    dfallvars[onecomorbid+"_True"] = dfallvars[onecomorbid]
    dfallvars[onecomorbid+"_False"] = dfallvars["n"]- dfallvars[onecomorbid]
    long = dfallvars.melt(
        id_vars="genotype",
        value_vars=[
            onecomorbid+"_True",
            onecomorbid+"_False",
        ],
        var_name="dis_flag",
        value_name="n_cat",
    )
    long["status"] = long["dis_flag"].str.rsplit("_", n=1).str[-1]  # True / False
    wide = long.pivot_table(
        index=[],
        columns=["genotype", "status"],
        values="n_cat",
        aggfunc="first",
    )
    
    # ('D21','True') -> 'D21_True'
    wide.columns = [f"{geno}_{status}" for geno, status in wide.columns]
    wide = wide.reset_index(drop=True)
    wide["MONDO"]=onecomorbid
    return wide

def counts_all_comorbids():
    collectcounts = []
    comorbids = [cn for cn in area_bools]
    for onecomorbid in comorbids:
        wide = counts_per_comorbid_per_genotype(diseasedata, n_per_genotype, onecomorbid)
        collectcounts.append(wide)
    countspergenotypepercomorbid = pd.concat(collectcounts)
    return countspergenotypepercomorbid
    

def getensmblname(gene_name):
    genedfthisgene = genedf_switchnames[genedf_switchnames["gene_name"]==gene_name]
    print(genedfthisgene)
    ensb_gene = genedfthisgene["gene_id"].to_list()[0]
    return ensb_gene

def gatheragenemondo(outdir, comorbidity_name, gene_name):
    ensb_gene = getensmblname(gene_name)
    fn_gene = outdir+comorbidity_name+"/"+ensb_gene+"__"+comorbidity_name+"__risk.csv"
    df = pd.read_csv(fn_gene, index_col=0)
    return df    

def membershipfromonegeneonecomorbid(onecomorbid, gene_name):
    if onecomorbid in comorbidsfromcompleteT21:
        outdir = ledir+"completeT21only/"
    else: 
        outdir = ledir+"all/"
    df = gatheragenemondo(outdir, onecomorbid, gene_name)
    return df
    

def percenttwogenecomorbid(ensb_geneB, ensb_geneC, comorbidity_name, geneB, geneC):
    dfallvars, risk_col1, risk_col2 = gatherallvars(ensb_geneB, ensb_geneC, comorbidity_name, geneB, geneC)
    frac_true = dfallvars[comorbidity_name].mean()
    pct_true_overall = frac_true * 100
    grp = dfallvars.groupby([risk_col1, risk_col2])
    summary = grp[comorbidity_name].agg(
    n='size',          # number of rows in group
    pct_true=lambda x: x.mean() * 100
    ).reset_index()
    summary = pd.DataFrame(summary)
    summary.rename(columns={'pct_true': 'pct_true_comorbidity'}, inplace=True)
    return summary, pct_true_overall


def gatherallrisks(innerdir, onecomorbid):
    gatherdirname = ledir+innerdir+"/"+onecomorbid
    fns = [fn for fn in os.listdir(gatherdirname) if fn.find("ENSG0")>-1]
    dfLIST = []
    for i, fn in enumerate(fns):
        gene_id = fn.split("__")[0]
        riskcol = fn.strip(".csv")
        df = pd.read_csv(gatherdirname+"/"+fn, index_col=0)
        if i==0:
            dfLIST.append(df[["Participant", onecomorbid, riskcol]])
        else:
            dfLIST.append(df[["Participant", riskcol]])
    riskdf = reduce(lambda left, right: pd.merge(left, right, on="Participant"),
                    dfLIST)
    return riskdf

def compute_risk_cats(onecomorbid, riskdf):
    cns = [cn for cn in riskdf.columns if cn!="Participant" and cn!=onecomorbid]
    gids = [cn.split("__")[0] for cn in cns]
    members = []
    for gene_id in gids:
        risk_col = gene_id + "__"+ onecomorbid + "__risk"
        miniriskdf = riskdf[["Participant", onecomorbid, risk_col]]
        counts = (
            miniriskdf
            .groupby([onecomorbid, risk_col])["Participant"]  # group by 2 cols
            .count()                                          # count rows
        )
        counts = counts.reset_index()
        counts["group"] = counts[onecomorbid].astype(str)+"_"+counts[risk_col]
        #counts = counts[["Participant", "group"]]
        membership = (
        counts
        .pivot_table(
            index=None,                  # one row only
            columns=["group"],   # or just "group" if that’s your column
            values="Participant",
            aggfunc="sum",
            fill_value=0,
        )
        )
    
        # flatten MultiIndex columns ('False','high') -> 'False_high'
        membership = membership.reset_index(drop=True)
        membership["MONDO"] = onecomorbid
        membership["gene_id"] = gene_id
        members.append(membership)
    allmembership = pd.concat(members)
    return allmembership

def compute_risk_cats_twogenes(onecomorbid, riskdf):
    cns = [cn for cn in riskdf.columns if cn!="Participant" and cn!=onecomorbid]
    gids = [cn.split("__")[0] for cn in cns]
    members = []
    n = len(gids)
    combs = itertools.combinations(gids, 2)
    prev_time = perf_counter()
    total = comb(n, 2)
    for i, (gene_id1, gene_id2) in enumerate(combs):
        start = perf_counter()
        risk_col1 = gene_id1 + "__"+ onecomorbid + "__risk"
        risk_col2 = gene_id2 + "__"+ onecomorbid + "__risk"
        miniriskdf = riskdf[["Participant", onecomorbid, risk_col1, risk_col2]]
        counts = (
            miniriskdf
            .groupby([onecomorbid, risk_col1, risk_col2])["Participant"]  # group by 3 cols
            .count()                                          # count rows
        )
        counts = counts.reset_index()
        counts["group"] = counts[onecomorbid].astype(str)+"_"+counts[risk_col1]+"_"+counts[risk_col2]
        membership = (
        counts.pivot_table(
            index=None,                  # one row only
            columns=["group"],   # or just "group" if that’s your column
            values="Participant",
            aggfunc="sum",
            fill_value=0,))
        membership = membership.reset_index(drop=True)
        membership["MONDO"] = onecomorbid
        membership["gene_id1"] = gene_id1
        membership["gene_id2"] = gene_id2
        members.append(membership)
        if i % 10000 == 0 or i == total:
            end = perf_counter()
            avg_since_last = end - prev_time
            iter_time = end - start
            print(avg_since_last)
            print(
            f"{i}/{total} ({i/total:.2%}) done; "
            f"last iter {iter_time:.3f}s; "
            f"avg since last report {avg_since_last/10000:.3f}s/iter"
            )
            prev_time = end
    allmembership = pd.concat(members)
    return allmembership


if __name__ == "__main__":
	innerdir = sys.argv[1]
	onecomorbid = sys.argv[2]
	riskdf = gatherallrisks(innerdir, onecomorbid)
	allmembership1gene = compute_risk_cats(onecomorbid, riskdf)
	gatherdirname = ledir+innerdir+"/"+onecomorbid+"/"
	allmembership1gene.to_csv(gatherdirname+"n_values_one_gene.csv")
	allmembership2gene = compute_risk_cats_twogenes(onecomorbid, riskdf)
	allmembership2gene.to_csv(gatherdirname+"n_values_two_genes.csv")
	

	
