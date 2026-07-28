import pandas as pd
import os
from tqdm import tqdm
import time
import numpy as np
import plotly.express as px
from scipy.stats import chi2_contingency  
import numpy as np


id_cols = ["disorder", "Ri_gene", "Rj_gene"]

three_way = [
        "tDRiRj", "tDRinRj", "tDnRiRj", "tDnRinRj",
        "tnDRiRj", "tnDRinRj", "tnDnRiRj", "tnDnRinRj",
    ]

two_way = [
        "tDRi", "tDnRi", "tnDRi", "tnDnRi",
        "tDRj", "tDnRj", "tnDRj", "tnDnRj",
        "tRiRj", "tnRinRj", "tnRiRj", "tRinRj"
    ]

one_way = [
        "tD", "tnD",
        "tRi", "tnRi",
        "tRj", "tnRj",
    ]


def load_disease_directory(disease_dir):
    files = [f for f in os.listdir(disease_dir) if f.endswith("__risk.csv")]
    if len(files) == 0:
        raise ValueError(f"No risk CSVs found in {disease_dir}")

    first_df = pd.read_csv(os.path.join(disease_dir, files[0]), index_col=0)
    disease_col = [c for c in first_df.columns if c.startswith("MONDO_")][0]
    merged = first_df[["Participant", disease_col]].copy()

    risk_cols = []
    for f in tqdm(files, desc="Loading gene files"):
        df = pd.read_csv(os.path.join(disease_dir, f), index_col=0)
        gene_id = f.split("__")[0]
        risk_col = [c for c in df.columns if c.endswith("__risk")][0]

        tmp = df[["Participant", risk_col]].copy()
        tmp = tmp.rename(columns={risk_col: gene_id})
        risk_cols.append(tmp)

    # merge all risk columns on Participant at once
    risk_df = risk_cols[0]
    for tmp in risk_cols[1:]:
        risk_df = risk_df.merge(tmp, on="Participant", how="outer")

    merged = merged.merge(risk_df, on="Participant", how="inner")
    merged = merged.set_index("Participant")
    risk_cols = [c for c in merged.columns if c != disease_col]
    merged[disease_col] = merged[disease_col].astype(int)
    mapping = {"high": 1, "low": 0}
    merged[risk_cols] =merged[risk_cols].replace(mapping)
    merged[risk_cols] = merged[risk_cols].astype("int8")  # optional, saves 
    return merged, disease_col

def pairwise_risk_totals_with_D_counts(merged_df, disease_col):
    # Separate D and risk matrix
    risk_cols = [c for c in merged_df.columns if c != disease_col]
    X = merged_df[risk_cols].to_numpy(dtype=np.int8)      # (n_ind, n_genes)
    D = merged_df[disease_col].to_numpy(dtype=np.int8)    # (n_ind,)
    n_genes = X.shape[1]

    # All unordered pairs (i < j)
    idx_i, idx_j = np.triu_indices(n_genes, k=1)
    cols_i = np.array(risk_cols)[idx_i]
    cols_j = np.array(risk_cols)[idx_j]

    # Risk indicators for each pair
    Ri = X[:, idx_i]           # (n_ind, n_pairs)
    Rj = X[:, idx_j]           # (n_ind, n_pairs)

    # 3-way cells as in your D/Ri/Rj notation
    # D=1, Ri=1, Rj=1 etc.
    D1 = (D == 1)[:, None]
    D0 = (D == 0)[:, None]

    DRiRj    = (D1 & (Ri == 1) & (Rj == 1))   # tDRiRj
    DRinRj   = (D1 & (Ri == 1) & (Rj == 0))   # tDRinRj
    DnRiRj   = (D1 & (Ri == 0) & (Rj == 1))   # tDnRiRj
    DnRinRj  = (D1 & (Ri == 0) & (Rj == 0))   # tDnRinRj

    nDRiRj   = (D0 & (Ri == 1) & (Rj == 1))   # tnDRiRj
    nDRinRj  = (D0 & (Ri == 1) & (Rj == 0))   # tnDRinRj
    nDnRiRj  = (D0 & (Ri == 0) & (Rj == 1))   # tnDnRiRj
    nDnRinRj = (D0 & (Ri == 0) & (Rj == 0))   # tnDnRinRj

    # Collapse to counts per pair
    tDRiRj    = DRiRj.sum(axis=0)
    tDRinRj   = DRinRj.sum(axis=0)
    tDnRiRj   = DnRiRj.sum(axis=0)
    tDnRinRj  = DnRinRj.sum(axis=0)

    tnDRiRj   = nDRiRj.sum(axis=0)
    tnDRinRj  = nDRinRj.sum(axis=0)
    tnDnRiRj  = nDnRiRj.sum(axis=0)
    tnDnRinRj = nDnRinRj.sum(axis=0)

    # Optional: 2-way Ri/Rj totals (ignoring D)
    RiRj   = (Ri == 1) & (Rj == 1)
    RinRj  = (Ri == 1) & (Rj == 0)
    nRiRj  = (Ri == 0) & (Rj == 1)
    nRinRj = (Ri == 0) & (Rj == 0)

    tRiRj   = RiRj.sum(axis=0)
    tRinRj  = RinRj.sum(axis=0)
    tnRiRj  = nRiRj.sum(axis=0)
    tnRinRj = nRinRj.sum(axis=0)

    # Build one row per pair with all counts
    results = pd.DataFrame({
        "disorder":disease_col,
        "Ri_gene": cols_i,
        "Rj_gene": cols_j,
        "tRiRj":   tRiRj,
        "tRinRj":  tRinRj,
        "tnRiRj":  tnRiRj,
        "tnRinRj": tnRinRj,
        "tDRiRj":    tDRiRj,
        "tDRinRj":   tDRinRj,
        "tDnRiRj":   tDnRiRj,
        "tDnRinRj":  tDnRinRj,
        "tnDRiRj":   tnDRiRj,
        "tnDRinRj":  tnDRinRj,
        "tnDnRiRj":  tnDnRiRj,
        "tnDnRinRj": tnDnRinRj,
    })

    return results


def add_all_totals_from_3way(results):
    """
    Starting from a table with only 3-way D/Ri/Rj counts:
      tDRiRj, tDRinRj, tDnRiRj, tDnRinRj,
      tnDRiRj, tnDRinRj, tnDnRiRj, tnDnRinRj

    add:
      tall,
      2-way totals D×Ri, D×Rj,
      1-way totals D, Ri, Rj.
    """
    results = results.copy()

    # --- tall: total N per pair (sum of all 8 cells)
    results["tall"] = (
        results["tDRiRj"] + results["tDRinRj"] +
        results["tDnRiRj"] + results["tDnRinRj"] +
        results["tnDRiRj"] + results["tnDRinRj"] +
        results["tnDnRiRj"] + results["tnDnRinRj"]
    )

    # --- 2-way totals D × Ri
    results["tDRi"]   = results["tDRiRj"]   + results["tDRinRj"]
    results["tDnRi"]  = results["tDnRiRj"]  + results["tDnRinRj"]
    results["tnDRi"]  = results["tnDRiRj"]  + results["tnDRinRj"]
    results["tnDnRi"] = results["tnDnRiRj"] + results["tnDnRinRj"]

    # --- 2-way totals D × Rj
    results["tDRj"]   = results["tDRiRj"]   + results["tDnRiRj"]
    results["tDnRj"]  = results["tDRinRj"]  + results["tDnRinRj"]
    results["tnDRj"]  = results["tnDRiRj"]  + results["tnDnRiRj"]
    results["tnDnRj"] = results["tnDRinRj"] + results["tnDnRinRj"]

    # --- 1-way totals for D
    results["tD"] = (
        results["tDRiRj"]  +
        results["tDRinRj"] +
        results["tDnRiRj"] +
        results["tDnRinRj"]
    )
    results["tnD"] = (
        results["tnDRiRj"]  +
        results["tnDRinRj"] +
        results["tnDnRiRj"] +
        results["tnDnRinRj"]
    )

    # --- 1-way totals for Ri (sum over D and Rj)
    results["tRi"] = (
        results["tDRiRj"]   +
        results["tDRinRj"]  +
        results["tnDRiRj"]  + 
        results["tnDRinRj"]
    )
    results["tnRi"] = (
        results["tDnRiRj"]   +
        results["tDnRinRj"]  +
        results["tnDnRiRj"]  +
        results["tnDnRinRj"]
    )

    # --- 1-way totals for Rj (sum over D and Ri)
    results["tRj"] = (
        results["tDRiRj"]   +
        results["tDnRiRj"]  +
        results["tnDRiRj"]  +
        results["tnDnRiRj"]
    )
    results["tnRj"] = (
        results["tDRinRj"]   +
        results["tDnRinRj"]  +
        results["tnDRinRj"]  +
        results["tnDnRinRj"]
    )

    # Reorder columns


    new_order = id_cols + three_way + two_way + one_way + ["tall"]
    # keep any unexpected extra columns at the end
    remaining = [c for c in results.columns if c not in new_order]
    results = results[new_order + remaining]
    totalsdf = results
    onewaytotalsdf = results[id_cols+one_way]
    Ritable = onewaytotalsdf[["Ri_gene","tRi","tnRi"]].drop_duplicates()
    Rjtable = onewaytotalsdf[["Rj_gene","tRj","tnRj"]].drop_duplicates()
    twowaytotalsdf = results[id_cols+two_way]
    twowaytotalsdf = twowaytotalsdf.drop_duplicates()
    threewaytotalsdf = results[id_cols+three_way]
    return results, onewaytotalsdf, twowaytotalsdf, threewaytotalsdf



def obs_probabilityofand(counts_df):
    """
    From the counts table (with add_all_totals_from_3way applied),
    return a new dataframe of observed probabilities:
      PobsXXX = tXXX / tall
    ID columns are unchanged.
    """
    df = counts_df.copy()

    id_cols = ["disorder", "Ri_gene", "Rj_gene"]

    # count columns to convert: all starting with 't' except 'tall'
    count_cols = [c for c in df.columns if c.startswith("t") and c != "tall"]

    prob_df = df[id_cols].copy()

    # divide by tall
    prob_values = df[count_cols].div(df["tall"], axis=0)

    # rename tXXX -> PobsXXX
    prob_values = prob_values.rename(columns={c: "Pobs" + c[1:] for c in count_cols})

    # combine
    prob_df = pd.concat([prob_df, prob_values], axis=1)

    return prob_df




def obs_probabilityofgiven(totalsdf):
    """
    From totalsdf (with add_all_totals_from_3way applied), compute
    a wide set of observed conditional probabilities, including:

      P(D | Ri), P(D | ~Ri), P(D | Rj), P(D | ~Rj),
      P(D | Ri,Rj), P(D | Ri,~Rj), P(D | ~Ri,Rj), P(D | ~Ri,~Rj),
      P(Ri | D), P(Ri | ~D), P(Rj | D), P(Rj | ~D),
      P(Ri | Rj), P(Ri | ~Rj), P(~Ri | Rj), P(~Ri | ~Rj),
      P(Rj | Ri), P(Rj | ~Ri), P(~Rj | Ri), P(~Rj | ~Ri).

    Returns a dataframe with ID columns plus these conditionals.
    """
    df = totalsdf.copy()
    id_cols = ["disorder", "Ri_gene", "Rj_gene"]

    # Convenience: safe division helper
    def safe_div(num, den):
        return num / den.where(den != 0, np.nan)

    # ---- Condition on Ri / ~Ri ----
    P_D_given_Ri   = safe_div(df["tDRi"],   df["tRi"])
    P_D_given_nRi  = safe_div(df["tDnRi"],  df["tnRi"])

    # ---- Condition on Rj / ~Rj ----
    P_D_given_Rj   = safe_div(df["tDRj"],   df["tRj"])
    P_D_given_nRj  = safe_div(df["tDnRj"],  df["tnRj"])

    # ---- Condition on all four Ri/Rj combos ----
    P_D_given_RiRj    = safe_div(df["tDRiRj"],   df["tRiRj"])
    P_D_given_RinRj   = safe_div(df["tDRinRj"],  df["tRinRj"])
    P_D_given_nRiRj   = safe_div(df["tDnRiRj"],  df["tnRiRj"])
    P_D_given_nRinRj  = safe_div(df["tDnRinRj"], df["tnRinRj"])

    # ---- Reverse: condition on D / ~D for Ri ----
    P_Ri_given_D   = safe_div(df["tDRi"],   df["tD"])
    P_Ri_given_nD  = safe_div(df["tnDRi"],  df["tnD"])
    P_nRi_given_D  = safe_div(df["tDnRi"],  df["tD"])
    P_nRi_given_nD = safe_div(df["tnDnRi"], df["tnD"])

    # ---- Reverse: condition on D / ~D for Rj ----
    P_Rj_given_D   = safe_div(df["tDRj"],   df["tD"])
    P_Rj_given_nD  = safe_div(df["tnDRj"],  df["tnD"])
    P_nRj_given_D  = safe_div(df["tDnRj"],  df["tD"])
    P_nRj_given_nD = safe_div(df["tnDnRj"], df["tnD"])

    # ---- Condition on Rj / ~Rj for Ri ----
    P_Ri_given_Rj    = safe_div(df["tRiRj"],   df["tRj"])
    P_Ri_given_nRj   = safe_div(df["tRinRj"],  df["tnRj"])
    P_nRi_given_Rj   = safe_div(df["tnRiRj"],  df["tRj"])
    P_nRi_given_nRj  = safe_div(df["tnRinRj"], df["tnRj"])

    # ---- Condition on Ri / ~Ri for Rj ----
    P_Rj_given_Ri    = safe_div(df["tRiRj"],   df["tRi"])
    P_Rj_given_nRi   = safe_div(df["tnRiRj"],  df["tnRi"])
    P_nRj_given_Ri   = safe_div(df["tRinRj"],  df["tRi"])
    P_nRj_given_nRi  = safe_div(df["tnRinRj"], df["tnRi"])

    out = df[id_cols].copy()
    out = out.assign(
        # D given Ri/Rj combinations
        P_D_given_Ri=P_D_given_Ri,
        P_D_given_nRi=P_D_given_nRi,
        P_D_given_Rj=P_D_given_Rj,
        P_D_given_nRj=P_D_given_nRj,
        P_D_given_RiRj=P_D_given_RiRj,
        P_D_given_RinRj=P_D_given_RinRj,
        P_D_given_nRiRj=P_D_given_nRiRj,
        P_D_given_nRinRj=P_D_given_nRinRj,

        # Ri conditionals on D
        P_Ri_given_D=P_Ri_given_D,
        P_Ri_given_nD=P_Ri_given_nD,
        P_nRi_given_D=P_nRi_given_D,
        P_nRi_given_nD=P_nRi_given_nD,

        # Rj conditionals on D
        P_Rj_given_D=P_Rj_given_D,
        P_Rj_given_nD=P_Rj_given_nD,
        P_nRj_given_D=P_nRj_given_D,
        P_nRj_given_nD=P_nRj_given_nD,

        # Ri conditionals on Rj
        P_Ri_given_Rj=P_Ri_given_Rj,
        P_Ri_given_nRj=P_Ri_given_nRj,
        P_nRi_given_Rj=P_nRi_given_Rj,
        P_nRi_given_nRj=P_nRi_given_nRj,

        # Rj conditionals on Ri
        P_Rj_given_Ri=P_Rj_given_Ri,
        P_Rj_given_nRi=P_Rj_given_nRi,
        P_nRj_given_Ri=P_nRj_given_Ri,
        P_nRj_given_nRi=P_nRj_given_nRi,
    )

    return out


def expected_probabilityofand(counts_df):
    """
    From the counts table with tall and all 1-/2-/3-way totals, compute:

      1-way (observed marginals, reused for independence calculations):
        PindD, PindnD, PindRi, PindnRi, PindRj, PindnRj

      2-way (expected under independence):
        PexpDRi, PexpDnRi, PexpnDRi, PexpnDnRi,
        PexpDRj, PexpDnRj, PexpnDRj, PexpnDnRj,
        PexpRiRj, PexpnRinRj, PexpnRiRj, PexpRinRj,

      3-way (expected under full independence):
        PexpDRiRj, PexpDRinRj, PexpDnRiRj, PexpDnRinRj,
        PexpnDRiRj, PexpnDRinRj, PexpnDnRiRj, PexpnDnRinRj
    """
    df = counts_df.copy()

    id_cols = ["disorder", "Ri_gene", "Rj_gene"]
    tall = df["tall"]

    # --- 1-way observed marginals (Pind*) ---
    PindD   = df["tD"]   / tall
    PindnD  = df["tnD"]  / tall
    PindRi  = df["tRi"]  / tall
    PindnRi = df["tnRi"] / tall
    PindRj  = df["tRj"]  / tall
    PindnRj = df["tnRj"] / tall

    # --- 2-way expected probabilities (independence) ---
    PexpDRi   = PindD  * PindRi
    PexpDnRi  = PindD  * PindnRi
    PexpnDRi  = PindnD * PindRi
    PexpnDnRi = PindnD * PindnRi

    PexpDRj   = PindD  * PindRj
    PexpDnRj  = PindD  * PindnRj
    PexpnDRj  = PindnD * PindRj
    PexpnDnRj = PindnD * PindnRj
    
    PexpRiRj   = PindRi  * PindRj
    PexpnRinRj  = PindnRi  * PindnRj
    PexpnRiRj  = PindnRi * PindRj
    PexpRinRj = PindRi * PindnRj

    # --- 3-way expected probabilities (full independence) ---
    PexpDRiRj    = PindD  * PindRi  * PindRj
    PexpDRinRj   = PindD  * PindRi  * PindnRj
    PexpDnRiRj   = PindD  * PindnRi * PindRj
    PexpDnRinRj  = PindD  * PindnRi * PindnRj

    PexpnDRiRj   = PindnD * PindRi  * PindRj
    PexpnDRinRj  = PindnD * PindRi  * PindnRj
    PexpnDnRiRj  = PindnD * PindnRi * PindRj
    PexpnDnRinRj = PindnD * PindnRi * PindnRj

    out = df[id_cols].copy()
    out = out.assign(
        # 1-way (Pind*)
        PindD=PindD, PindnD=PindnD,
        PindRi=PindRi, PindnRi=PindnRi,
        PindRj=PindRj, PindnRj=PindnRj,
        # 2-way (Pexp*)
        PexpDRi=PexpDRi, PexpDnRi=PexpDnRi,
        PexpnDRi=PexpnDRi, PexpnDnRi=PexpnDnRi,
        PexpDRj=PexpDRj, PexpDnRj=PexpDnRj,
        PexpnDRj=PexpnDRj, PexpnDnRj=PexpnDnRj,
        PexpRiRj=PexpRiRj, PexpnRinRj=PexpnRinRj, 
        PexpnRiRj=PexpnRiRj, PexpRinRj=PexpRinRj,
        # 3-way (Pexp*)
        PexpDRiRj=PexpDRiRj, PexpDRinRj=PexpDRinRj,
        PexpDnRiRj=PexpDnRiRj, PexpDnRinRj=PexpDnRinRj,
        PexpnDRiRj=PexpnDRiRj, PexpnDRinRj=PexpnDRinRj,
        PexpnDnRiRj=PexpnDnRiRj, PexpnDnRinRj=PexpnDnRinRj,
    )

    return out


def expected_probabilityofgiven(Pindexp_df):
    """
    Expected conditional probabilities under independence,
    built from Pind* marginals and Pexp* joints.
    """
    df = Pindexp_df.copy()
    id_cols = ["disorder", "Ri_gene", "Rj_gene"]

    def safe_div(num, den):
        return num / den.where(den != 0, np.nan)

    # D | Ri / ~Ri
    Pexp_D_given_Ri   = safe_div(df["PexpDRi"],   df["PindRi"])
    Pexp_D_given_nRi  = safe_div(df["PexpDnRi"],  df["PindnRi"])

    # D | Rj / ~Rj
    Pexp_D_given_Rj   = safe_div(df["PexpDRj"],   df["PindRj"])
    Pexp_D_given_nRj  = safe_div(df["PexpDnRj"],  df["PindnRj"])

    # D | Ri,Rj combos
    # need expected 2-way PexpRiRj etc; derive from Pind marginals
    PexpRiRj   = df["PindRi"]  * df["PindRj"]
    PexpRinRj  = df["PindRi"]  * df["PindnRj"]
    PexpnRiRj  = df["PindnRi"] * df["PindRj"]
    PexpnRinRj = df["PindnRi"] * df["PindnRj"]

    Pexp_D_given_RiRj    = safe_div(df["PexpDRiRj"],   PexpRiRj)
    Pexp_D_given_RinRj   = safe_div(df["PexpDRinRj"],  PexpRinRj)
    Pexp_D_given_nRiRj   = safe_div(df["PexpDnRiRj"],  PexpnRiRj)
    Pexp_D_given_nRinRj  = safe_div(df["PexpDnRinRj"], PexpnRinRj)

    # Ri | D,Rj  (use expected joints)
    PexpDRj = df["PexpDRj"]
    Pexp_Ri_given_D_Rj = safe_div(df["PexpDRiRj"], PexpDRj)

    # Rj | D,Ri
    PexpDRi = df["PexpDRi"]
    Pexp_Rj_given_D_Ri = safe_div(df["PexpDRiRj"], PexpDRi)

    out = df[id_cols].copy()
    out = out.assign(
        Pexp_D_given_Ri=Pexp_D_given_Ri,
        Pexp_D_given_nRi=Pexp_D_given_nRi,
        Pexp_D_given_Rj=Pexp_D_given_Rj,
        Pexp_D_given_nRj=Pexp_D_given_nRj,
        Pexp_D_given_RiRj=Pexp_D_given_RiRj,
        Pexp_D_given_RinRj=Pexp_D_given_RinRj,
        Pexp_D_given_nRiRj=Pexp_D_given_nRiRj,
        Pexp_D_given_nRinRj=Pexp_D_given_nRinRj,
        Pexp_Ri_given_D_Rj=Pexp_Ri_given_D_Rj,
        Pexp_Rj_given_D_Ri=Pexp_Rj_given_D_Ri,
    )

    return out


#not done
