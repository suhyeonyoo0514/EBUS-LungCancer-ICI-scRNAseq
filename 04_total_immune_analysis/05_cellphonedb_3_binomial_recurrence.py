"""
05-3. Cohort-level recurrence of per-sample CellPhoneDB interactions (NSCLC Core samples)

Input : per-sample CellPhoneDB outputs and _manifest.tsv in RESULT_DIR (05_cellphonedb_2_run_persample.py)
Steps : for each ligand-receptor x cell-type pair, k = number of samples with a significant interaction (P < 0.05) among the
        N samples -> one-sided binomial test against 0.05 (n = N) -> Benjamini-Hochberg
        mean_sig = mean CellPhoneDB mean over all tested samples;
        pct_L / pct_R = mean expressing fraction of partner_a in the sender / partner_b in the receiver across samples
        (deconvoluted_percents; complex = minimum over its subunits)
        interactions with k >= 1; lowQ_T and Tprof excluded as sender or receiver
Output: OUT_CSV
Tools : pandas, scipy (binomtest), statsmodels (multipletests)
"""
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from statsmodels.stats.multitest import multipletests

RESULT_DIR = "cpdb_persample_NSCLC"
OUT_CSV = "Cohort_binomial_LR.csv"
PVAL_THRESHOLD = 0.05
NULL_PROB = 0.05
EXCLUDE_CT = {"lowQ_T", "Tprof"}

manifest = pd.read_csv(f"{RESULT_DIR}/_manifest.tsv", sep="\t")
manifest = manifest[manifest["status"].str.startswith("ok")]
sample_list = sorted(manifest["sample"].tolist())
N_TOTAL = len(sample_list)

pval_frames, mean_frames, pct_simple_frames, pct_cplx_frames, partner_frames = [], [], [], [], []
for sample in sample_list:
    pv = pd.read_csv(f"{RESULT_DIR}/statistical_analysis_pvalues_{sample}.txt", sep="\t")
    cp_cols = [c for c in pv.columns if "|" in c]
    pv_long = pv.melt(id_vars="interacting_pair", value_vars=cp_cols, var_name="cp", value_name="pvalue")
    pv_long["sample"] = sample
    pval_frames.append(pv_long)
    partner_frames.append(pv[["interacting_pair", "partner_a", "partner_b", "gene_a", "gene_b"]])

    mn = pd.read_csv(f"{RESULT_DIR}/statistical_analysis_means_{sample}.txt", sep="\t")
    mn_long = mn.melt(id_vars="interacting_pair", value_vars=cp_cols, var_name="cp", value_name="mean_score")
    mn_long["sample"] = sample
    mean_frames.append(mn_long)

    # deconvoluted percents: simple rows -> gene level; complex rows -> complex level (minimum over subunits)
    dp = pd.read_csv(f"{RESULT_DIR}/statistical_analysis_deconvoluted_percents_{sample}.txt", sep="\t")
    meta_cols = ["gene_name", "uniprot", "is_complex", "protein_name", "complex_name", "id_cp_interaction", "gene"]
    ct_cols = [c for c in dp.columns if c not in meta_cols]
    sl = dp[dp["complex_name"].isna()].drop_duplicates(subset=["gene_name"], keep="first")
    gl = sl.melt(id_vars=["gene_name"], value_vars=ct_cols, var_name="celltype", value_name="pct")
    gl["sample"] = sample
    pct_simple_frames.append(gl)
    dp_cplx = dp[dp["complex_name"].notna()].drop_duplicates(subset=["complex_name", "gene_name"])
    cl = dp_cplx.melt(id_vars=["complex_name", "gene_name"], value_vars=ct_cols, var_name="celltype", value_name="pct")
    cl = cl.groupby(["complex_name", "celltype"], as_index=False)["pct"].min()
    cl["sample"] = sample
    pct_cplx_frames.append(cl)

pvals = pd.concat(pval_frames, ignore_index=True)
means = pd.concat(mean_frames, ignore_index=True)
pct_simple = pd.concat(pct_simple_frames, ignore_index=True)
pct_cplx = pd.concat(pct_cplx_frames, ignore_index=True)
partners = pd.concat(partner_frames, ignore_index=True).drop_duplicates(subset="interacting_pair")
pvals["key"] = pvals["interacting_pair"] + "@@" + pvals["cp"]
means["key"] = means["interacting_pair"] + "@@" + means["cp"]

## per interaction: n tested, k significant
pvals["is_sig"] = pvals["pvalue"] < PVAL_THRESHOLD
tested = (pvals.dropna(subset=["pvalue"]).groupby("key")
          .agg(n=("sample", "size"), k=("is_sig", "sum"), interacting_pair=("interacting_pair", "first"), cp=("cp", "first"))
          .reset_index())
tested["k"] = tested["k"].astype(int)

## mean score across all tested samples
all_tested_keys = pvals.dropna(subset=["pvalue"])[["key", "sample"]].merge(
    means[["key", "sample", "mean_score"]], on=["key", "sample"], how="left")
mean_sig = all_tested_keys.groupby("key")["mean_score"].mean().rename("mean_sig")
tested = tested.merge(mean_sig, on="key", how="left")
tested["mean_sig"] = tested["mean_sig"].fillna(0.0)

## k >= 1, excluded cell types
tested = tested[tested["k"] >= 1].copy()
tested["sender"] = tested["cp"].str.split("|").str[0]
tested["receiver"] = tested["cp"].str.split("|").str[1]
tested = tested[~tested["sender"].isin(EXCLUDE_CT) & ~tested["receiver"].isin(EXCLUDE_CT)].copy()

## recurrence and one-sided binomial test, BH
tested["recurrence"] = tested["k"] / N_TOTAL
tested["binom_p"] = tested["k"].apply(lambda k: binomtest(k, N_TOTAL, NULL_PROB, alternative="greater").pvalue)
tested["padj"] = multipletests(tested["binom_p"], method="fdr_bh")[1]


## ligand / receptor = partner_a / partner_b ("complex:<name>" -> complex name, otherwise gene symbol)
def partner_name(partner, gene):
    if isinstance(partner, str) and partner.startswith("complex:"):
        return partner.split(":", 1)[1]
    return gene


partners["ligand"] = [partner_name(p, g) for p, g in zip(partners["partner_a"], partners["gene_a"])]
partners["receptor"] = [partner_name(p, g) for p, g in zip(partners["partner_b"], partners["gene_b"])]
partners["ligand_is_complex"] = partners["partner_a"].str.startswith("complex:")
partners["receptor_is_complex"] = partners["partner_b"].str.startswith("complex:")
tested = tested.merge(partners[["interacting_pair", "ligand", "receptor", "ligand_is_complex", "receptor_is_complex"]],
                      on="interacting_pair", how="left")

## pct_L / pct_R (mean across samples)
simple_mean = pct_simple.groupby(["gene_name", "celltype"])["pct"].mean()
cplx_mean = pct_cplx.groupby(["complex_name", "celltype"])["pct"].mean()


def lookup_pct(name, is_complex, celltype):
    table = cplx_mean if is_complex else simple_mean
    try:
        return table.loc[(name, celltype)]
    except KeyError:
        return np.nan


tested["pct_L"] = [lookup_pct(n, c, ct) for n, c, ct in zip(tested["ligand"], tested["ligand_is_complex"], tested["sender"])]
tested["pct_R"] = [lookup_pct(n, c, ct) for n, c, ct in zip(tested["receptor"], tested["receptor_is_complex"], tested["receiver"])]

out_cols = ["key", "n", "k", "mean_sig", "recurrence", "binom_p", "padj", "interacting_pair", "cp", "sender", "receiver",
            "ligand", "receptor", "pct_L", "pct_R"]
tested.sort_values("binom_p")[out_cols].to_csv(OUT_CSV, index=False)
