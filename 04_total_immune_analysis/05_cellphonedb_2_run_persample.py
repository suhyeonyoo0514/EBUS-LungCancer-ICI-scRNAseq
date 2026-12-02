"""
05-2. CellPhoneDB statistical analysis per sample (NSCLC Core samples, immune cells)

Input : immune_core_lognorm.h5ad (05_cellphonedb_1_export_h5ad.R), CellPhoneDB database (cellphonedb.zip, gene_input.csv)
Steps : genes restricted to the CellPhoneDB database genes; cell type "Mφ" written as "Macro" (ASCII)
        -> NSCLC samples with >= 100 immune cells -> within each sample, cell types with < 10 cells removed
        -> cpdb_statistical_analysis_method (1,000 permutations, expression threshold 0.1, P < 0.05) per sample
Output: OUT_DIR/statistical_analysis_{pvalues,means,significant_means,deconvoluted_percents,...}_<sample>.txt, OUT_DIR/_manifest.tsv
Tools : CellPhoneDB 5.0.1, anndata, pandas
"""
import os
import anndata as ad
import pandas as pd
from cellphonedb.src.core.methods import cpdb_statistical_analysis_method

H5AD = "immune_core_lognorm.h5ad"
CPDB_FILE = "LR_database/cellphonedb.zip"
GENE_INPUT = "LR_database/gene_input.csv"
OUT_DIR = "cpdb_persample_NSCLC"
MIN_CELLS_PER_SAMPLE = 100      # sample eligibility
MIN_CT_CELLS = 10               # cell types with fewer cells within a sample are removed
ITER = 1000
THREADS = 6


def db_genes():
    g = pd.read_csv(GENE_INPUT)
    return set(g["hgnc_symbol"].dropna()) | set(g["gene_name"].dropna())


def run_one_sample(s, outdir, sample):
    cpath = f"{outdir}/counts_{sample}.h5ad"
    mpath = f"{outdir}/meta_{sample}.tsv"
    s.write_h5ad(cpath)
    pd.DataFrame({"barcode_sample": s.obs_names,
                  "cell_type": s.obs["cell_type"].astype(str).values}).to_csv(mpath, sep="\t", index=False)
    cpdb_statistical_analysis_method.call(
        cpdb_file_path=CPDB_FILE, meta_file_path=mpath, counts_file_path=cpath,
        counts_data="hgnc_symbol", output_path=outdir, output_suffix=sample,
        iterations=ITER, threshold=0.1, threads=THREADS, pvalue=0.05,
        result_precision=3, debug_seed=1)


m = ad.read_h5ad(H5AD)
ct = m.obs["cell_type"].astype(str).replace({"Mφ": "Macro"})
assert all(x.isascii() for x in ct.unique())
m.obs["cell_type"] = ct.astype("category")
m = m[:, [g for g in m.var_names if g in db_genes()]].copy()

sub = m[m.obs["hist2"] == "NSCLC"]
vc = sub.obs["sample"].value_counts()
sub = sub[sub.obs["sample"].isin(vc[vc >= MIN_CELLS_PER_SAMPLE].index)].copy()

os.makedirs(OUT_DIR, exist_ok=True)
manifest = []
for smp in sorted(set(sub.obs["sample"])):
    s = sub[sub.obs["sample"] == smp].copy()
    ctc = s.obs["cell_type"].value_counts()
    s = s[s.obs["cell_type"].isin(ctc[ctc >= MIN_CT_CELLS].index)].copy()
    s.obs["cell_type"] = s.obs["cell_type"].astype(str).astype("category")
    dcb = sorted(set(s.obs["DCB"]))
    n_ct = s.obs["cell_type"].nunique()
    rec = {"sample": smp, "DCB": dcb[0] if len(dcb) == 1 else ",".join(dcb),
           "n_cells": int(s.n_obs), "n_celltypes": int(n_ct), "status": "ok" if n_ct >= 2 else "skip_<2celltypes"}
    if rec["status"] == "ok":
        run_one_sample(s, OUT_DIR, smp)
    manifest.append(rec)
pd.DataFrame(manifest).to_csv(f"{OUT_DIR}/_manifest.tsv", sep="\t", index=False)
