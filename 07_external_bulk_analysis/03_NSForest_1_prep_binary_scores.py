# =============================================================================
# 03-1. NS-Forest preprocessing: cell-type labels of the 22 NSCLC Core samples, normalization, medians and binary scores
#
# Input : H5AD (integrated single-cell object as h5ad; X = raw counts; obs: orig.ident, Analysis_status, Histology, cell_lineage),
#         ANN (cell table with barcode, imm_anno_lv2: 04_total_immune_analysis/02_immune_clustering_lv2.R, OUT_CELLS)
# Steps : NSCLC Core samples (Analysis_status Core, Histology LUAD / LUSC; 22 pre-treatment samples)
#         -> label = immune lv2 subtype; non-immune cells labelled [Epithelial] / [Stromal] (cell_lineage)
#         -> excluded labels: AMB, Unassigned, lowQ_Mac, MT_high, Tprof_MKI67; other lineages (Mast, RBC, oligodendrocyte) not used
#         -> scanpy normalize_total (1e4) + log1p -> ns.pp.prep_medians -> ns.pp.prep_binary_scores (package defaults)
# Output: nsf_TME_cells.csv, nsf_TME_medians.csv, nsf_TME_binary_scores.csv, nsf_TME_preprocessed.h5ad
# Tools : NS-Forest (nsforest), scanpy, anndata, pandas
# Run   : python -I 03_NSForest_1_prep_binary_scores.py
# =============================================================================
import pandas as pd
import scanpy as sc
import anndata as ad
import nsforest as ns

H5AD = "integrated_lineage.h5ad"
ANN = "total_immune_cells_lv1_lv2.txt.gz"
OUT_PREFIX = "nsf_TME"
DROP = ["AMB", "Unassigned", "lowQ_Mac", "MT_high", "Tprof_MKI67"]
HDR = "label"

a = ad.read_h5ad(H5AD, backed="r")
obs = a.obs
core = (obs["Analysis_status"] == "Core") & obs["Histology"].isin(["LUAD", "LUSC"])
an = pd.read_csv(ANN, sep="\t", usecols=["barcode", "imm_anno_lv2"]).set_index("barcode")["imm_anno_lv2"]
lv2 = obs.index.to_series().map(an)
lab = lv2.copy()
nonimm = lv2.isna() & obs["cell_lineage"].isin(["Epithelial", "Stromal"])
lab[nonimm] = "[" + obs.loc[nonimm, "cell_lineage"].astype(str) + "]"
keep = core & lab.notna() & ~lab.isin(DROP)
print("samples:", obs.loc[keep, "orig.ident"].nunique(), "| cells:", int(keep.sum()), "| CD8+T_CXCL13:", int((lab[keep] == "CD8+T_CXCL13").sum()), flush=True)
adata = a[keep.values].to_memory()
adata.obs = adata.obs[["orig.ident", "cell_lineage"]].copy()
adata.obs[HDR] = pd.Categorical(lab[keep].values)
a.file.close()
cells = adata.obs[HDR].value_counts().rename_axis(HDR).reset_index(name="n_cells")
cells.to_csv(f"{OUT_PREFIX}_cells.csv", index=False)

sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata = ns.pp.prep_medians(adata, HDR)
adata = ns.pp.prep_binary_scores(adata, HDR)

adata.varm[f"medians_{HDR}"].to_csv(f"{OUT_PREFIX}_medians.csv")
adata.varm[f"binary_scores_{HDR}"].to_csv(f"{OUT_PREFIX}_binary_scores.csv")
adata.write_h5ad(f"{OUT_PREFIX}_preprocessed.h5ad")
