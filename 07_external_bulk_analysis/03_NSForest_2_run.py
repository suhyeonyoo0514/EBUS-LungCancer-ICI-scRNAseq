# =============================================================================
# 03-2. NS-Forest run on the preprocessed object (all cell types, package defaults)
#
# Input : nsf_TME_preprocessed.h5ad (03_NSForest_1_prep_binary_scores.py)
# Steps : ns.nsforesting.NSForest(adata, "label") with package defaults:
#         gene_selection = BinaryFirst_high, n_trees = 1000, beta = 0.5, logic = AND, n_top_genes = 15, n_binary_genes = 10, n_genes_eval = 6
# Output: nsf_TME_results.csv / .pkl, nsf_TME_supplementary.csv, nsf_TME_markers*.csv, nsf_TME_gene_selection.csv
# Tools : NS-Forest (nsforest), scanpy
# Run   : python -I 03_NSForest_2_run.py
# =============================================================================
import scanpy as sc
import nsforest as ns

IN_H5AD = "nsf_TME_preprocessed.h5ad"
OUT_DIR = "."
OUT_PREFIX = "nsf_TME"
HDR = "label"

adata = sc.read_h5ad(IN_H5AD)
results = ns.nsforesting.NSForest(adata, HDR, save = True, save_supplementary = True,
                                  output_folder = OUT_DIR, outputfilename_prefix = OUT_PREFIX)
print(results[results["clusterName"] == "CD8+T_CXCL13"].T.to_string(), flush=True)
