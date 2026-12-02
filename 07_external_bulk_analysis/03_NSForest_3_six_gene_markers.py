# =============================================================================
# 03-3. Six marker genes per cell type for bulk scoring (Table S12)
#
# Input : nsf_TME_results.csv (03_NSForest_2_run.py)
# Steps : for each immune cell type (27; [Epithelial] and [Stromal] labels not scored), the first six genes of `binary_genes`
#         (the n_genes_eval = 6 genes NS-Forest evaluates; not the final NSForest_markers)
# Output: celltype_markers_6genes.tsv (celltype, genes: comma-separated)
# Tools : pandas
# Run   : python -I 03_NSForest_3_six_gene_markers.py
# =============================================================================
import ast
import pandas as pd

IN_RESULTS = "nsf_TME_results.csv"
OUT_MARKERS = "celltype_markers_6genes.tsv"

r = pd.read_csv(IN_RESULTS)
r = r[~r["clusterName"].isin(["[Epithelial]", "[Stromal]"])]
out = pd.DataFrame({"celltype": r["clusterName"],
                    "genes": [",".join(ast.literal_eval(g)[:6]) for g in r["binary_genes"]]})
out.to_csv(OUT_MARKERS, sep="\t", index=False)
print(out.to_string(index=False))
