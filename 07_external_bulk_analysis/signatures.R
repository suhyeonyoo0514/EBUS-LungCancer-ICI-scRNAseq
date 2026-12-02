# =============================================================================
# Gene sets used in the bulk RNA-seq validation (sourced by the scripts of this chapter)
#
# - Immune infiltration score (20 genes): curated by hand from the candidates of 02_infiltration_signature_candidates.R
#   (immune vs non-immune DEGs passing pct.1 >= 0.20, pct.2 <= 0.35, pct.1 - pct.2 >= 0.15, avg_log2FC >= 0.35);
#   the selection of these 20 genes was not scripted.
# - CD8+T_CXCL13 six-gene signature: the NS-Forest six genes of CD8+T_CXCL13 (03_NSForest_3_six_gene_markers.py output);
#   the six genes of all 27 cell types are read from that table where all cell types are scored.
# - Published signatures compared in Figure 5F / S9E, LNS, Tpex / Tte.
# Tumor MPs (MP5, MP6) are read from Meta_Programs_genes.csv (03_malignant_cells_and_metaprograms/05_metaprograms.R).
# =============================================================================

## immune infiltration score (Methods; GSVA covariate in Figure 5A)
INFILTRATION_GENES <- c("PTPRC","LCP1","CORO1A","LAPTM5","CD53","CD48","ITGB2","DOCK2","RAC2","ARHGAP15","FYB1","HCLS1","WAS","SASH3","FERMT3",
                        "LSP1","GMFG","APBB1IP","CYTIP","INPP5D")

## CD8+T_CXCL13 NS-Forest six genes (scored on its own for OAK and Gide)
CD8_TCXCL13_GENES <- c("CXCL13", "TNIP3", "CXCR6", "IFNG", "PDCD1", "LAG3")

## lymph node signature (LNS, 36 genes; OAK subgroup variable in Figure 5E)
LNS_GENES <- c("ARHGDIB","BIRC3","BLK","CCL19","CCL21","CD19","CD22","CD27","CD37","CD52","CD53","CD79A","CD79B","CLU","CXCL13","CXCR4",
               "FCMR","FDCSP","IL7R","KLF2","LCP1","LIMD2","LINC00926","LTB","MMP9","MS4A1","NCF1","PIM2","POU2AF1","PTGDS","RASGRP2",
               "TMC8","TRAC","TRBC1","TRBC2","TXNIP")

## published response signatures (Figure 5F, S9E)
PUBLIC_SIGNATURES <- list(
  `Interferon Gamma` = c("IDO1", "CXCL10", "CXCL9", "HLA-DRA", "STAT1", "IFNG"),
  `Expanded Immune Gene Signature` = c("CD3D", "IDO1", "CIITA", "CD3E", "CCL5", "GZMK", "CD2", "HLA-DRA", "CXCL13", "IL2RG", "NKG7", "HLA-E", "CXCR6", "LAG3", "TAGAP", "CXCL10", "STAT1", "GZMB"),
  `T Cell Reactivity` = c("PDCD1", "CTLA4", "LAG3", "GZMB", "PRF1", "ITGAE", "TNFRSF9", "TNFRSF18"),
  `Hot-tumor Signature` = c("CXCL9", "CXCL10", "CXCL11", "CXCR3", "CD3", "CD4", "CD8A", "CD8B", "CD274", "PDCD1", "CXCR4", "CCL5"),
  `Tumor Inflammation Signature` =c("PSMB10", "HLA-DQA1", "HLA-DRB1", "CMKLR1", "HLA-E", "NKG7", "CD8A", "CCL5", "CXCL9", "CD27", "CXCR6", "IDO1", "STAT1", "TIGIT", "LAG3", "CD274", "PDCD1LG2", "CD276"),
  `INCITE-12` = c("KLRD1", "KLRK1", "FASLG", "GZMK", "KLRC1", "KLRC4", "CD8A", "PRF1", "APOBEC3G", "APOL3", "CD244", "FCRL6"),
  IMPRES = c("CD40", "CD27", "TNFRSF14", "CD276", "HAVCR2", "CD200", "VSIR", "PDCD1", "CD274", "CTLA4", "CD28", "CD80", "CD86", "TNFSF4"))

## progenitor-exhausted (Tpex) and terminally exhausted (Tte) CD8+ T cells (Zhang et al., 2021; "BAFT" in the source table read as BATF)
TPEX_TTE_SIGNATURES <- list(
  `Tpex (Zhang 2021)` = c("BTLA", "FOXP3", "TNFRSF4", "TCF7", "EEF1A1", "SELL", "CCR7", "IL6R", "IGFBP4", "IGFL2"),
  `Tte (Zhang 2021)`  = c("TOX2", "TSHZ2", "BATF", "GEM", "CD200", "SNX9", "ENTPD1", "LAYN", "ETV1", "PRDM1", "CSF1", "MYO7A", "MYO1E", "GNG4"))
