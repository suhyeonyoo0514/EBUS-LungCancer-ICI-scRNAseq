# =============================================================================
# 01. Copy-number inference of epithelial cells with inferCNV
#
# Input : IN_RDS (02_preprocessing_and_lineage_annotation; meta.data incl. cell_lineage, Tissue_origin, orig.ident, Index)
#         REF_RDS: epithelial cells of normal lungs, GSE227136 (Natri et al., 2024), Seurat object
#         GENE_ORDER: gene positions of the Cell Ranger reference GRCh38-2024-A (gene, chr, start, end)
# Steps : query  = epithelial cells of tumor samples (normal-tissue samples excluded)
#         reference = control-donor AT2, AT1 and ciliated cells of GSE227136 (7 donors),
#                     cells within the 5th-95th percentile of nCount_RNA, 500 cells per cell type
#         -> genes shared by query and reference and detected in > 3 cells
#         -> one inferCNV run, observations grouped by sample (orig.ident), analysis_mode = "samples"
# Run   : 01_inferCNV.sh (Linux server)
# Output: OUT_DIR/run.final.infercnv_obj (input of 02_cnv_score_and_malignant_classification.R and 03_inferCNV_heatmap.R)
# Tools : inferCNV 1.22.0 (https://github.com/broadinstitute/inferCNV), Seurat 5
# =============================================================================
library(infercnv)
library(Seurat)
library(dplyr)

IN_RDS      <- "integrated_lineage.rds"
REF_RDS     <- "GSE227136_ILD_epithelial_Seurat.rds"
GENE_ORDER  <- "refdata-gex-GRCh38-2024-A_gen_pos.txt"
REF_OUT_RDS <- "GSE227136_reference_1500cells.rds"
ANNO_TXT    <- "inferCNV_cellAnnotations.txt"
OUT_DIR     <- "inferCNV_output"

## ---- 1. query: epithelial cells of tumor samples -------------------------------
sr.obj <- readRDS(IN_RDS)
cell.vec <- sr.obj@meta.data %>%
  filter(!(Tissue_origin %in% c("Normal Brain", "Normal LN", "Normal Lung")), cell_lineage == "Epithelial") %>%
  pull(Index)
sr.obj <- subset(sr.obj, cell = cell.vec)

## ---- 2. reference: normal-lung epithelial cells (GSE227136) ------------------------
sr.ref <- readRDS(REF_RDS)
sr.ref <- subset(sr.ref, Sample_Type == "Control")
sr.ref.sub <- subset(sr.ref, Short_Sample_Name %in% c("HD113", "HD106", "HD103", "HD115", "HD094", "HD095", "HD098"))
sr.ref.sub <- subset(sr.ref.sub, manual_annotation_1 %in% c("AT2", "AT1", "Ciliated"))

# cells within the 5th-95th percentile of nCount_RNA
q_low  <- quantile(sr.ref.sub$nCount_RNA, 0.05)
q_high <- quantile(sr.ref.sub$nCount_RNA, 0.95)
sr.ref.filtered <- subset(sr.ref.sub, nCount_RNA > q_low & nCount_RNA < q_high)

# 500 cells per cell type (random; no seed was set in the original run, so the sampled cells are saved)
cell.down <- sr.ref.filtered@meta.data %>%
  mutate(Index = rownames(.)) %>%
  group_by(manual_annotation_1) %>%
  slice_sample(n = 500) %>%
  pull(Index)
sr.ref.filtered <- subset(sr.ref.filtered, cell = cell.down)
saveRDS(sr.ref.filtered, file = REF_OUT_RDS)
print(table(sr.ref.filtered$manual_annotation_1))

ref_mat     <- LayerData(sr.ref.filtered, layer = "counts")
ref_lineage <- sr.ref.filtered$manual_annotation_1

## ---- 3. combined count matrix ------------------------------------------------------
epi_mat      <- LayerData(sr.obj, layer = "counts")
common_genes <- intersect(rownames(epi_mat), rownames(ref_mat))
epi_mat      <- epi_mat[common_genes, ]
ref_mat_sub  <- ref_mat[common_genes, ]

combined_mat <- cbind(epi_mat, ref_mat_sub)
gene_keep    <- rowSums(combined_mat > 0) > 3
combined_mat <- combined_mat[gene_keep, ]
print(dim(combined_mat))

## ---- 4. annotation: query cells grouped by sample, reference cells by cell type ------
epi_labels <- paste0(sr.obj$orig.ident[colnames(epi_mat)], "_epi")
combined_anno <- data.frame(
  Index    = c(colnames(epi_mat), colnames(ref_mat_sub)),
  celltype = c(epi_labels, ref_lineage[colnames(ref_mat_sub)]),
  stringsAsFactors = FALSE
)

# "-" -> "." in cell names (as inferCNV does when reading)
colnames(combined_mat) <- gsub("-", ".", colnames(combined_mat))
combined_anno$Index    <- gsub("-", ".", combined_anno$Index)
write.table(combined_anno, file = ANNO_TXT, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

## ---- 5. inferCNV ------------------------------------------------------------------------
dir.create(OUT_DIR, showWarnings = FALSE)
infercnv_obj <- CreateInfercnvObject(
  raw_counts_matrix = combined_mat,
  annotations_file  = ANNO_TXT,
  gene_order_file   = GENE_ORDER,
  delim             = "\t",
  ref_group_names   = c("AT2", "AT1", "Ciliated")
)
print(table(as.character(infercnv_obj@gene_order$chr)))

infercnv_obj <- infercnv::run(
  infercnv_obj,
  cutoff            = 0.1,        # 10x Genomics data
  out_dir           = OUT_DIR,
  cluster_by_groups = TRUE,
  denoise           = TRUE,
  analysis_mode     = "samples",
  hclust_method     = "ward.D2",
  png_res           = 300,
  num_threads       = 32,
  HMM               = TRUE        # HMM_type "i6" (default)
)
