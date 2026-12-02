# =============================================================================
# 05-1. CellPhoneDB input: Core immune cells exported as log-normalized AnnData (.h5ad)
#
# Input : TOTAL_RDS (total_immune.rds, 02_immune_clustering_lv2.R),
#         SAMPLE_TABLE (one row per sample: orig.ident, Analysis_status, Histology, DCB = DCB / NDB)
# Steps : Core samples, lv1 subsets (ambiguous and mitochondrial-high clusters removed)
#         -> log-normalized data layer (cells x genes) + obs (cell_type, DCB, Histology, hist2, sample)
# Output: OUT_H5AD
# Tools : Seurat 5.2.1, reticulate -> Python anndata
# =============================================================================
library(SeuratObject)
library(Matrix)
library(reticulate)

TOTAL_RDS    <- "total_immune.rds"
SAMPLE_TABLE <- "sample_table.csv"
OUT_H5AD     <- "immune_core_lognorm.h5ad"
ad <- import("anndata")

obj <- readRDS(TOTAL_RDS)
cl  <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE)
md  <- obj@meta.data
i   <- match(md$orig.ident, cl$orig.ident)
md$Analysis_status <- cl$Analysis_status[i]; md$DCB <- cl$DCB[i]; md$Histology <- cl$Histology[i]

ct   <- as.character(md$imm_anno_lv1)
keep <- md$Analysis_status == "Core" & !(ct %in% c("AMB", "MT_high"))
meta <- md[keep, , drop = FALSE]
obs <- data.frame(cell_type = as.character(meta$imm_anno_lv1),
                  DCB       = as.character(meta$DCB),
                  Histology = as.character(meta$Histology),
                  hist2     = c(LUAD = "NSCLC", LUSC = "NSCLC", SCLC = "SCLC")[as.character(meta$Histology)],
                  sample    = as.character(meta$orig.ident),
                  row.names = rownames(meta), check.names = FALSE, stringsAsFactors = FALSE)

dat <- LayerData(obj, assay = "RNA", layer = "data")[, keep, drop = FALSE]                # log-normalized
stopifnot(!all(dat[, 1:5]@x == round(dat[, 1:5]@x)))                                    # not raw counts
adata <- ad$AnnData(X = t(dat), obs = obs, var = data.frame(row.names = rownames(dat)))  # cells x genes
adata$write_h5ad(OUT_H5AD)
