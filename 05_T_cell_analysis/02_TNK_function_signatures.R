# =============================================================================
# 02. T cell functional signature scores across T/NK subtypes (Figure 3B)
#
# Input : TNK_RDS (NK_T_subclusters.rds, 04_total_immune_analysis/02_immune_clustering_lv2.R; 58,303 T/NK cells)
#         SIGNATURE_TABLE (T cell functional gene sets, 19 signatures; columns signature, genes = ";"-separated; Table S9)
# Steps : 1. AddModuleScore (assay RNA, Seurat defaults: ctrl 100, nbin 24, seed 1) of all 19 signatures on all T/NK cells
#            ("MT." gene prefixes read as "MT-", repeated genes kept once)
#         2. mean score per subtype (14 subtypes; MT_high, AMB, Unassigned excluded)
#         3. Figure 3B: 9 signatures, z-score across subtypes per signature (capped at +-2);
#            rows and columns ordered by hierarchical clustering (Euclidean distance, Ward.D2)
# Output: TNK_function_signature_cell_scores.csv.gz, TNK_function_signature_subtype_mean.csv,
#         Fig3B_TNK_function_signature_heatmap.png / .pdf
# Tools : Seurat 5.2.1, dplyr, ComplexHeatmap 2.22.0, circlize, ragg
# =============================================================================
library(Seurat)
library(dplyr)
library(ComplexHeatmap)
library(circlize)
source("../00_common/color.R")

TNK_RDS         <- "NK_T_subclusters.rds"
SIGNATURE_TABLE <- "reference_signature_T_cell_function.csv"

sg <- read.csv(SIGNATURE_TABLE, fileEncoding = "UTF-8", check.names = FALSE)
sigs <- setNames(lapply(strsplit(sg$genes, ";"), function(g) unique(sub("^MT\\.", "MT-", trimws(g)))), sg$signature)

## ---- 1. module scores on all T/NK cells ----------------------------------------------------------------------
so <- readRDS(TNK_RDS)
so <- AddModuleScore(so, features = sigs, assay = "RNA", name = "fsig")
sc <- so@meta.data[, paste0("fsig", seq_along(sigs))]; colnames(sc) <- names(sigs)
out <- data.frame(cell = colnames(so), orig.ident = as.character(so$orig.ident), subtype = as.character(so$imm_anno_lv2), sc,   # character:
                  check.names = FALSE)                                                                     # subtypes in alphabetical order below
rm(so); invisible(gc())
gz <- gzfile("TNK_function_signature_cell_scores.csv.gz", "w"); write.csv(out, gz, row.names = FALSE); close(gz)

## ---- 2. mean per subtype ---------------------------------------------------------------------------------------
d <- out %>% filter(subtype %in% names(TNK_SUBTYPE_COL))
mm <- d %>% group_by(subtype) %>% summarise(n_cells = n(), across(all_of(names(sigs)), mean), .groups = "drop")
write.csv(mm, "TNK_function_signature_subtype_mean.csv", row.names = FALSE, fileEncoding = "UTF-8")

## ---- 3. Figure 3B: 9 signatures, clustered heatmap -------------------------------------------------------------
KEEP <- c("Naïve", "TCR Signaling", "Activation:Effector function", "Cytotoxicity", "Exhaustion", "Senescence", "IFN Response", "Glycolysis", "Oxidative phosphorylation")
KEEP <- names(sigs)[sapply(names(sigs), function(n) any(tolower(iconv(n, to = "ASCII//TRANSLIT")) == tolower(iconv(KEEP, to = "ASCII//TRANSLIT"))))]
stopifnot(length(KEEP) == 9)
Z <- as.matrix(mm[, KEEP]); rownames(Z) <- mm$subtype; Z <- scale(Z)
ro <- hclust(dist(Z), "ward.D2"); co <- hclust(dist(t(Z)), "ward.D2")
Zt <- t(Z); Zt[Zt > 2] <- 2; Zt[Zt < -2] <- -2     # signatures = rows, subtypes = columns
## display labels as in the final figure (Illustrator wording; signature names in the tables unchanged)
LAB_FIG3B <- c("Activation:Effector function" = "Activation", "Oxidative phosphorylation" = "OXPHOS")
row_lab <- ifelse(rownames(Zt) %in% names(LAB_FIG3B), LAB_FIG3B[rownames(Zt)], rownames(Zt))
ht <- Heatmap(Zt, name = "z-score", row_labels = row_lab, col = colorRamp2(c(-2, -1, 0, 1, 2), ZSCORE_COL),
  cluster_rows = co, cluster_columns = ro, row_dend_width = unit(8, "mm"), column_dend_height = unit(8, "mm"),
  rect_gp = gpar(col = "white", lwd = 0.8), row_names_side = "left", row_dend_side = "right", column_names_side = "bottom", column_names_rot = 90,
  row_names_gp = gpar(fontsize = 6.5), column_names_gp = gpar(fontsize = 6.5),
  heatmap_legend_param = list(title = "Z score", title_gp = gpar(fontsize = 6.5, fontface = "bold"),
                              labels_gp = gpar(fontsize = 6), at = -2:2, labels = c("≤−2", "−1", "0", "1", "≥2"),
                              legend_height = unit(18, "mm"), grid_width = unit(2.5, "mm")))
cairo_pdf("Fig3B_TNK_function_signature_heatmap.pdf", width = 105 / 25.4, height = 80 / 25.4); draw(ht); invisible(dev.off())
ragg::agg_png("Fig3B_TNK_function_signature_heatmap.png", width = 105, height = 80, units = "mm", res = 600, background = "white"); draw(ht); invisible(dev.off())
