# =============================================================================
# 01. Total immune reclustering and lv1 annotation
#
# Input : IN_RDS (integrated_lineage.rds, 02_preprocessing_and_lineage_annotation/03_integration_clustering_lineage.R)
# Steps : cells with cell_lineage NK/T, B/plasma or Myeloid -> Batch layer split -> LogNormalize -> HVGs (vst; 2,500 or 3,000)
#         minus TCR / BCR / unannotated Ensembl genes -> ScaleData regressing S / G2M scores and percent.mt -> PCA (50 PCs)
#         -> Harmony by Batch -> Louvain clustering on Harmony PCs 1:(elbow + 5), resolution 1.0, cluster DEGs
#            (HVG 2,500: elbow 14 -> PCs 1-19; HVG 3,000: elbow 15 -> PCs 1-20)
#         -> final: HVG 2,500, PCs 1-19, resolution 1.2 (27 clusters), cluster DEGs -> lv1 subsets by canonical markers and DEGs
#            (resolution 1.2 chosen by the resolution check in 02_immune_clustering_lv2.R, section 4)
# Output: OUT_RDS (imm_anno_lv1), DEG_clusters_*.csv
# Tools : Seurat 5.2.1, harmony 1.2.3 (via IntegrateLayers)
# =============================================================================
library(Seurat)
library(harmony)
library(dplyr)
library(ggplot2)

IN_RDS    <- "integrated_lineage.rds"
OUT_RDS   <- "total_immune_lv1.rds"
SWEEP_DIR <- "parameter_search_total_immune"

excl_pattern <- "^TR[ABGD][VDCJ]|^IG[HKL][VDCJ]|^IG[HKL]C|^IGH[A-Z]|^ENSG"   # TCR, BCR and unannotated Ensembl genes
RES <- 1.2
Mac <- paste0("M", intToUtf8(966))   # "Mφ"

## ---- 1. subset ------------------------------------------------------------------------------
full <- readRDS(IN_RDS)
sub0 <- subset(full, subset = cell_lineage %in% c("NK/T", "B/plasma", "Myeloid")); rm(full); gc()
DefaultAssay(sub0) <- "RNA"
sub0[["RNA"]] <- JoinLayers(sub0[["RNA"]])
sub0[["RNA"]] <- split(sub0[["RNA"]], f = sub0$Batch)

## ---- 2. HVG 2,500 and 3,000: normalization, HVG, PCA, Harmony, clustering at resolution 1.0 ------
dir.create(SWEEP_DIR, showWarnings = FALSE)
for (nhvg in c(2500, 3000)) {
  tag <- paste0("HVG", nhvg)
  sub <- NormalizeData(sub0)
  sub <- FindVariableFeatures(sub, nfeatures = nhvg)
  ag  <- rownames(sub)
  vf  <- VariableFeatures(sub)
  VariableFeatures(sub) <- vf[!vf %in% ag[grepl(excl_pattern, ag) & !grepl("^IGSF", ag)]]
  cat(tag, "final HVGs:", length(VariableFeatures(sub)), "\n")                  # HVG2500 -> 2,200; HVG3000 -> 2,648

  sub <- ScaleData(sub, vars.to.regress = c("S.Score", "G2M.Score", "percent.mt"))
  sub <- RunPCA(sub, npcs = 50, reduction.name = "pca")
  pct  <- sub[["pca"]]@stdev / sum(sub[["pca"]]@stdev) * 100                   # quantitative elbow
  cumu <- cumsum(pct)
  co1  <- which(cumu > 90 & pct < 5)[1]
  co2  <- sort(which((pct[1:(length(pct) - 1)] - pct[2:length(pct)]) > 0.1), decreasing = TRUE)[1] + 1
  elbow    <- min(co1, co2, na.rm = TRUE)
  dims_use <- 1:(elbow + 5)
  cat(tag, "elbow PC:", elbow, "-> dims 1:", elbow + 5, "\n")

  sub <- IntegrateLayers(object = sub, method = HarmonyIntegration, orig.reduction = "pca", new.reduction = "harmony",
                         group.by.vars = "Batch")
  sub[["RNA"]] <- JoinLayers(sub[["RNA"]])
  sub <- FindNeighbors(sub, reduction = "harmony", dims = dims_use)
  sub <- FindClusters(sub, resolution = 1)
  sub <- RunUMAP(sub, reduction = "harmony", dims = dims_use, reduction.name = "integrated.umap")

  out <- file.path(SWEEP_DIR, paste0(tag, "_PC", elbow + 5, "_res1.0")); dir.create(out, showWarnings = FALSE)
  p1 <- DimPlot(sub, reduction = "integrated.umap", group.by = "seurat_clusters", label = TRUE, repel = TRUE)
  ggsave(file.path(out, paste0("UMAP_seuratclusters_", tag, ".png")), p1, width = 11, height = 8.5, dpi = 600)
  Idents(sub) <- "seurat_clusters"
  deg <- FindAllMarkers(sub, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, test.use = "wilcox")
  write.csv(deg, file.path(out, paste0("DEG_clusters_", tag, ".csv")), row.names = FALSE)
  if (nhvg == 2500) sub2500 <- sub
}
sub <- sub2500; rm(sub0, sub2500); gc()

## ---- 3. final: resolution 1.2 --------------------------------------------------------------------
out <- file.path(SWEEP_DIR, "HVG2500_PC19_res1.2"); dir.create(out, showWarnings = FALSE)
gname <- grep("snn", names(sub@graphs), value = TRUE)[1]
sub <- FindClusters(sub, resolution = RES, graph.name = gname)
p1 <- DimPlot(sub, reduction = "integrated.umap", group.by = "seurat_clusters", label = TRUE, repel = TRUE)
ggsave(file.path(out, "UMAP_seuratclusters_HVG2500_res1.2.png"), p1, width = 11, height = 8.5, dpi = 600)
Idents(sub) <- "seurat_clusters"
deg <- FindAllMarkers(sub, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, test.use = "wilcox")
write.csv(deg, file.path(out, "DEG_clusters_HVG2500_res1.2.csv"), row.names = FALSE)

## ---- 4. lv1 annotation (cluster numbers of the resolution 1.2 clustering) ------------------------
lab <- c(
  "0" = "CD4+Tm", "1" = "CD8+Tem/Trm", "2" = "Tn", "3" = "Bm", "4" = "lowQ_T",
  "5" = "NK_CD16", "6" = "CD8+T_CXCL13", "7" = "Treg", "8" = Mac, "9" = "Tn",
  "10" = "monocyte", "11" = "Bn", "12" = "CD8+Temra", "13" = Mac, "14" = "NK_NCAM1",
  "15" = "MT_high", "16" = "NK_NCAM1", "17" = "Plasma", "18" = "DC", "19" = "Tprof",
  "20" = "RTM", "21" = "Plasma", "22" = "GC", "23" = "AMB", "24" = Mac,
  "25" = "AMB", "26" = "monocyte"
)                                                    # lowQ_T: low quality, MT_high: mitochondrial-high, AMB: ambiguous
lv_order <- c("CD4+Tm", "Tn", "lowQ_T", "Treg", "CD8+Tem/Trm", "CD8+Temra", "CD8+T_CXCL13", "Tprof",
              "NK_CD16", "NK_NCAM1", "Bn", "Bm", "GC", "Plasma",
              "monocyte", Mac, "RTM", "DC", "MT_high", "AMB")
sub$imm_anno_lv1 <- factor(unname(lab[as.character(sub$seurat_clusters)]), levels = lv_order)
print(table(sub$imm_anno_lv1))
p <- DimPlot(sub, reduction = "integrated.umap", group.by = "imm_anno_lv1", label = TRUE, repel = TRUE, label.size = 4) +
  theme(aspect.ratio = 1)
ggsave(file.path(out, "UMAP_imm_anno_lv1.png"), p, width = 12, height = 8.5, dpi = 600)

## ---- 5. save -------------------------------------------------------------------------------------
saveRDS(sub, OUT_RDS)
