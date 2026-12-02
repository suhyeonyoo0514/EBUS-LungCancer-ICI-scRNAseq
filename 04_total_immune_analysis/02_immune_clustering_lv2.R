# =============================================================================
# 02. Immune lineage subclustering and subtype (lv2) annotation: NK/T, B/plasma, myeloid; lv2 joined to the total immune object
#
# Input : IN_RDS (integrated_lineage.rds, 02_preprocessing_and_lineage_annotation/03_integration_clustering_lineage.R),
#         TOTAL_RDS (total_immune_lv1.rds, 01_immune_clustering_lv1.R)
# Steps : each lineage (cell_lineage) separately -> Batch layer split -> HVGs (vst)
#         -> ScaleData regressing S / G2M scores and percent.mt -> PCA (100 PCs) -> Harmony by Batch -> Louvain clustering
#         -> subtypes by canonical markers and cluster DEGs (FindAllMarkers, Wilcoxon, only.pos)
#         NK/T     : 2,500 HVGs; parameter search Harmony PCs 15 / 20 / 25 / 30 / 35 x resolution 0.6 / 0.9 / 1.2
#                    (also run with 2,000 and 3,000 HVGs by changing nfeatures); final PCs 1-35, resolution 0.9 (21 clusters)
#         B/plasma : 1,500 HVGs; parameter search Harmony PCs 9 / 11 / 13 x resolution 0.3 / 0.6; final PCs 1-9, resolution 0.3 (8 clusters)
#         Myeloid  : 2,000 HVGs; Harmony PCs 1-13 at resolutions 0.3 and 0.6; subtypes from the resolution 0.6 clusters (17 clusters)
#                    (HVG 1,500 / 2,000 x Harmony PCs 11 / 13 / 18 / 25 were compared beforehand)
#         Total immune: lv2 labels joined; resolution check of the total immune clustering (resolutions 1.0-2.5,
#                    separation of NK_CD16 and CD8+Temra_GZMH; resolution 1.2 used in 01_immune_clustering_lv1.R)
# Output: <lineage>_subclusters.rds, <lineage>_subclusters_metadata.txt (meta.data incl. imm_anno_lv2), cluster DEG tables,
#         OUT_RDS (total immune object with imm_anno_lv1 and imm_anno_lv2), OUT_CELLS (cell table)
# Tools : Seurat 5.2.1, harmony 1.2.3 (via IntegrateLayers), SeuratExtend, writexl, UMAP: umap-learn (Python, via reticulate)
# =============================================================================
library(Seurat)
library(dplyr)
library(stringr)
library(ggplot2)
library(SeuratExtend)
library(reticulate)

IN_RDS    <- "integrated_lineage.rds"
TOTAL_RDS <- "total_immune_lv1.rds"
OUT_RDS   <- "total_immune.rds"
OUT_CELLS <- "total_immune_cells_lv1_lv2.txt.gz"
umap <- import("umap", delay_load = FALSE)   # umap-learn
M <- function(x) paste0("M", intToUtf8(966), "_", x)   # "Mφ_<x>"

## quantitative elbow (as in 02_preprocessing_and_lineage_annotation/03_integration_clustering_lineage.R)
plot_elbow <- function(sr, outfile) {
  pct  <- sr[["pca"]]@stdev / sum(sr[["pca"]]@stdev) * 100
  cumu <- cumsum(pct)
  co1  <- which(cumu > 90 & pct < 5)[1]
  co2  <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = TRUE)[1] + 1
  pcs  <- min(co1, co2)
  plot_df <- data.frame(pct = pct, cumu = cumu, rank = 1:length(pct))
  p <- ggplot(plot_df, aes(cumu, pct, label = rank, color = rank > pcs)) + geom_text() +
    geom_vline(xintercept = 90, color = "grey") + geom_hline(yintercept = min(pct[pct > 5]), color = "grey") + theme_bw()
  ggsave(filename = outfile, plot = p, width = 7.5, height = 6, dpi = 600)
  plot_df
}

## subset -> HVG -> regression -> PCA (-> elbow plots)
prep_lineage <- function(sr_merged, lineage, nfeatures, prefix) {
  sub.obj <- subset(sr_merged, cell_lineage == lineage)
  sub.obj[["RNA"]] <- split(sub.obj[["RNA"]], f = sub.obj$Batch)
  sub.obj <- FindVariableFeatures(sub.obj, selection.method = "vst", nfeatures = nfeatures)
  write.table(VariableFeatures(sub.obj), file = paste0(prefix, "_HVG", nfeatures, ".txt"), row.names = FALSE, col.names = FALSE, quote = FALSE)
  sub.obj <- ScaleData(sub.obj, vars.to.regress = c("S.Score", "G2M.Score", "percent.mt"))
  sub.obj <- RunPCA(sub.obj, npcs = 100)
  ElbowPlot(sub.obj, ndims = 100)
  ggsave(filename = paste0(prefix, "_Elbow_PC100_HVG", nfeatures, ".png"), width = 7.5, height = 6, dpi = 600)
  plot_elbow(sub.obj, outfile = paste0(prefix, "_Elbow_PC100_HVG", nfeatures, "_quantitative.png"))
  sub.obj
}

## parameter search: Harmony PCs x resolution; UMAP and cluster DEGs (xlsx) per combination
param_search <- function(sub.obj, npcs, nres, nfeatures, sweep_dir, deg_group.by = NULL) {
  for (pc.i in npcs) {
    sub.obj <- FindNeighbors(sub.obj, reduction = "Harmony", dims = 1:pc.i) %>%
      FindClusters(resolution = nres) %>%
      RunUMAP(dims = 1:pc.i, reduction = "Harmony", reduction.name = "integrated.umap", umap.method = "umap-learn")
    path <- file.path(sweep_dir, paste0("HVG", nfeatures, "_PC", pc.i))
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
    for (res.i in nres) {
      Idents(sub.obj) <- paste0("RNA_snn_res.", res.i)
      p <- DimPlot2(sub.obj, reduction = "integrated.umap", label = TRUE, repel = FALSE, label.size = 4.5,
                    theme = NoAxes() + theme(aspect.ratio = 1)) + theme_umap_arrows()
      ggsave(plot = p, filename = file.path(path, paste0("RES", res.i, "ClustersbySeurat.png")), width = 5.45, height = 4.45, dpi = 600)
      cluster_markers <- FindAllMarkers(object = sub.obj, group.by = deg_group.by,
                                        only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, test.use = "wilcox")
      top10 <- cluster_markers %>%
        filter(p_val_adj < 0.05, !str_detect(gene, "^ENS|^LINC")) %>%
        group_by(cluster) %>%
        slice_max(avg_log2FC, n = 10)
      writexl::write_xlsx(cluster_markers, col_names = TRUE, path = file.path(path, paste0("PC", pc.i, "RES", res.i, "Total_DEGperCluster.xlsx")))
      writexl::write_xlsx(top10, col_names = TRUE, path = file.path(path, paste0("PC", pc.i, "RES", res.i, "Top10_DEGperCluster.xlsx")))
    }
  }
  sub.obj
}

## final clustering + QC violin + cluster UMAP
final_clustering <- function(sub.obj, pc, res, prefix, vln_width) {
  sub.obj <- FindNeighbors(sub.obj, reduction = "Harmony", dims = 1:pc) %>%
    FindClusters(resolution = res) %>%
    RunUMAP(dims = 1:pc, reduction = "Harmony", reduction.name = "integrated.umap", umap.method = "umap-learn")
  p <- VlnPlot2(sub.obj, group.by = "seurat_clusters", features = c("nCount_RNA", "nFeature_RNA", "percent.mt"), ncol = 1) &
    theme(legend.position = "none", axis.title.x = element_blank(), axis.ticks = element_blank())
  ggsave(filename = paste0(prefix, "_cluster_QC_violin.png"), plot = p, width = vln_width, height = 6.75, dpi = 600)
  p <- DimPlot2(sub.obj, reduction = "integrated.umap", group.by = "seurat_clusters", label = TRUE, repel = TRUE, label.size = 4.5,
                theme = NoAxes() + theme(aspect.ratio = 1))
  ggsave(plot = p, filename = paste0(prefix, "_clusters.png"), width = 12, height = 7.75, dpi = 600)
  sub.obj
}

## cluster number -> subtype; UMAP; save
annotate_save <- function(sub.obj, cluster, target.list, annotaion_list, prefix) {
  annotated_cluster <- setNames(object = target.list, nm = annotaion_list)
  sub.obj$imm_anno_lv2 <- plyr::mapvalues(sub.obj@meta.data[[cluster]], annotated_cluster, names(annotated_cluster))
  sub.obj$imm_anno_lv2 <- factor(sub.obj$imm_anno_lv2, unique(names(annotated_cluster)))
  p <- DimPlot2(sub.obj, reduction = "integrated.umap", group.by = "imm_anno_lv2", label = TRUE, repel = TRUE, label.size = 4.5,
                theme = NoAxes() + theme(aspect.ratio = 1))
  ggsave(plot = p, filename = paste0(prefix, "_subtypes.png"), width = 12, height = 7.75, dpi = 600)
  write.table(sub.obj@meta.data, file = paste0(prefix, "_subclusters_metadata.txt"), sep = "\t", quote = FALSE)
  saveRDS(sub.obj, file = paste0(prefix, "_subclusters.rds"))
  sub.obj
}

sr_merged <- readRDS(IN_RDS)

## =============================================================================================
## 1. NK/T
## =============================================================================================
sub.obj <- prep_lineage(sr_merged, "NK/T", nfeatures = 2500, prefix = "NK_T")
sub.obj <- IntegrateLayers(object = sub.obj, method = HarmonyIntegration, orig.reduction = "pca", new.reduction = "Harmony")
sub.obj[["RNA"]] <- JoinLayers(sub.obj[["RNA"]])
sub.obj <- param_search(sub.obj, npcs = c(15, 20, 25, 30, 35), nres = c(0.6, 0.9, 1.2), nfeatures = 2500, sweep_dir = "parameter_search_NK_T")
sub.obj <- final_clustering(sub.obj, pc = 35, res = 0.9, prefix = "NK_T", vln_width = 10.75)

## cluster DEGs used for annotation: parameter_search_NK_T/HVG2500_PC35/PC35RES0.9*_DEGperCluster.xlsx
target.list <- c(10, 2, 3, 8, 11, 14, 1, 0, 7, 6, 17, 15, 16, 5, 9, 13, 12, 18, 20, 19, 4)
annotaion_list <- c(
  rep("CD8+Tn_LEF1", 1),
  rep("CD8+T_CXCL13", 1),
  rep("CD8+Tem_GZMK", 1),
  rep("CD8+Temra_GZMH", 1),
  rep("CD8+Trm_ZNF683", 1),
  rep("CD8+MAIT_SLC4A10", 1),
  rep("CD4+Tn_TCF7", 1),
  rep("CD4+Tm_IL7R", 1),
  rep("CD4+Tfh_PDCD1", 1),
  rep("CD4+Treg_FOXP3", 2),
  rep("Tprof_MKI67", 1),
  rep("T_ISG15", 1),
  rep("NK_CD16", 1),
  rep("NK_NCAM1", 2),
  rep("MT_high", 1),                                   # mitochondrial-high
  rep("AMB", 3),                                       # ambiguous
  rep("Unassigned", 1)                                 # low quality
)
sub.obj <- annotate_save(sub.obj, "seurat_clusters", target.list, annotaion_list, prefix = "NK_T")

## marker dot plot: top 10 DEGs per cluster, clusters ordered by subtype
top10 <- readxl::read_xlsx(file.path("parameter_search_NK_T", "HVG2500_PC35", "PC35RES0.9Top10_DEGperCluster.xlsx"))
sub.obj$seurat_clusters <- factor(sub.obj$seurat_clusters, target.list)
top10$cluster <- factor(top10$cluster, target.list)
p <- DotPlot2(sub.obj, group.by = "seurat_clusters", features = split(top10$gene, top10$cluster),
              color_scheme = "BuRd", border = FALSE, show_grid = FALSE, flip = FALSE, angle = 0)
ggsave(plot = p, filename = "NK_T_dotplot_DEG.png", width = 8.75, height = 22, dpi = 600)
rm(sub.obj); gc()

## =============================================================================================
## 2. B/plasma
## =============================================================================================
sub.obj <- prep_lineage(sr_merged, "B/plasma", nfeatures = 1500, prefix = "B_plasma")
sub.obj <- IntegrateLayers(object = sub.obj, method = HarmonyIntegration, orig.reduction = "pca", new.reduction = "Harmony")
sub.obj[["RNA"]] <- JoinLayers(sub.obj[["RNA"]])
sub.obj <- param_search(sub.obj, npcs = c(9, 11, 13), nres = c(0.3, 0.6), nfeatures = 1500, sweep_dir = "parameter_search_B_plasma",
                        deg_group.by = "RNA_snn_res.0.3")      # resolution 0.3 clusters for both resolutions (as run)
sub.obj <- final_clustering(sub.obj, pc = 9, res = 0.3, prefix = "B_plasma", vln_width = 6.75)

target.list <- c(0, 1, 2, 6, 7, 3, 4, 5)
annotaion_list <- c(
  rep("Bn_TCL1A", 1),
  rep("Bm_TNFRSF13B", 3),
  rep("GC_RGS13", 1),
  rep("Plasma_MZB1", 2),
  rep("AMB", 1)                                        # ambiguous
)
sub.obj <- annotate_save(sub.obj, "seurat_clusters", target.list, annotaion_list, prefix = "B_plasma")
rm(sub.obj); gc()

## =============================================================================================
## 3. Myeloid
## =============================================================================================
sub.obj <- prep_lineage(sr_merged, "Myeloid", nfeatures = 2000, prefix = "myeloid"); rm(sr_merged); gc()
sub.obj <- IntegrateLayers(sub.obj, method = HarmonyIntegration, orig.reduction = "pca", new.reduction = "Harmony")
sub.obj[["RNA"]] <- JoinLayers(sub.obj[["RNA"]])
sub.obj <- FindNeighbors(sub.obj, reduction = "Harmony", dims = 1:13) %>%
  FindClusters(resolution = c(0.3, 0.6)) %>%
  RunUMAP(dims = 1:13, reduction = "Harmony", reduction.name = "integrated.umap", umap.method = "umap-learn")

## cluster DEGs at resolution 0.6
v <- as.character(sub.obj$RNA_snn_res.0.6)
Idents(sub.obj) <- factor(v, levels = as.character(sort(unique(as.numeric(v)))))
m <- FindAllMarkers(sub.obj, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25, test.use = "wilcox")
write.csv(m, "myeloid_DEG_res.0.6.csv", row.names = FALSE)
top <- m %>% filter(p_val_adj < 0.05) %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 10, with_ties = FALSE) %>% ungroup()
write.csv(top, "myeloid_DEG_res.0.6_top10.csv", row.names = FALSE)

## resolution 0.6 cluster -> subtype
##   12 and 13 differ only by cell-cycle phase (S vs G2/M) -> merged as Macprof_MKI67;
##   10 is intermediate between monocytes and cDC2 (HLA-DR / CLEC10A high, ZBTB46 / FLT3 low) -> Mφ_trans
target.list <- c(2, 5, 6, 10, 0, 15, 3, 8, 4, 12, 13, 14, 7, 11, 1, 9, 16)
annotaion_list <- c(
  rep("Monocyte", 3),
  rep(M("trans"), 1),
  rep(M("FOLR2"), 2),
  rep(M("SPP1"), 1),
  rep(M("CXCL10"), 1),
  rep("Alveolar_FABP4", 1),
  rep("Macprof_MKI67", 2),
  rep("cDC1", 1),
  rep("cDC2", 1),
  rep("DC_LAMP3", 1),
  rep("lowQ_Mac", 1),                                  # low quality
  rep("AMB", 2)                                        # ambiguous
)
stopifnot(all(unique(v) %in% target.list))
sub.obj <- annotate_save(sub.obj, "RNA_snn_res.0.6", target.list, annotaion_list, prefix = "myeloid")
rm(sub.obj); gc()

## =============================================================================================
## 4. Total immune object: lv2 labels + resolution check (HVG 2,500, Harmony PCs 1-19)
## =============================================================================================
tot <- readRDS(TOTAL_RDS)
lv2 <- do.call(rbind, lapply(paste0(c("NK_T", "B_plasma", "myeloid"), "_subclusters_metadata.txt"),
                             function(f) read.delim(f, check.names = FALSE)[, "imm_anno_lv2", drop = FALSE]))
stopifnot(!any(duplicated(rownames(lv2))))
tot$imm_anno_lv2 <- lv2[colnames(tot), "imm_anno_lv2"]

## majority cluster of NK_CD16 and CD8+Temra_GZMH across resolutions (the clustering of the object is restored afterwards)
sc <- tot$seurat_clusters; mc <- colnames(tot@meta.data)
gname <- grep("snn", names(tot@graphs), value = TRUE)[1]
targets <- c("NK_CD16", "CD8+Temra_GZMH")
for (r in c(1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.5)) {
  tot <- FindClusters(tot, resolution = r, graph.name = gname)
  cl  <- as.character(Idents(tot))
  maj <- sapply(targets, function(t) names(sort(table(cl[tot$imm_anno_lv2 == t]), decreasing = TRUE))[1])
  cat(sprintf("res=%.1f | nClust=%2d | NK_CD16->cl%s, Temra->cl%s | SEPARATED=%s
",
              r, length(unique(cl)), maj[[1]], maj[[2]], maj[[1]] != maj[[2]]))
}
tot@meta.data <- tot@meta.data[, mc]; tot$seurat_clusters <- sc; Idents(tot) <- "seurat_clusters"

p <- DimPlot(tot, reduction = "integrated.umap", group.by = "imm_anno_lv2", label = TRUE, repel = TRUE)
ggsave("UMAP_total_immune_imm_anno_lv2.png", p, width = 12, height = 8.5, dpi = 600)
saveRDS(tot, OUT_RDS)
md <- tot@meta.data %>% tibble::rownames_to_column("barcode") %>%
  select(barcode, orig.ident, Batch, cell_lineage, imm_anno_lv1, imm_anno_lv2, seurat_clusters, nCount_RNA, nFeature_RNA, percent.mt)
gz <- gzfile(OUT_CELLS, "w"); write.table(md, gz, sep = "	", quote = FALSE, row.names = FALSE); close(gz)
