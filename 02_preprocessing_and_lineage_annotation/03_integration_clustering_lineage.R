# =============================================================================
# 03. Normalization, Harmony integration, clustering and lineage annotation
#
# Input : IN_QC_RDS (01_merge_QC.R), DOUBLET_CSV (02_doublet_detection.R)
# Steps : DoubletFinder singlets -> LogNormalize (scale factor 10,000) -> 3,000 HVGs (vst)
#         -> cell-cycle scoring, ScaleData regressing S and G2M scores -> PCA (100 PCs)
#         -> elbow point (quantitative criterion below) -> Harmony by Batch (10x library)
#         -> Louvain clustering on Harmony PCs 11 / 15 / 21 / 31 x resolution 0.3 / 0.6 / 0.9 (parameter search)
#         -> final: Harmony PCs 1-15, resolution 0.3 (18 clusters) -> lineage by canonical markers
# Output: OUT_RDS, OUT_META (meta.data incl. cell_lineage)
# Tools : Seurat 5.2.1, harmony 1.2.3 (via IntegrateLayers), SeuratExtend (DimPlot2), UMAP: umap-learn (Python, via reticulate)
# =============================================================================
library(Seurat)
library(dplyr)
library(tibble)
library(ggplot2)
library(SeuratExtend)
library(RColorBrewer)
library(reticulate)

IN_QC_RDS   <- "merged_QC.rds"
DOUBLET_CSV <- "DoubletFinder_results.csv"
OUT_RDS     <- "integrated_lineage.rds"
OUT_META    <- "integrated_lineage_metadata.txt"
SWEEP_DIR   <- "parameter_search"

nfeatures <- 3000
pc  <- 15
res <- 0.3
umap <- import("umap", delay_load = FALSE)   # umap-learn

## quantitative elbow: smaller of (i) first PC with cumulative variation > 90% and < 5% variation,
## (ii) last PC where the change in variation between consecutive PCs is > 0.1%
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

## ---- 1. singlets --------------------------------------------------------------
sr_merged <- readRDS(IN_QC_RDS)
df <- read.csv(DOUBLET_CSV) %>% column_to_rownames("Barcode")
sr_merged <- AddMetaData(sr_merged, df)
sr_merged <- subset(sr_merged, subset = DoubletFinder_DropletType == "singlet")

## ---- 2. normalization, HVG, cell-cycle regression, PCA --------------------------
sr_merged <- NormalizeData(sr_merged, normalization.method = "LogNormalize", scale.factor = 10000)
sr_merged <- FindVariableFeatures(sr_merged, selection.method = "vst", nfeatures = nfeatures)
sr_merged[["RNA"]] <- JoinLayers(sr_merged[["RNA"]])
sr_merged <- CellCycleScoring(sr_merged, s.features = cc.genes$s.genes, g2m.features = cc.genes$g2m.genes)
sr_merged[["RNA"]] <- split(sr_merged[["RNA"]], f = sr_merged$Batch)
sr_merged <- ScaleData(sr_merged, vars.to.regress = c("S.Score", "G2M.Score"))
sr_merged <- RunPCA(sr_merged, npcs = 100)

ElbowPlot(sr_merged, ndims = 100)
ggsave(filename = "Elbow_PC100.png", width = 7.5, height = 6, dpi = 600)
plot_elbow(sr_merged, outfile = "Elbow_PC100_quantitative.png")

## ---- 3. unintegrated clustering (batch-effect check) ------------------------------
sr_merged <- FindNeighbors(sr_merged, dims = 1:11, reduction = "pca")
sr_merged <- FindClusters(sr_merged, resolution = 0.3, cluster.name = "unintegrated_clusters")
sr_merged <- RunUMAP(sr_merged, dims = 1:11, umap.method = "umap-learn")
DimPlot2(sr_merged, features = "Batch", label = TRUE, repel = TRUE, label.size = 1.5,
         theme = NoAxes() + theme(aspect.ratio = 1)) + theme_umap_arrows()
ggsave("Unintegrated_UMAP_by_Batch.png", width = 5.45, height = 4.45, dpi = 600)

## ---- 4. Harmony ---------------------------------------------------------------------
sr_merged <- IntegrateLayers(object = sr_merged, method = HarmonyIntegration, orig.reduction = "pca", new.reduction = "Harmony")
sr_merged[["RNA"]] <- JoinLayers(sr_merged[["RNA"]])

## ---- 5. canonical markers -----------------------------------------------------------
canonical.celltype.marker <- list(
  Epithelial       = c("EPCAM", "KRT19", "KRT18", "CDH1"),
  Endothelial      = c("PECAM1", "CLDN5", "FLT1", "RAMP2"),
  Fibroblast       = c("DCN", "THY1", "COL1A1", "COL1A2"),
  Tcell            = c("CD3D", "CD3E", "CD3G", "TRAC"),
  NK               = c("NKG7", "GNLY", "NCAM1", "KLRD1"),
  Bcell            = c("CD79A", "IGHM", "IGHG3", "IGHA2"),
  Myeloid          = c("LYZ", "MARCO", "CD68", "FCGR3A"),
  Mast             = c("KIT", "MS4A2", "GATA2"),
  Oligodendrocytes = c("OLIG1", "OLIG2", "MOG", "CLDN11"),
  Cycling          = c("STMN1", "MKI67", "TOP2A", "CDK1"),
  RBC              = c("HBA1", "HBA2", "HBB")
)

## ---- 6. parameter search: Harmony PCs x resolution ------------------------------------
for (pc.i in c(11, 15, 21, 31)) {
  sr_merged <- FindNeighbors(sr_merged, reduction = "Harmony", dims = 1:pc.i) %>%
    FindClusters(resolution = c(0.3, 0.6, 0.9)) %>%
    RunUMAP(dims = 1:pc.i, reduction = "Harmony", reduction.name = "integrated.umap", umap.method = "umap-learn")
  path <- file.path(SWEEP_DIR, paste0("PC", pc.i))
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  for (res.i in c(0.3, 0.6, 0.9)) {
    Idents(sr_merged) <- paste0("RNA_snn_res.", res.i)
    p <- DimPlot2(sr_merged, reduction = "integrated.umap", label = TRUE, repel = FALSE, label.size = 4.5,
                  theme = NoAxes() + theme(aspect.ratio = 1)) + theme_umap_arrows()
    ggsave(plot = p, filename = file.path(path, paste0("RES", res.i, "_clusters.png")), width = 5.45, height = 4.45, dpi = 600)
    p <- DotPlot(sr_merged, features = rev(unlist(canonical.celltype.marker)), cols = "RdYlBu",
                 cluster.idents = TRUE, dot.min = 0, dot.scale = 5.5) + RotatedAxis()
    ggsave(plot = p, filename = file.path(path, paste0("RES", res.i, "_dotplot.png")), width = 10, height = 7, dpi = 600)
  }
  for (idx in seq_along(canonical.celltype.marker)) {
    celltype_name <- names(canonical.celltype.marker)[idx]
    p <- DimPlot2(sr_merged, reduction = "integrated.umap", features = canonical.celltype.marker[[celltype_name]],
                  cols = brewer.pal(9, "Purples")[2:8], theme = NoAxes() + theme(aspect.ratio = 1), ncol = 2) + theme_umap_arrows()
    ggsave(plot = p, filename = file.path(path, sprintf("%02d_FeaturePlot_%s.png", idx, celltype_name)), width = 7.75, height = 5.75, dpi = 600)
  }
}

## ---- 7. final clustering: Harmony PCs 1-15, resolution 0.3 ---------------------------
sr_merged <- FindNeighbors(sr_merged, reduction = "Harmony", dims = 1:pc) %>%
  FindClusters(resolution = res) %>%
  RunUMAP(dims = 1:pc, reduction = "Harmony", reduction.name = "integrated.umap", umap.method = "umap-learn")

## ---- 8. lineage annotation (cluster numbers of the resolution 0.3 clustering) -------
lineage_of_cluster <- c(
  "10" = "Epithelial", "6" = "Epithelial", "5" = "Epithelial", "16" = "Epithelial", "2" = "Epithelial", "11" = "Epithelial",
  "7"  = "Stromal",
  "9"  = "NK/T", "0" = "NK/T", "1" = "NK/T",
  "4"  = "B/plasma", "8" = "B/plasma",
  "3"  = "Myeloid",
  "12" = "Mast",
  "14" = "Oligodendrocyte", "17" = "Oligodendrocyte",
  "15" = "AMB",                                      # ambiguous: markers of two lineages
  "13" = "RBC"                                       # red blood cell contamination
)
sr_merged$cell_lineage <- factor(lineage_of_cluster[as.character(sr_merged$RNA_snn_res.0.3)], unique(lineage_of_cluster))

write.table(sr_merged@meta.data, file = OUT_META, sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(sr_merged, file = OUT_RDS)
