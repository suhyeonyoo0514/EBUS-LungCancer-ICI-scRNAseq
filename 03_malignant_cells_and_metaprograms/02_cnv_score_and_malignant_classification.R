# =============================================================================
# 02. CNV score, re-clustering of epithelial cells and malignant-cell classification
#
# Input : IN_CNV (01_inferCNV.R: run.final.infercnv_obj)
#         IN_RDS (02_preprocessing_and_lineage_annotation; meta.data incl. cell_lineage, Tissue_origin, Batch)
# Steps : CNV score of each cell = mean of squares of the final inferCNV values around 1, mean_g((x_gc - 1)^2)
#         -> epithelial cells of tumor samples (normal-tissue samples excluded)
#         -> 2,000 HVGs -> ScaleData -> PCA (30 PCs) -> Harmony by Batch -> Louvain clustering on
#            Harmony PCs 1-15, resolution 0.6 -> UMAP
#         -> review: CNV score and epithelial / immune / neuroendocrine markers by cluster, cluster DEGs
#         -> manual classification: normal-like clusters (ciliated, club) = normal; lymphocyte cluster = AMB;
#            remaining clusters = tumor (malignant)
# Output: OUT_EPI_RDS (classified epithelial cells), OUT_TUMOR_RDS (malignant cells; input of the metaprogram scripts),
#         tables and review plots
# Tools : inferCNV 1.22.0, Seurat 5.2.1, harmony 1.2.3
# =============================================================================
library(Seurat)
library(infercnv)
library(harmony)
library(ggplot2)

IN_CNV        <- "inferCNV_output/run.final.infercnv_obj"
IN_RDS        <- "integrated_lineage.rds"
OUT_EPI_RDS   <- "epithelial_classified.rds"
OUT_TUMOR_RDS <- "tumor_only.rds"

## ---- 1. CNV score: mean of squares around the baseline 1 ------------------------------
cnv <- readRDS(IN_CNV)
scores <- data.frame(
  cell      = colnames(cnv@expr.data),
  cnv_score = colMeans((cnv@expr.data - 1)^2)
)
scores$cell_seurat <- gsub("\\.", "-", scores$cell)       # inferCNV cell names use "." for "-"
write.table(scores, "cnv_score_meanofsquare.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
rm(cnv); invisible(gc())

## ---- 2. epithelial cells of tumor samples; add CNV score ---------------------------------
obj <- readRDS(IN_RDS)
DefaultAssay(obj) <- "RNA"
excluded_tissues <- c("Normal Brain", "Normal Lung", "Normal LN")
keep <- which(obj$cell_lineage == "Epithelial" & !(obj$Tissue_origin %in% excluded_tissues))
obj <- subset(obj, cells = colnames(obj)[keep])
obj$cnv_score <- scores$cnv_score[match(colnames(obj), scores$cell_seurat)]
stopifnot(!anyNA(obj$cnv_score))

## ---- 3. re-clustering (normalized RNA data inherited) -------------------------------------
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
obj <- ScaleData(obj)
obj <- RunPCA(obj, npcs = 30)
obj <- RunHarmony(obj, group.by.vars = "Batch")
obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:15)
obj <- FindClusters(obj, resolution = 0.6)
obj <- RunUMAP(obj, reduction = "harmony", dims = 1:15)

## ---- 4. review: CNV score, markers and DEGs by cluster ------------------------------------
p <- DimPlot(obj, reduction = "umap", group.by = "seurat_clusters", label = TRUE)
ggsave("epithelial_clusters.png", p, width = 7, height = 5, dpi = 300)
p <- VlnPlot(obj, features = "cnv_score", group.by = "seurat_clusters", pt.size = 0)
ggsave("cnv_score_by_cluster.png", p, width = 10, height = 5, dpi = 300)
markers <- c("SFTPC", "SCGB1A1", "AGER", "EPCAM", "KRT15", "CD3E", "LYZ", "CHGA", "SYP", "INSM1", "ASCL1")
p <- DotPlot(obj, features = markers, group.by = "seurat_clusters") + RotatedAxis()
ggsave("classification_markers.png", p, width = 10, height = 7, dpi = 300)
deg <- FindAllMarkers(obj, only.pos = TRUE, logfc.threshold = 0.25, min.pct = 0.25, test.use = "wilcox")
write.table(deg, "epithelial_cluster_markers.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

## ---- 5. manual classification (cluster numbers of the resolution 0.6 clustering) -----------
# 10: ciliated (normal-like), 17: club (normal-like), 16: lymphocyte markers (CD3E, MS4A1, IGKV; ambiguous)
# Normal-like clusters had lower CNV scores than the remaining clusters, which were classified as malignant.
normal_clusters <- c("10", "17")
amb_clusters    <- "16"
cl <- as.character(obj$seurat_clusters)
obj$subcluster <- factor(ifelse(cl %in% normal_clusters, "normal", ifelse(cl %in% amb_clusters, "AMB", "tumor")),
                         levels = c("tumor", "normal", "AMB"))
print(table(obj$seurat_clusters, obj$subcluster))
tumor <- subset(obj, subset = subcluster == "tumor")

## ---- 6. save ----------------------------------------------------------------------------------
saveRDS(obj, OUT_EPI_RDS)
saveRDS(tumor, OUT_TUMOR_RDS)
label_map <- unique(data.frame(seurat_clusters = cl, subcluster = obj$subcluster))
label_map <- label_map[order(as.integer(label_map$seurat_clusters)), ]
write.table(label_map, "cluster_label_mapping.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
per_sample <- as.data.frame(table(sample = obj$orig.ident, classification = obj$subcluster))
write.table(per_sample, "sample_classification_counts.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
