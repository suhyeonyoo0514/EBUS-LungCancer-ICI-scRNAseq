# =============================================================================
# 01. Seurat object construction and cell QC
#
# Input : Cell Ranger 7.0.0 filtered matrices (sample_filtered_feature_bc_matrix)
#           CR_MULTI_DIR/<library>/count/   5' libraries (multiplexed pools and single samples; cellranger multi)
#           CR_COUNT_DIR/<library>/count/   3' single-sample libraries (cellranger count)
#         DEMUX_RDS: barcode -> donor table of each multiplexed pool (01_demultiplexing_for_multiplexed_library)
# Steps : multiplexed pools -> assign donor, drop doublet (DBL) and ambiguous (AMB) droplets
#         -> merge all libraries (RNA layers split by Batch = 10x library)
#         -> QC: nFeature_RNA > 200 and percent.mt < 25
# Output: OUT_RAW_RDS (merged, before QC), OUT_QC_RDS (after QC), QC plots
# Tools : Seurat 5 (https://satijalab.org/seurat/)
# =============================================================================
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

CR_MULTI_DIR <- "cellranger_multi"
CR_COUNT_DIR <- "cellranger_count"
DEMUX_RDS    <- "per-pool-barcode-sample.rds"
OUT_RAW_RDS  <- "merged_raw.rds"
OUT_QC_RDS   <- "merged_QC.rds"

mito.cutoff  <- 25
nFeature.min <- 200

## ---- 1. multiplexed pools: assign donor, drop DBL / AMB ----------------------
df.list <- readRDS(DEMUX_RDS)
demulti.samples <- names(df.list)

demulti.sr.list <- list()
for (ds in demulti.samples) {
  tmp.df <- df.list[[ds]] %>% select(-DROPLET.TYPE)
  rownames(tmp.df) <- tmp.df$BARCODE
  raw.sr <- Read10X(file.path(CR_MULTI_DIR, ds, "count/sample_filtered_feature_bc_matrix"))
  sr <- CreateSeuratObject(raw.sr, min.cells = 1, project = ds)
  sr <- AddMetaData(sr, tmp.df)
  sr <- subset(sr, (orig.ident != "DBL") & (orig.ident != "AMB"))
  sr$Index <- paste0(sr$orig.ident, "-", sr$BARCODE)
  sr$BARCODE <- NULL
  sr <- RenameCells(sr, new.names = sr$Index)
  demulti.sr.list[[ds]] <- sr
}

## ---- 2. single-sample libraries ---------------------------------------------
cellrangerMulti.samples <- setdiff(list.files(CR_MULTI_DIR), demulti.samples)
cellrangerCount.samples <- list.files(CR_COUNT_DIR)
single.samples <- c(cellrangerCount.samples, cellrangerMulti.samples)

single.sr.list <- list()
for (ss in single.samples) {
  cr.dir <- ifelse(ss %in% cellrangerMulti.samples, CR_MULTI_DIR, CR_COUNT_DIR)
  raw.sr <- Read10X(file.path(cr.dir, ss, "count/sample_filtered_feature_bc_matrix"))
  sr <- CreateSeuratObject(raw.sr, min.cells = 1, project = ss)
  sr$Index <- paste0(sr$orig.ident, "-", rownames(sr@meta.data))
  sr$Batch <- sr$orig.ident
  sr <- RenameCells(sr, new.names = sr$Index)
  single.sr.list[[ss]] <- sr
}

## ---- 3. merge (RNA layers split by Batch) ------------------------------------
demulti.merged <- merge(x = demulti.sr.list[[1]], y = demulti.sr.list[-1])
single.merged  <- merge(x = single.sr.list[[1]],  y = single.sr.list[-1])
sr_merged <- merge(demulti.merged, single.merged)
sr_merged[["RNA"]] <- JoinLayers(sr_merged[["RNA"]])
sr_merged[["RNA"]] <- split(sr_merged[["RNA"]], f = sr_merged$Batch)
saveRDS(sr_merged, OUT_RAW_RDS)

## ---- 4. QC plots -------------------------------------------------------------
sr_merged[["percent.mt"]] <- PercentageFeatureSet(object = sr_merged, pattern = "^MT-")

p1 <- VlnPlot(sr_merged, group.by = "orig.ident", features = "nFeature_RNA", pt.size = 0) +
  geom_hline(yintercept = nFeature.min, linetype = "dotted", color = "black") +
  theme(legend.position = "none", axis.title.x = element_blank(), axis.text.x = element_blank())
p2 <- VlnPlot(sr_merged, group.by = "orig.ident", features = "nCount_RNA", pt.size = 0) +
  theme(legend.position = "none", axis.title.x = element_blank(), axis.text.x = element_blank())
p3 <- VlnPlot(sr_merged, group.by = "orig.ident", features = "percent.mt", pt.size = 0) +
  geom_hline(yintercept = mito.cutoff, linetype = "dotted", color = "black") +
  theme(legend.position = "none", axis.title.x = element_blank(), axis.text.x = element_text(angle = 90, face = "bold", size = 14))
ggsave(plot = p1 / p2 / p3, filename = "QC_VlnPlot.png", width = 15, height = 15, dpi = 600)

clean.theme <- theme(legend.position = "none", aspect.ratio = 1, panel.border = element_blank(),
                     panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank())
s1 <- FeatureScatter(sr_merged, feature1 = "nCount_RNA", feature2 = "percent.mt") +
  geom_point(aes(color = percent.mt >= mito.cutoff), size = 1.2) +
  scale_color_manual(values = c("TRUE" = "red", "FALSE" = "darkgrey")) +
  geom_hline(yintercept = mito.cutoff, linetype = "dotted", color = "black") + clean.theme
s2 <- FeatureScatter(sr_merged, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") +
  geom_point(aes(color = nFeature_RNA < nFeature.min), size = 1.2) +
  scale_color_manual(values = c("TRUE" = "red", "FALSE" = "darkgrey")) +
  geom_hline(yintercept = nFeature.min, linetype = "dotted", color = "black") + clean.theme
ggsave(plot = s1 | s2, filename = "QC_Scatter.png", width = 10, height = 7.5, dpi = 600)

## ---- 5. QC filter --------------------------------------------------------------
sr_merged <- subset(sr_merged, subset = nFeature_RNA > nFeature.min & percent.mt < mito.cutoff)
saveRDS(sr_merged, OUT_QC_RDS)
