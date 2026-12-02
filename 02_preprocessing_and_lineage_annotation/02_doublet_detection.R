# =============================================================================
# 02. Doublet detection per 10x library (Batch) with DoubletFinder
#
# Input : IN_QC_RDS (01_merge_QC.R)
#         EXPECTED_DOUBLETS: expected number of doublets per Batch (columns sample, doublets), obtained by
#           entering the number of droplets of each Batch into the doublet estimation calculator of
#           Demuxafy (https://demultiplexing-doublet-detecting-docs.readthedocs.io/en/latest/test.html),
#           which follows the 10x Genomics multiplet rate
# Steps : per Batch: SCTransform -> PCA -> clustering (PCs 1-10)
#         -> pK = maximum mean-variance normalized bimodality coefficient (BCmvn; paramSweep, no ground truth)
#         -> nExp = expected doublets x (1 - homotypic proportion) -> doubletFinder (pN = 0.25)
# Output: OUT_CSV (Barcode, DoubletFinder_score, DoubletFinder_DropletType)
# Tools : DoubletFinder 2.0.6 (McGinnis et al., 2019; https://github.com/chris-mcginnis-ucsf/DoubletFinder), Seurat 5
# =============================================================================
library(Seurat)
library(DoubletFinder)
library(dplyr)
library(readr)

IN_QC_RDS         <- "merged_QC.rds"
EXPECTED_DOUBLETS <- "expected_doublets_per_batch.csv"
OUT_CSV           <- "DoubletFinder_results.csv"

sr_merged  <- readRDS(IN_QC_RDS)
db_list    <- read.csv(EXPECTED_DOUBLETS)
Batch_list <- unique(sr_merged@meta.data$Batch)

df.list <- list()
for (batch in Batch_list) {
  DefaultAssay(sr_merged) <- "RNA"
  seurat <- subset(sr_merged, subset = Batch == batch)

  ## pre-process (SCTransform)
  seurat <- SCTransform(seurat)
  seurat <- RunPCA(seurat)
  seurat <- RunUMAP(seurat, dims = 1:10)
  seurat <- FindNeighbors(seurat, dims = 1:10)
  seurat <- FindClusters(seurat)

  ## pK identification (no ground truth): maximum BCmvn
  sweep.res.list <- paramSweep(seurat, PCs = 1:10, sct = TRUE)
  sweep.stats    <- summarizeSweep(sweep.res.list, GT = FALSE)
  bcmvn          <- find.pK(sweep.stats)
  pK.best        <- as.numeric(as.character(bcmvn$pK[which(bcmvn$BCmetric == max(bcmvn$BCmetric))]))

  ## expected doublets, adjusted for homotypic doublets
  Idents(seurat)  <- seurat@meta.data$seurat_clusters
  homotypic.prop  <- modelHomotypic(Idents(seurat))
  doublet_number  <- db_list$doublets[db_list$sample == batch]
  nExp_poi.adj    <- round(doublet_number * (1 - homotypic.prop))

  ## DoubletFinder
  seurat <- doubletFinder(seurat, PCs = 1:10, pN = 0.25, pK = pK.best, nExp = nExp_poi.adj, reuse.pANN = NULL, sct = TRUE)
  meta <- seurat@meta.data
  doublets <- data.frame(Barcode                   = colnames(seurat),
                         DoubletFinder_score       = meta[, grepl(paste0("pANN_0.25_", pK.best), colnames(meta))],
                         DoubletFinder_DropletType = meta[, grepl(paste0("DF.classifications_0.25_", pK.best), colnames(meta))])
  doublets$DoubletFinder_DropletType <- gsub("Singlet", "singlet", doublets$DoubletFinder_DropletType) %>% gsub("Doublet", "doublet", .)
  df.list[[batch]] <- doublets
}

write.csv(bind_rows(df.list), file = OUT_CSV, row.names = FALSE)
