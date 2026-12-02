# =============================================================================
# 01. Single-cell TCR / BCR clonotypes (scRepertoire) added to the NK/T and B/plasma objects
#
# Input : CR_MULTI_DIR/<library>/vdj_t/filtered_contig_annotations.csv and .../vdj_b/filtered_contig_annotations.csv
#           (Cell Ranger 7.0.0 multi, 5' libraries; <library> = Batch of the Seurat objects)
#         TNK_RDS (NK_T_subclusters.rds) and B_RDS (B_plasma_subclusters.rds) from 04_total_immune_analysis/02_immune_clustering_lv2.R
#           (meta.data: orig.ident, Batch, Index = <orig.ident>-<10x barcode>, imm_anno_lv2)
#         SAMPLE_TABLE (one row per sample: orig.ident, Platform = 3P / 5P)
# Steps : per 5' library: combineTCR / combineBCR -> barcodes reduced to the 10x barcode -> cells passing the Seurat QC
#           -> sample = orig.ident (demultiplexed donor), barcode = <orig.ident>-<10x barcode>
#         -> combineExpression (group.by sample, cloneCall "CTaa", chain "both", proportion = FALSE,
#              clone-size bins Single 1 / Small 2-5 / Medium 6-10 / Large 11-20 / Hyperexpanded > 20 cells)
#         -> clonotypes with a missing chain (CTaa "NA_..." or "..._NA", i.e. single-chain) set to NA;
#            cloneSize2 = cloneSize, "not.detected" for 5' cells without a paired clonotype, NA for 3' cells
# Output: OUT_RDS (list: $tcr = NK/T object, $bcr = B/plasma object, with CTgene, CTnt, CTaa, CTstrict, clonalProportion,
#         clonalFrequency, cloneSize, cloneSize2)
# Tools : scRepertoire 2.2.1, Seurat 5.2.1, dplyr, stringr, stringi
# =============================================================================
library(scRepertoire)
library(stringr)
library(dplyr)
library(Seurat)

CR_MULTI_DIR <- "cellranger_multi"
TNK_RDS      <- "NK_T_subclusters.rds"
B_RDS        <- "B_plasma_subclusters.rds"
SAMPLE_TABLE <- "sample_table.csv"
OUT_RDS      <- "TCR_BCR_seuratlist_cloneCallby_CTaa_processed.rds"

## clone-size levels (order used for the factors)
size.vector <- c(
  "Hyperexpanded (20 < X <= Inf)" = 7,
  "Large (10 < X <= 20)"          = 5,
  "Medium (5 < X <= 10)"          = 3,
  "Small (1 < X <= 5)"            = 2,
  "Single (0 < X <= 1)"           = 1,
  "not.detected"                  = 0
)

## library chemistry (3P / 5P) from the sample table
add_platform <- function(seurat_obj) {
  cl <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE)
  seurat_obj$Platform <- cl$Platform[match(seurat_obj$orig.ident, cl$orig.ident)]
  seurat_obj
}

## VDJ contigs per 5' library, matched to the cells of the Seurat object
#' @param seurat_obj  Seurat object (NK/T or B/plasma)
#' @param receptor    "TCR" or "BCR"
#' @param base_path   Cell Ranger multi output root
#' @return list of contig tables, one per library (Batch)
load_vdj_data <- function(seurat_obj, receptor = c("TCR", "BCR"),
                          base_path = CR_MULTI_DIR) {
  receptor   <- match.arg(receptor)
  vdj_subdir <- ifelse(receptor == "TCR", "vdj_t", "vdj_b")
  combine_fn <- ifelse(receptor == "TCR", combineTCR, combineBCR)

  batch_list    <- seurat_obj@meta.data %>%
    filter(Platform == "5P") %>%
    pull(Batch) %>% unique()

  combined.list <- list()

  for (batch in batch_list) {
    path <- file.path(base_path, batch, vdj_subdir, "filtered_contig_annotations.csv")
    tmp  <- read.csv(path)

    # combineTCR / combineBCR
    tmp.vdj <- combine_fn(input.data = tmp, samples = batch)[[1]]

    # cells of this library in the Seurat object (Index -> 10x barcode)
    df <- seurat_obj@meta.data %>%
      filter(Batch == batch) %>%
      select(orig.ident, Batch, Index) %>%
      mutate(Index = str_split_fixed(Index, pattern = "-", n = 2)[, 2])

    # barcode: "<batch>_<barcode>" -> "<barcode>"
    tmp.vdj$barcode <- sapply(tmp.vdj$barcode, function(bc) {
      start <- stringi::stri_locate_last_regex(bc, "\\d_")
      substr(bc, start[2] + 1, nchar(bc))
    })

    # keep cells that passed the Seurat QC
    tmp.vdj <- tmp.vdj %>% filter(barcode %in% df$Index)

    # sample = donor (orig.ident); barcode = cell name of the Seurat object
    tmp.vdj <- tmp.vdj %>%
      mutate(sample  = df$orig.ident[match(barcode, df$Index)],
             barcode = paste(sample, barcode, sep = "-"))

    combined.list[[batch]] <- tmp.vdj
  }
  combined.list
}

## after combineExpression: single-chain clonotypes -> NA; cloneSize2
#' @param seurat_obj  Seurat object after combineExpression
#' @param receptor    "TCR" or "BCR" (both are processed in the same way)
postprocess_metadata <- function(seurat_obj, receptor = c("TCR", "BCR")) {
  receptor <- match.arg(receptor)

  seurat_obj@meta.data <- seurat_obj@meta.data %>%
    mutate(
      # single-chain clonotypes (and cells of 3' samples) -> NA
      CTaa = ifelse(is.na(CTaa) | str_detect(CTaa, "^NA_|_NA$"), NA, CTaa),
      clonalProportion = ifelse(is.na(CTaa), NA, clonalProportion),
      clonalFrequency  = ifelse(is.na(CTaa), NA, clonalFrequency),
      cloneSize        = ifelse(is.na(CTaa), NA, as.character(cloneSize)),

      # no clonotype: 5' -> "not.detected", 3' -> NA
      cloneSize2 = case_when(
        is.na(cloneSize) & Platform == "3P" ~ NA_character_,
        is.na(cloneSize) & Platform == "5P" ~ "not.detected",
        TRUE ~ as.character(cloneSize)
      ),

      cloneSize  = factor(cloneSize,  names(size.vector)),
      cloneSize2 = factor(cloneSize2, names(size.vector))
    )
  seurat_obj
}

## =============================================================================================
## TCR
## =============================================================================================
t.obj <- add_platform(readRDS(TNK_RDS))
tcr.list  <- load_vdj_data(t.obj, receptor = "TCR")

tcr.sr <- combineExpression(
  tcr.list, t.obj,
  group.by       = "sample",
  proportion     = FALSE,
  cloneCall      = "CTaa",
  chain          = "both",
  cloneSize      = c(Single = 1, Small = 5, Medium = 10, Large = 20, Hyperexpanded = Inf)
)
tcr.sr <- postprocess_metadata(tcr.sr, receptor = "TCR")

## =============================================================================================
## BCR
## =============================================================================================
b.obj   <- add_platform(readRDS(B_RDS))
bcr.list  <- load_vdj_data(b.obj, receptor = "BCR")

bcr.sr <- combineExpression(
  bcr.list, b.obj,
  group.by   = "sample",
  proportion = FALSE,
  cloneCall  = "CTaa",
  cloneSize  = c(Single = 1, Small = 5, Medium = 10, Large = 20, Hyperexpanded = Inf)
)
bcr.sr <- postprocess_metadata(bcr.sr, receptor = "BCR")

sr.list <- list("tcr" = tcr.sr, "bcr" = bcr.sr)
saveRDS(sr.list, OUT_RDS)
