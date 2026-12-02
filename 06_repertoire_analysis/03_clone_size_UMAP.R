# =============================================================================
# 03. Subtypes and clone sizes on the NK/T and B/plasma UMAPs (Figure 4B)
#
# Input : REP_RDS (TCR_BCR_seuratlist_cloneCallby_CTaa_processed.rds, 01_scRepertoire_clonotypes.R;
#           $tcr / $bcr = NK/T and B/plasma objects of 04_total_immune_analysis with clonotype columns, integrated.umap)
# Steps : B1 NK/T subtypes (imm_anno_lv2, all 58,303 NK/T cells), labels on the data, no legend
#         B2 NK/T clone size (cloneSize2; NA(3P) = 3' sample, not.detected = 5' cell without a paired clonotype),
#            points drawn in legend order so that expanded clones are on top
#         B3 B/plasma subtypes (all 10,971 B/plasma cells); B4 B/plasma clone size (as B2)
#         UMAP plotting function DimPlot2_txt (SeuratExtend::DimPlot2 style, from a coordinate table)
#         Labels drawn with the wording of the final figure (display map LAB_CLONE; titles = number of cells
#         drawn (B1, B3) or number of cells with a paired clonotype (B2, B4))
# Output: Fig4_T_subtype_umap, Fig4_clonality_umap, Fig4_B_subtype_umap, Fig4_clonality_umap_B (.png / .pdf)
# Tools : Seurat 5.2.1, ggplot2, ggrepel 0.9.6, ragg
# =============================================================================
suppressMessages({ library(Seurat); library(ggplot2) })
source("../00_common/color.R")

REP_RDS <- "TCR_BCR_seuratlist_cloneCallby_CTaa_processed.rds"
RED     <- "integrated.umap"

source("../00_common/plot_umap_from_table.R")   # DimPlot2_txt (SeuratExtend::DimPlot2 style, from a coordinate table)

save_umap <- function(p, name, W, H) {
  png_ok <- requireNamespace("ragg", quietly = TRUE)
  if (png_ok) ggsave(paste0(name, ".png"), p, width = W, height = H, dpi = 600, bg = "white", device = ragg::agg_png) else
              ggsave(paste0(name, ".png"), p, width = W, height = H, dpi = 600, bg = "white", type = "cairo")
  ggsave(paste0(name, ".pdf"), p, width = W, height = H, bg = "white", device = cairo_pdf)
}

## coordinates, subtype and clone size per cell (all cells of the object)
cell_table <- function(o) {
  e <- Embeddings(o, RED)[, 1:2]
  cs <- as.character(o$cloneSize2); cs[is.na(cs)] <- "NA(3P)"
  data.frame(cell = colnames(o), UMAP1 = e[,1], UMAP2 = e[,2],
             cloneSize = cs, imm_anno_lv2 = as.character(o$imm_anno_lv2),
             stringsAsFactors = FALSE)
}
rep <- readRDS(REP_RDS)
dt <- cell_table(rep$tcr); db <- cell_table(rep$bcr); rm(rep); gc()

k <- 1.0
## clone-size legend / drawing order and colours
LV  <- c("NA(3P)", "not.detected",
         "Single (0 < X <= 1)", "Small (1 < X <= 5)", "Medium (5 < X <= 10)",
         "Large (10 < X <= 20)", "Hyperexpanded (20 < X <= Inf)")
PAL <- c(CLONE_NA_COL, CLONE_SIZE_COL)[LV]

## display labels of the final figure (Illustrator wording), applied only when drawing; analysis labels unchanged
LAB_CLONE  <- c("Hyperexpanded (20 < X <= Inf)" = "Hyperexp. (>20)", "Large (10 < X <= 20)" = "Large (11–20)",
                "Medium (5 < X <= 10)" = "Medium (6–10)", "Small (1 < X <= 5)" = "Small (2–5)",
                "Single (0 < X <= 1)" = "Single (1)")
relabel <- function(x, map) { y <- as.character(x); i <- y %in% names(map); y[i] <- map[y[i]]; y }
n_cells_title <- function(n) sprintf("%s cells", format(n, big.mark = ","))
## clone-size titles (Figure 4B2, B4): number of cells with a paired clonotype (all cells are drawn)
n_clonotype <- function(d) sum(as.character(d$cloneSize) %in% names(CLONE_SIZE_COL))

## =============================================================================================
## B1. NK/T subtypes
## =============================================================================================
pal <- c(TNK_SUBTYPE_COL, TNK_OTHER_COL)
d <- dt
d$imm_anno_lv2 <- factor(d$imm_anno_lv2, levels = names(pal))
d$label <- d$imm_anno_lv2

p <- DimPlot2_txt(d, group.by = "label", dims = c("UMAP1","UMAP2"),
                  cols = pal, label = TRUE, repel = TRUE,
                  label.size = 4.0 * k, label.box.padding = 0.6, label.force = 12,
                  pt.size = 1.5, alpha = 0.9,
                  axis_labels = c("UMAP_1","UMAP_2"), arrows = TRUE,
                  text_size = 12 * k,
                  title = n_cells_title(nrow(d))) +
  theme(legend.position = "none")     # labels on the data only
save_umap(p, "Fig4_T_subtype_umap", 6.6 * k, 6.2 * k)

## =============================================================================================
## B2. NK/T clone size
## =============================================================================================
d <- dt
d$cloneSize <- factor(d$cloneSize, levels = LV)
print(table(d$cloneSize, useNA = "ifany"))
d <- d[order(d$cloneSize), ]          # drawing order: grey first, expanded clones last (on top)
n_ct <- n_clonotype(d)
d$cloneSize <- factor(relabel(d$cloneSize, LAB_CLONE), levels = relabel(LV, LAB_CLONE))   # display label

p <- DimPlot2_txt(d, group.by = "cloneSize", dims = c("UMAP1","UMAP2"), cols = setNames(PAL, relabel(LV, LAB_CLONE)),
                  label = FALSE, shuffle = FALSE,
                  pt.size = 0.75, alpha = 0.9,
                  axis_labels = c("UMAP_1","UMAP_2"), arrows = TRUE,
                  text_size = 12 * k, legend.text.size = 12 * k,
                  key.size = 0.6 * k, legend.point.size = 4.2,
                  legend.title = "Clone size",
                  title = n_cells_title(n_ct))
save_umap(p, "Fig4_clonality_umap", 8.6 * k, 6.2 * k)

## =============================================================================================
## B3. B/plasma subtypes
## =============================================================================================
BLV <- names(B_SUBTYPE_COL)
d <- db
miss <- setdiff(unique(d$imm_anno_lv2), BLV)
if (length(miss)) stop("subtype without a colour: ", paste(miss, collapse = ", "))
d$imm_anno_lv2 <- factor(d$imm_anno_lv2, levels = BLV)
print(table(d$imm_anno_lv2))

p <- DimPlot2_txt(d, group.by = "imm_anno_lv2", dims = c("UMAP1","UMAP2"), cols = B_SUBTYPE_COL,
                  label = TRUE, repel = TRUE, label.size = 4.8 * k,
                  label.box.padding = 0.6, label.force = 10,
                  pt.size = 1.5, alpha = 0.9,
                  axis_labels = c("UMAP_1","UMAP_2"), arrows = TRUE,
                  text_size = 12 * k,
                  title = n_cells_title(nrow(d))) +
  theme(legend.position = "none")     # labels on the data only
save_umap(p, "Fig4_B_subtype_umap", 6.6 * k, 6.2 * k)

## =============================================================================================
## B4. B/plasma clone size
## =============================================================================================
d <- db
d$cloneSize <- factor(d$cloneSize, levels = LV)
print(table(d$cloneSize, useNA = "ifany"))
d <- d[order(d$cloneSize), ]
n_ct <- n_clonotype(d)
d$cloneSize <- factor(relabel(d$cloneSize, LAB_CLONE), levels = relabel(LV, LAB_CLONE))   # display label

p <- DimPlot2_txt(d, group.by = "cloneSize", dims = c("UMAP1","UMAP2"), cols = setNames(PAL, relabel(LV, LAB_CLONE)),
                  label = FALSE, shuffle = FALSE,
                  pt.size = 1.5, alpha = 0.9,
                  axis_labels = c("UMAP_1","UMAP_2"), arrows = TRUE,
                  text_size = 12 * k, legend.text.size = 12 * k,
                  key.size = 0.6 * k, legend.point.size = 4.2,
                  legend.title = "Clone size",
                  title = n_cells_title(n_ct))
save_umap(p, "Fig4_clonality_umap_B", 8.6 * k, 6.2 * k)
