# =============================================================================
# 03. inferCNV heatmap of epithelial cells (Figure S2)
#
# Input : IN_CNV  (01_inferCNV.R: run.final.infercnv_obj)
#         EPI_RDS (02_cnv_score_and_malignant_classification.R: classified epithelial cells; subcluster, Histology)
# Steps : final inferCNV values of chr1-22, averaged in consecutive windows of BIN genes within each chromosome
#         (rendering only: one pixel of the figure covers dozens of genes)
#         -> rows = cells: reference cells (AT2 / AT1 / ciliated) on top, then observations ordered by sample and
#            malignant call (tumor / normal / AMB); observation cells without a call are not drawn
#            (e.g., the normal-tissue sample LUNG_N31, which was included in the inferCNV run)
#         -> ComplexHeatmap with reference cell type, histology, sample and malignant call annotations
#         -> Figure S2A as placed: the same matrix, rows and colour limits drawn as a split heatmap (reference / observations,
#            chromosomes 1-22) with four annotation tracks (80 x 150 mm), plus reference cell type and inferCNV legends
# Output: HEATMAP.png, HEATMAP.pdf, FigS2A_inferCNV_heatmap.pdf, FigS2A_reference_legend.pdf, FigS2A_inferCNV_legend.pdf
#         (sample, malignant call and histology legends of Figure S2: 10_figures_epithelial.R)
# Tools : inferCNV 1.22.0, ComplexHeatmap, circlize, ggplot2
# =============================================================================
library(infercnv)
library(Seurat)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(ggplot2)

IN_CNV  <- "inferCNV_output/run.final.infercnv_obj"
EPI_RDS <- "epithelial_classified.rds"
COLOR_R <- "../00_common/color.R"
HEATMAP <- "inferCNV_heatmap"          # .png / .pdf
BIN     <- 15                           # genes per window within a chromosome
source(COLOR_R)

## ---- 1. malignant call and histology of each classified epithelial cell -------------------
epi <- readRDS(EPI_RDS)
call_of <- setNames(as.character(epi$subcluster), colnames(epi))
hist_of <- setNames(as.character(epi$Histology), as.character(epi$orig.ident))
rm(epi); invisible(gc())

## ---- 2. final inferCNV values, windows of BIN genes ----------------------------------------
infercnv_obj <- readRDS(IN_CNV)
E   <- infercnv_obj@expr.data
go  <- infercnv_obj@gene_order
ref <- infercnv_obj@reference_grouped_cell_indices
obs <- infercnv_obj@observation_grouped_cell_indices
cn  <- colnames(E)

grp <- smp <- rep(NA_character_, length(cn))
for (g in names(ref)) grp[ref[[g]]] <- g
for (g in names(obs)) smp[obs[[g]]] <- sub("_epi$", "", g)
isref <- !is.na(grp)
call  <- ifelse(isref, "reference", call_of[gsub("\\.", "-", cn)])   # inferCNV cell names use "." for "-"

# chromosome-wise gene windows
chr <- factor(go$chr, levels = paste0("chr", 1:22))
ok  <- !is.na(chr)
E <- E[ok, , drop = FALSE]; chr <- droplevels(chr[ok])
idx <- unlist(lapply(levels(chr), function(c) { i <- which(chr == c); split(i, ceiling(seq_along(i) / BIN)) }), recursive = FALSE)
binchr <- rep(levels(chr), times = sapply(levels(chr), function(c) ceiling(sum(chr == c) / BIN)))
M <- vapply(idx, function(i) colMeans(E[i, , drop = FALSE]), numeric(ncol(E)))
dimnames(M) <- list(cn, paste0("b", seq_len(ncol(M))))
M <- round(M, 4)
rm(infercnv_obj, E); invisible(gc())

## ---- 3. rows: drop observation cells without a call, order --------------------------------------
rm_ <- data.frame(sample = ifelse(isref, grp, smp), call = call, block = ifelse(isref, "Reference", "Observations"),
                  stringsAsFactors = FALSE)
drop <- !isref & is.na(rm_$call)
M <- M[!drop, , drop = FALSE]; rm_ <- rm_[!drop, ]

# row order: reference (by cell type) -> observations (by sample, then call)
CALL_LV <- c("tumor", "normal", "AMB", "reference")
rm_$call  <- factor(rm_$call, levels = intersect(CALL_LV, unique(rm_$call)))
rm_$block <- factor(rm_$block, levels = c("Reference", "Observations"))
o <- order(rm_$block, rm_$sample, rm_$call)
M <- M[o, , drop = FALSE]; rm_ <- rm_[o, ]

## ---- 4. heatmap ------------------------------------------------------------------------------------
# colours
q <- quantile(M, c(0.01, 0.99)); lim <- max(abs(q - 1))
col_fun  <- colorRamp2(c(1 - lim, 1, 1 + lim), unname(INFERCNV_COL))
CALL_COL <- MALIGNANT_CALL_COL[levels(rm_$call)]
REFCT    <- c("AT2", "AT1", "Ciliated")
REF_COL  <- INFERCNV_REF_COL
refv <- ifelse(rm_$sample %in% REFCT, rm_$sample, NA)
smpv <- ifelse(rm_$sample %in% REFCT, NA, rm_$sample)
smps <- sort(unique(na.omit(smpv)))
set.seed(1)
SMP_COL  <- setNames(grDevices::hcl.colors(length(smps), "Dark 3")[(seq_along(smps) * 7) %% length(smps) + 1], smps)
histv    <- unname(hist_of[rm_$sample])                                  # NA for reference rows
HIST_COL <- HISTOLOGY_COL

ra <- rowAnnotation(
  `ref celltype` = factor(refv, levels = REFCT), Histology = histv, sample = smpv, call = rm_$call,
  col = list(`ref celltype` = REF_COL, Histology = HIST_COL, sample = SMP_COL, call = CALL_COL),
  na_col = "white", gp = gpar(col = NA), annotation_name_gp = gpar(fontsize = 8), simple_anno_size = unit(3, "mm"),
  annotation_legend_param = list(
    `ref celltype` = list(title = "Reference celltype", nrow = 1, labels_gp = gpar(fontsize = 7), title_gp = gpar(fontsize = 8, fontface = "bold")),
    Histology      = list(title = "Histology", nrow = 1, labels_gp = gpar(fontsize = 7), title_gp = gpar(fontsize = 8, fontface = "bold")),
    sample         = list(title = "Sample", nrow = 5, labels_gp = gpar(fontsize = 6), title_gp = gpar(fontsize = 8, fontface = "bold"),
                          grid_height = unit(2.6, "mm"), grid_width = unit(2.6, "mm")),
    call           = list(title = "Malignant call", nrow = 1, labels_gp = gpar(fontsize = 7), title_gp = gpar(fontsize = 8, fontface = "bold"))))

ht <- Heatmap(M, name = "inferCNV\n(modified expr.)", col = col_fun,
  cluster_columns = FALSE, column_split = factor(binchr, levels = paste0("chr", 1:22)),
  cluster_column_slices = FALSE, column_gap = unit(0.35, "mm"),
  column_title_gp = gpar(fontsize = 6.5), column_title_rot = 90, column_title_side = "bottom", show_column_names = FALSE,
  cluster_rows = FALSE, row_split = rm_$block, cluster_row_slices = FALSE,
  row_title_gp = gpar(fontsize = 10, fontface = "bold"), row_gap = unit(1.5, "mm"),
  show_row_names = FALSE, right_annotation = ra, border = TRUE, use_raster = TRUE, raster_quality = 3,
  heatmap_legend_param = list(at = round(c(1 - lim, 1, 1 + lim), 2), title_gp = gpar(fontsize = 8, fontface = "bold"),
                              labels_gp = gpar(fontsize = 7), direction = "horizontal",
                              legend_width = unit(3.2, "cm"), grid_height = unit(3.5, "mm")))

draw_heatmap <- function() draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "bottom", merge_legend = TRUE,
                                padding = unit(c(2, 2, 2, 2), "mm"),
                                column_title = "inferCNV — epithelial cells (chromosome-ordered)",
                                column_title_gp = gpar(fontsize = 12, fontface = "bold"))
png(paste0(HEATMAP, ".png"), width = 10, height = 12, units = "in", res = 600, type = "cairo", antialias = "none")
draw_heatmap(); dev.off()
pdf(paste0(HEATMAP, ".pdf"), width = 10, height = 12)
draw_heatmap(); dev.off()

## ---- 5. Figure S2A as placed: split heatmap with annotation tracks (Arial) + legends --------------------------------------
# same matrix M, row order and colour limits as section 4; call colours of Figure S2 (EPI_CALL_COL, as in the S2B call UMAP)
spl <- rm_$block
ht2 <- Heatmap(M, name = "inferCNV", col = col_fun, width = unit(60, "mm"),
  cluster_columns = FALSE, column_split = factor(binchr, levels = paste0("chr", 1:22)), cluster_column_slices = FALSE,
  column_gap = unit(.2, "mm"), column_title = as.character(1:22), column_title_gp = gpar(fontsize = 6, fontfamily = "Arial"), column_title_rot = 90,
  column_title_side = "bottom", show_column_names = FALSE, cluster_rows = FALSE, row_split = spl, cluster_row_slices = FALSE,
  row_title = c("Ref.", "Observations"), row_title_gp = gpar(fontsize = 7, fontfamily = "Arial", fontface = "bold"),
  row_gap = unit(1, "mm"), show_row_names = FALSE, border = TRUE, border_gp = gpar(col = "grey40", lwd = .5),
  use_raster = TRUE, raster_quality = 8, raster_device = "png", raster_by_magick = FALSE, show_heatmap_legend = FALSE)
tracks <- list(list(refv, REF_COL, "Ref. type"), list(histv, HIST_COL, "Histology"),
               list(smpv, SMP_COL, "Sample"), list(as.character(rm_$call), c(EPI_CALL_COL, MALIGNANT_CALL_COL["reference"]), "Call"))
for (tr in tracks) {
  ht2 <- ht2 + Heatmap(matrix(tr[[1]], ncol = 1), name = tr[[3]], col = tr[[2]], width = unit(2, "mm"),
    cluster_rows = FALSE, cluster_columns = FALSE, row_split = spl, cluster_row_slices = FALSE,
    show_row_names = FALSE, show_column_names = FALSE, column_title = tr[[3]], column_title_side = "bottom",
    column_title_rot = 90, column_title_gp = gpar(fontsize = 6, fontfamily = "Arial"),
    row_gap = unit(1, "mm"), na_col = "#FFFFFF00", rect_gp = gpar(col = NA), show_heatmap_legend = FALSE,
    use_raster = TRUE, raster_quality = 8, raster_device = "png", raster_by_magick = FALSE)
}
cairo_pdf("FigS2A_inferCNV_heatmap.pdf", width = 80 / 25.4, height = 150 / 25.4, family = "Arial", bg = "transparent")
draw(ht2, padding = unit(c(1, 1, 1, 1), "mm"), ht_gap = unit(.4, "mm"), newpage = TRUE)
dev.off()

# legends (Arial 6 pt): reference cell type, inferCNV colour scale
blank <- theme(text = element_text(family = "Arial"), plot.background = element_blank(), panel.background = element_blank(),
               legend.background = element_blank())
savep <- function(p, name, w, h) ggsave(paste0(name, ".pdf"), p, width = w, height = h, units = "mm", device = cairo_pdf, bg = "transparent")
legend_grid <- function(labels, cols, ncol, w, h, sz = 6) {
  nr <- ceiling(length(labels) / ncol); i <- seq_along(labels) - 1
  ld <- data.frame(label = labels, col = unname(cols), x = (i %/% nr) * w / ncol + 1, y = h - 2 - (i %% nr) * (h - 4) / max(1, nr - 1))
  ggplot(ld, aes(x, y)) + geom_point(aes(colour = col), size = 1.2) + scale_colour_identity() +
    geom_text(aes(label = label), nudge_x = 2, hjust = 0, size = sz / 2.845276, family = "Arial") +
    coord_fixed(xlim = c(0, w), ylim = c(0, h), expand = FALSE, clip = "off") + theme_void() + theme(plot.margin = margin(0, 0, 0, 0)) + blank
}
savep(legend_grid(names(REF_COL), REF_COL, 3, 46, 6, 6), "FigS2A_reference_legend", 46, 6)
z  <- seq(1 - lim, 1 + lim, length.out = 200)
gd <- data.frame(x = seq(1, 31, length.out = 200), col = col_fun(z))
gg <- ggplot(gd) + geom_rect(aes(xmin = x - .08, xmax = x + .08, ymin = 4, ymax = 6, fill = col)) + scale_fill_identity() +
  annotate("text", x = c(3, 16, 29), y = 1.5, label = round(c(1 - lim, 1, 1 + lim), 2), size = 6 / 2.845276, family = "Arial") +
  annotate("text", x = 16, y = 8.5, label = "inferCNV", size = 7 / 2.845276, family = "Arial") +
  coord_fixed(xlim = c(0, 32), ylim = c(0, 11), expand = FALSE, clip = "off") + theme_void() + theme(plot.margin = margin(0, 0, 0, 0)) + blank
savep(gg, "FigS2A_inferCNV_legend", 32, 11)
