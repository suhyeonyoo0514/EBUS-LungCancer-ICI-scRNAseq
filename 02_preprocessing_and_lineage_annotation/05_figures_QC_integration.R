# =============================================================================
# 05 figures. Quality control, batch correction and clusters: Figure S1A-E
#
# Input : RAW_RDS (merged_raw.rds, 01_merge_QC.R: all droplets before QC)
#         LINEAGE_RDS (integrated_lineage.rds, 03_integration_clustering_lineage.R: umap = unintegrated UMAP (PCA 1-11),
#           integrated.umap = Harmony UMAP (Harmony 1-15), seurat_clusters = resolution 0.3 (18 clusters, 0-17), cell_lineage)
#         SAMPLE_TABLE (one row per sample: orig.ident, Tissue_origin, Histology)
# Steps : 1. Figure S1A: per-sample violins of nFeature_RNA, nCount_RNA and percent.mt before QC (QC cut-offs dotted)
#         2. Figure S1B: nCount_RNA vs percent.mt and vs nFeature_RNA; cells removed by each cut-off in red (points rasterised)
#         3. Figure S1C: UMAP coloured by sample before (unintegrated) and after Harmony; sample colours = colours of S1A
#         4. Figure S1D: UMAP coloured by cluster; clusters coloured by shades of their majority-lineage colour
#         5. Figure S1E: canonical marker dot plot by cluster (lineage blocks) with cluster colours, tissue-origin and
#            histology composition and cells per cluster
# Output: FigS1A_QC_violin.pdf, FigS1B_QC_scatter.pdf, FigS1C_sample_UMAP_unintegrated.pdf / _integrated.pdf,
#         FigS1D_cluster_UMAP.pdf, FigS1E_marker_dotplot.png / .pdf
# Tools : Seurat 5, ggplot2, patchwork, ggrastr, ggrepel, scales, grid
# =============================================================================
library(Seurat)
library(ggplot2)
library(patchwork)
library(ggrastr)
library(grid)
source("../00_common/color.R")
source("../00_common/plot_umap_from_table.R")      # DimPlot2_txt
source("../00_common/plot_dotplot_from_table.R")   # dotplot_stats, DotPlot2_txt

RAW_RDS      <- "merged_raw.rds"
LINEAGE_RDS  <- "integrated_lineage.rds"
SAMPLE_TABLE <- "sample_table.csv"

mito.cutoff  <- 25      # as in 01_merge_QC.R
nFeature.min <- 200

transparent <- theme(text = element_text(family = "Arial"), plot.background = element_blank(),
                     panel.background = element_blank(), legend.background = element_blank(), legend.box.background = element_blank())
save_panel <- function(p, name, w, h)
  ggsave(paste0(name, ".pdf"), p, width = w, height = h, units = "mm", device = cairo_pdf, bg = "transparent")

## ---- 1. Figure S1A: QC violins (all droplets before QC) ------------------------------------------------------------------
raw <- readRDS(RAW_RDS)
raw[["percent.mt"]] <- PercentageFeatureSet(raw, pattern = "^MT-")   # as in 01_merge_QC.R (computed after OUT_RAW_RDS was saved)
md <- raw@meta.data[, c("orig.ident", "nFeature_RNA", "nCount_RNA", "percent.mt")]
rm(raw); invisible(gc())
sample_order <- sort(unique(as.character(md$orig.ident)))
md$orig.ident <- factor(md$orig.ident, levels = sample_order)
metrics <- c("nFeature_RNA", "nCount_RNA", "percent.mt")
long <- do.call(rbind, lapply(metrics, function(v) data.frame(sample = md$orig.ident, value = md[[v]], metric = v)))
long$metric <- factor(long$metric, levels = metrics)
cutoffs <- data.frame(metric = factor(c("nFeature_RNA", "percent.mt"), levels = metrics), cut = c(nFeature.min, mito.cutoff))

p <- ggplot(long, aes(sample, value, fill = sample)) +
  geom_violin(scale = "width", width = .96, linewidth = .20, colour = "grey20") +
  geom_hline(data = cutoffs, aes(yintercept = cut), linetype = "dotted", linewidth = .176) +
  facet_wrap(~ metric, ncol = 1, scales = "free_y", strip.position = "top") +
  scale_y_continuous(
    breaks = function(lim) if (max(lim) > 200000) c(0, 200000, 400000) else
      if (max(lim) > 2000) c(0, 10000) else c(0, 50, 100),
    labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 6, base_family = "Arial") +
  theme(text = element_text(family = "Arial", size = 6),
        plot.background = element_blank(), panel.background = element_blank(),
        legend.background = element_blank(), legend.box.background = element_blank(),
        legend.position = "none", axis.line = element_line(linewidth = .176),
        axis.ticks = element_line(linewidth = .176), axis.ticks.length = unit(.7, "mm"),
        axis.text = element_text(size = 6, colour = "black"),
        axis.text.x = element_text(angle = 90, size = 6, hjust = 1, vjust = .5),
        strip.background = element_blank(),
        strip.text = element_text(size = 6, face = "bold", margin = margin(0, 0, .7, 0, "mm")),
        panel.spacing.y = unit(1.2, "mm"),
        plot.margin = margin(1.2, 1, 1, 1, "mm"))
save_panel(p, "FigS1A_QC_violin", 156, 74)
# sample colours of S1A (ggplot2 default discrete colours over the sorted samples), reused in S1C
SAMPLE_COL <- setNames(scales::hue_pal()(length(sample_order)), sample_order)

## ---- 2. Figure S1B: QC scatter plots, removed cells in red ---------------------------------------------------------------
base_theme <- theme_classic(base_size = 7, base_family = "Arial") + transparent +
  theme(axis.line = element_line(linewidth = .176), axis.ticks = element_line(linewidth = .176), axis.text = element_text(size = 7),
        axis.ticks.length = unit(1, "mm"), plot.title = element_text(size = 7, face = "bold"),
        plot.margin = margin(2, 2, 2, 2), legend.position = "none")
ss <- lapply(c("percent.mt", "nFeature_RNA"), function(v) {
  md$removed <- if (v == "percent.mt") md$percent.mt >= mito.cutoff else md$nFeature_RNA < nFeature.min
  ggplot(md, aes(x = nCount_RNA, y = .data[[v]], colour = removed)) +
    geom_point_rast(size = .18, raster.dpi = 1200) + scale_colour_manual(values = c("FALSE" = "darkgrey", "TRUE" = "red")) +
    geom_hline(yintercept = if (v == "percent.mt") mito.cutoff else nFeature.min, linetype = "dotted", linewidth = .176) +
    labs(x = "nCount_RNA", y = v) + base_theme +
    scale_x_continuous(breaks = c(0, 200000, 400000), labels = c("0", "200k", "400k"))
})
save_panel(wrap_plots(ss, nrow = 1), "FigS1B_QC_scatter", 60, 45)
rm(md, long); invisible(gc())

## ---- cell table of the integrated object ---------------------------------------------------------------------------------
obj <- readRDS(LINEAGE_RDS)
DefaultAssay(obj) <- "RNA"
cl <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE, check.names = FALSE)
cells <- data.frame(cell = colnames(obj), orig.ident = as.character(obj$orig.ident),
                    seurat_clusters = as.character(obj$seurat_clusters), cell_lineage = as.character(obj$cell_lineage),
                    stringsAsFactors = FALSE)
stopifnot(setequal(unique(cells$orig.ident), sample_order))

## ---- 3. Figure S1C: sample UMAP before / after Harmony ------------------------------------------------------------------
for (s in list(list(reduction = "umap", tag = "unintegrated", title = "Unintegrated"),
               list(reduction = "integrated.umap", tag = "integrated", title = "Integrated"))) {
  um <- Embeddings(obj, s$reduction)[, 1:2]
  d <- data.frame(cells[, c("cell", "orig.ident")], UMAP1 = um[, 1], UMAP2 = um[, 2])
  p <- DimPlot2_txt(d, group.by = "orig.ident", dims = c("UMAP1", "UMAP2"), cols = SAMPLE_COL,
                    label = FALSE, repel = TRUE, label.size = 4.6,
                    label.box.padding = 0.75, label.force = 14,
                    pt.size = 0.65, alpha = 0.9,
                    axis_labels = c("UMAP_1", "UMAP_2"), arrows = TRUE, arrow.space = 0.11,
                    text_size = 12, legend.text.size = 11.5,
                    key.size = 0.62, legend.point.size = 4.2,
                    legend.title = "Sample", title = s$title) +
    theme(legend.position = "none")       # samples are identified by the S1A colours
  p$layers[[1]] <- rasterise(p$layers[[1]], dpi = 400)   # ~1,200 ppi at the 52 mm placed width; axes and title stay vector
  ggsave(paste0("FigS1C_sample_UMAP_", s$tag, ".pdf"), p, width = 6.6, height = 6.2, bg = "white", device = cairo_pdf)
}

## ---- 4. Figure S1D: cluster UMAP ------------------------------------------------------------------------------------------
um <- Embeddings(obj, "integrated.umap")[, 1:2]
d <- data.frame(cells, UMAP1 = um[, 1], UMAP2 = um[, 2])
LIN_LV <- names(CELL_LINEAGE_COL)
# cluster -> majority lineage; order: lineage, then cluster size (descending)
cl2lin <- tapply(d$cell_lineage, d$seurat_clusters, function(x) names(sort(table(x), decreasing = TRUE))[1])
cl_lin <- factor(cl2lin, levels = LIN_LV)
sz  <- table(d$seurat_clusters)
ord <- names(cl2lin)[order(cl_lin, -as.integer(sz[names(cl2lin)]))]
# cluster colours: the lineage colour, then darker shades for further clusters of the same lineage
darken <- function(col, amt) {          # amt = 0 -> the colour, 1 -> black
  rgbv <- grDevices::col2rgb(col)[, 1]
  grDevices::rgb(t(rgbv * (1 - amt)), maxColorValue = 255)
}
DOWN <- function(n) min(0.72, 0.26 * (n - 1))   # 2 clusters -> 0.26, 3 -> 0.52, 4 or more -> 0.72
CL_COL <- unlist(lapply(LIN_LV, function(L) {
  cls <- ord[cl_lin[ord] == L]; n <- length(cls)
  if (!n) return(NULL)
  base <- CELL_LINEAGE_COL[[L]]
  cols <- if (n == 1) base else grDevices::colorRampPalette(c(base, darken(base, DOWN(n))))(n)
  setNames(cols, cls)
}))
print(data.frame(cluster = ord, lineage = as.character(cl_lin[ord]), n = as.integer(sz[ord]), col = CL_COL[ord]), row.names = FALSE)
d$seurat_clusters <- factor(d$seurat_clusters, levels = ord)

p <- DimPlot2_txt(d, group.by = "seurat_clusters", dims = c("UMAP1", "UMAP2"), cols = CL_COL,
                  label = TRUE, repel = TRUE, label.size = 7 / 2.845276, label.box.padding = .3, label.force = 10,
                  pt.size = .19, alpha = .9, axis_labels = c("UMAP_1", "UMAP_2"), arrows = FALSE,
                  text_size = 7, line_width = .25, arrow_len = 5, anchor = 3, legend = "none", title = NULL) + transparent
p$layers[[1]] <- rasterise(p$layers[[1]], dpi = 1200)

# square page, 1:1 coordinates, axis arrows in a separate 9 mm margin
save_umap <- function(p, name, side, title = NULL) {
  p <- p + coord_fixed(ratio = 1, clip = "on") + theme_void(base_family = "Arial") +
    theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0)) + transparent + labs(title = NULL)
  cairo_pdf(paste0(name, ".pdf"), width = side / 25.4, height = side / 25.4, family = "Arial", bg = "transparent")
  grid.newpage()
  print(p, vp = viewport(x = unit(9, "mm"), y = unit(9, "mm"), width = unit(side - 10, "mm"), height = unit(side - 13, "mm"), just = c("left", "bottom")))
  pushViewport(viewport(xscale = c(0, side), yscale = c(0, side)))
  ar <- arrow(length = unit(1, "mm"), type = "open")
  grid.segments(x0 = unit(c(5, 5), "native"), y0 = unit(c(5, 5), "native"), x1 = unit(c(10, 5), "native"), y1 = unit(c(5, 10), "native"), arrow = ar, gp = gpar(lwd = .667))
  grid.text("UMAP_1", x = unit(7.5, "native"), y = unit(2, "native"), gp = gpar(fontsize = 7))
  grid.text("UMAP_2", x = unit(2, "native"), y = unit(7.5, "native"), rot = 90, gp = gpar(fontsize = 7))
  if (!is.null(title)) grid.text(title, x = unit(side / 2, "native"), y = unit(side - 1.5, "native"), gp = gpar(fontsize = 7, fontface = "bold"))
  dev.off()
}
save_umap(p, "FigS1D_cluster_UMAP", 55)

## ---- 5. Figure S1E: marker dot plot with cluster colour, composition and size bars -----------------------------------
markers <- list(
  "Epithelial" = c("EPCAM", "KRT19", "KRT18"),
  "NK/T"       = c("CD3D", "CD3E", "TRAC", "NKG7", "GNLY", "KLRD1"),
  "B/plasma"   = c("CD79A", "MS4A1", "MZB1", "IGHG3"),
  "Myeloid"    = c("LYZ", "CD68", "FCGR3A", "MARCO"),
  "Mast"       = c("KIT", "MS4A2", "GATA2"),
  "Stromal"    = c("PECAM1", "CLDN5", "COL1A1", "DCN"),
  "Oligo"      = c("OLIG1", "MOG", "CLDN11"),            # block title "Oligo" = Oligodendrocyte
  "RBC"        = c("HBA1", "HBB"))
# row order: Epithelial -> NK/T -> B/plasma -> Myeloid -> Mast -> Stromal -> Oligodendrocyte -> RBC -> AMB,
# clusters of a lineage by cell number (descending)
LIN_LV_E <- c("Epithelial", "NK/T", "B/plasma", "Myeloid", "Mast", "Stromal", "Oligodendrocyte", "RBC", "AMB")
genes <- unlist(markers, use.names = FALSE)
ex <- round(FetchData(obj, vars = genes, layer = "data"), 4)   # log-normalised expression
cells <- data.frame(cells, ex[cells$cell, genes], check.names = FALSE)
cells$Tissue_origin <- cl$Tissue_origin[match(cells$orig.ident, cl$orig.ident)]
cells$Histology     <- cl$Histology[match(cells$orig.ident, cl$orig.ident)]
rm(obj, ex); invisible(gc())

cl_lin_e <- factor(cl2lin, levels = LIN_LV_E)
CT <- names(cl2lin)[order(cl_lin_e, -as.integer(sz[names(cl2lin)]))]
print(data.frame(cluster = CT, lineage = as.character(cl_lin_e[CT]), n = as.integer(sz[CT])), row.names = FALSE)

st <- dotplot_stats(cells, group.by = "seurat_clusters", features = markers, group_levels = CT)

# dot plot (x = gene, y = cluster, lineage blocks)
p_dot <- DotPlot2_txt(st, group_levels = CT, flip = TRUE,
                      color_scheme = "BuRd", show_grid = FALSE, border = FALSE,
                      dot.range = c(0.6, 6.0), angle = 90, hjust = 1, vjust = 0.5,
                      legend_position = "right") +
  theme(axis.text.x  = element_text(size = 9.5, face = "italic", color = "black"),
        axis.text.y  = element_text(size = 11, color = "black"),
        panel.border = element_rect(colour = "grey80", fill = NA, linewidth = 0.35),
        panel.spacing = unit(2, "pt"),
        strip.background = element_blank(),
        strip.text   = element_text(size = 11, colour = "black", face = "bold", margin = margin(2, 0, 2, 0)),
        legend.title = element_text(size = 10.5, face = "bold"),
        legend.text  = element_text(size = 9.5),
        legend.key.size = unit(0.5, "cm"),
        plot.margin  = margin(4, 2, 4, 0))

# cluster colour dots (colours of Figure S1D) left of the cluster labels
p_col <- ggplot(data.frame(cluster = factor(CT, levels = rev(CT))), aes(x = 1, y = cluster, colour = cluster)) +
  geom_point(size = 2.5, shape = 16) +
  scale_colour_manual(values = CL_COL, guide = "none") +
  scale_y_discrete(expand = expansion(add = 0.5)) +
  theme_void() + theme(plot.margin = margin(4, 0, 4, 2))

# composition bars: tissue origin and histology of the cells of each cluster
comp_bar <- function(col, palette, title) {
  tb <- as.data.frame(table(cluster = cells$seurat_clusters, grp = cells[[col]]), stringsAsFactors = FALSE)
  tb <- tb[tb$cluster %in% CT, ]
  tb$cluster <- factor(tb$cluster, levels = rev(CT))
  tb$grp <- factor(tb$grp, levels = names(palette))
  ggplot(tb, aes(cluster, Freq, fill = grp)) +
    geom_col(position = "fill", width = 0.8) +
    scale_fill_manual(values = palette, name = title, drop = FALSE) +
    scale_x_discrete(expand = expansion(add = 0.5)) +
    scale_y_continuous(expand = c(0, 0)) +
    coord_flip() + labs(x = NULL, y = NULL) +
    theme_bw() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          panel.grid = element_blank(),
          panel.border = element_rect(linewidth = 0.35, color = "grey80", fill = NA),
          legend.title = element_text(size = 10.5, face = "bold"),
          legend.text  = element_text(size = 9.5),
          legend.key.size = unit(0.42, "cm"),
          plot.margin = margin(4, 2, 4, 2))
}
p_tis <- comp_bar("Tissue_origin", TISSUE_COL, "Tissue origin")
p_his <- comp_bar("Histology", HISTOLOGY_COL, "Histology")

# cells per cluster (linear axis on top), coloured by the majority lineage
nd <- data.frame(cluster = factor(CT, levels = rev(CT)), n = as.integer(sz[CT]),
                 lin = factor(cl2lin[CT], levels = LIN_LV_E))
p_n <- ggplot(nd, aes(cluster, n, fill = lin)) +
  geom_col(width = 0.8) +
  scale_fill_manual(values = CELL_LINEAGE_COL, guide = "none") +
  scale_x_discrete(expand = expansion(add = 0.5)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.04)), position = "right",
                     breaks = c(0, 15000, 30000), labels = c("0", "15k", "30k")) +
  coord_flip() + labs(x = NULL, y = NULL) + ggtitle("Cells") +
  theme_bw() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.x.top  = element_text(size = 8, color = "black"),
        axis.ticks.x.top = element_line(color = "grey70", linewidth = 0.3),
        panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 0.35, color = "grey80", fill = NA),
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5, margin = margin(b = 2)),
        plot.margin = margin(4, 2, 4, 2))

p <- p_col + p_dot + p_tis + p_his + p_n +
  plot_layout(nrow = 1, widths = c(0.025, 1, 0.13, 0.13, 0.17), guides = "collect") &
  theme(legend.position = "right")
ggsave("FigS1E_marker_dotplot.png", p, width = 12.6, height = 6.4, dpi = 600, bg = "white")
ggsave("FigS1E_marker_dotplot.pdf", p, width = 12.6, height = 6.4, bg = "white")
