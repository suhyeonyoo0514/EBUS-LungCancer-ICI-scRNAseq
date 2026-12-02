# =============================================================================
# 10 figures. Epithelial re-clustering and malignant call: Figure S2B-C
#
# Input : EPI_RDS (epithelial_classified.rds, 02_cnv_score_and_malignant_classification.R: umap (Harmony 1-15),
#           seurat_clusters = resolution 0.6, subcluster = tumor / normal / AMB, cnv_score)
#         SAMPLE_TABLE (one row per sample: orig.ident, Histology)
# Steps : 1. Figure S2B: UMAPs coloured by cluster (labelled), sample, malignant call and histology (points rasterised),
#            and the sample / malignant-call / histology legends (the sample legend is shared with Figure S2A)
#         2. Figure S2C: violins of the CNV score and EPCAM, C22orf15, SCGB1A1 and CD3E expression by cluster; violin colour
#            = majority call of the cluster; clusters grouped by majority call (tumor -> normal -> AMB) and ordered by size;
#            CNV-score axis compressed above 0.04 (axis labels show the original values)
# Output: FigS2B_UMAP_clusters.pdf, FigS2B_UMAP_sample.pdf, FigS2B_UMAP_call.pdf, FigS2B_UMAP_histology.pdf,
#         FigS2_sample_legend.pdf, FigS2_call_legend.pdf, FigS2_histology_legend.pdf, FigS2C_violin.pdf, FigS2C_cluster_order.csv
# Tools : Seurat 5, ggplot2, tidyr, ggrepel, ggrastr
# =============================================================================
library(Seurat)
library(ggplot2)
library(tidyr)
library(ggrastr)
source("../00_common/color.R")
source("../00_common/plot_umap_from_table.R")   # DimPlot2_txt

EPI_RDS      <- "epithelial_classified.rds"
SAMPLE_TABLE <- "sample_table.csv"

blank <- theme(text = element_text(family = "Arial"), plot.background = element_blank(), panel.background = element_blank(),
               legend.background = element_blank())
savep <- function(p, name, w, h) ggsave(paste0(name, ".pdf"), p, width = w, height = h, units = "mm", device = cairo_pdf, bg = "transparent")
# legend as a grid of coloured points and labels (Arial 6 pt)
legend_grid <- function(labels, cols, ncol, w, h, sz = 6) {
  nr <- ceiling(length(labels) / ncol); i <- seq_along(labels) - 1
  ld <- data.frame(label = labels, col = unname(cols), x = (i %/% nr) * w / ncol + 1, y = h - 2 - (i %% nr) * (h - 4) / max(1, nr - 1))
  ggplot(ld, aes(x, y)) + geom_point(aes(colour = col), size = 1.2) + scale_colour_identity() +
    geom_text(aes(label = label), nudge_x = 2, hjust = 0, size = sz / 2.845276, family = "Arial") +
    coord_fixed(xlim = c(0, w), ylim = c(0, h), expand = FALSE, clip = "off") + theme_void() + theme(plot.margin = margin(0, 0, 0, 0)) + blank
}

## ---- cell table ----------------------------------------------------------------------------------------------------------
GEN <- c("EPCAM", "C22orf15", "SCGB1A1", "CD3E")   # markers reviewed for the malignant call
epi <- readRDS(EPI_RDS)
DefaultAssay(epi) <- "RNA"
um <- Embeddings(epi, "umap")[, 1:2]
d <- data.frame(cell = colnames(epi), umap1 = um[, 1], umap2 = um[, 2],
                seurat_clusters = as.character(epi$seurat_clusters), orig.ident = as.character(epi$orig.ident),
                subcluster = as.character(epi$subcluster), cnv_score = epi$cnv_score,
                round(FetchData(epi, vars = GEN, layer = "data"), 3), check.names = FALSE, stringsAsFactors = FALSE)
rm(epi, um); invisible(gc())
cl <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE, check.names = FALSE)
d$Histology <- cl$Histology[match(d$orig.ident, cl$orig.ident)]

## ---- 1. Figure S2B: UMAPs by cluster, sample, malignant call and histology -----------------------------------------------
d$subcluster <- factor(d$subcluster, levels = names(EPI_CALL_COL))
d$Histology  <- factor(d$Histology,  levels = names(HISTOLOGY_COL))
stopifnot(!anyNA(d$subcluster), !anyNA(d$Histology))
CL <- sort(unique(as.integer(d$seurat_clusters)))
d$seurat_clusters <- factor(as.character(d$seurat_clusters), levels = as.character(CL))
CL_COL <- setNames(grDevices::hcl.colors(length(CL), "Dark 3")[(seq_along(CL) * 7) %% length(CL) + 1], as.character(CL))
SMP <- sort(unique(as.character(d$orig.ident)))
d$orig.ident <- factor(as.character(d$orig.ident), levels = SMP)
SMP_COL <- setNames(grDevices::hcl.colors(length(SMP), "Dark 3")[(seq_along(SMP) * 7) %% length(SMP) + 1], SMP)   # = sample colours of Figure S2A
print(table(d$subcluster))

specs <- list(list(col = "seurat_clusters", cols = CL_COL,        title = "Clusters",       tag = "clusters",  label = TRUE),
              list(col = "orig.ident",      cols = SMP_COL,       title = "Sample",         tag = "sample",    label = FALSE),
              list(col = "subcluster",      cols = EPI_CALL_COL,  title = "Malignant call", tag = "call",      label = FALSE),
              list(col = "Histology",       cols = HISTOLOGY_COL, title = "Histology",      tag = "histology", label = FALSE))
for (s in specs) {
  p <- DimPlot2_txt(d, group.by = s$col, dims = c("umap1", "umap2"), cols = s$cols,
                    label = s$label, repel = TRUE, label.size = 6 / 2.845276, label.box.padding = .1, label.force = 5,
                    pt.size = .18, alpha = .9, legend = "none", arrows = FALSE, title = NULL) +
    coord_fixed(ratio = 1, clip = "on") + theme_void(base_family = "Arial") + blank +
    labs(title = s$title) + theme(legend.position = "none", plot.title = element_text(size = 7, face = "bold", hjust = .5), plot.margin = margin(2, 1, 1, 1))
  p$layers[[1]] <- rasterise(p$layers[[1]], dpi = 1200)
  savep(p, paste0("FigS2B_UMAP_", s$tag), 38, 38)
}
savep(legend_grid(names(SMP_COL), SMP_COL, 7, 160, 20, 6), "FigS2_sample_legend", 160, 20)
savep(legend_grid(names(EPI_CALL_COL), EPI_CALL_COL, 3, 46, 6, 6), "FigS2_call_legend", 46, 6)
savep(legend_grid(names(HISTOLOGY_COL), HISTOLOGY_COL, 2, 32, 10, 6), "FigS2_histology_legend", 32, 10)

## ---- 2. Figure S2C: CNV score and marker violins by cluster ---------------------------------------------------------------
FEAT <- c("cnv_score", GEN)
stopifnot(!any(is.na(d[, FEAT])))
scl     <- as.character(d$seurat_clusters)
cl_call <- tapply(as.character(d$subcluster), scl, function(x) names(sort(table(x), decreasing = TRUE))[1])   # majority call
cl_n    <- table(scl)
med_cnv <- tapply(d$cnv_score, scl, median)
# x order: majority call (tumor -> normal -> AMB), then cluster size (descending)
ordf <- data.frame(cluster = names(cl_call), call = factor(unname(cl_call), levels = names(EPI_CALL_COL)),
                   n = as.integer(cl_n[names(cl_call)]), stringsAsFactors = FALSE)
ordf <- ordf[order(ordf$call, -ordf$n), ]
CL <- ordf$cluster
d$cl <- factor(scl, levels = CL)
d$call_of_cl <- factor(unname(cl_call[scl]), levels = names(EPI_CALL_COL))
print(data.frame(ordf, median_cnv = round(as.numeric(med_cnv[CL]), 5)), row.names = FALSE)
write.csv(ordf, "FigS2C_cluster_order.csv", row.names = FALSE)

lg <- pivot_longer(d[, c("cl", "call_of_cl", FEAT)], -c(cl, call_of_cl), names_to = "feature", values_to = "val")
lg$feature <- factor(lg$feature, levels = FEAT)

# CNV score: long upper tail (max = 16 x q99) -> values above CUT compressed (piecewise linear, gap GAP) and labelled
# with the original values; "≈" marks the break (ggbreak cannot be combined with facets)
CUT <- 0.04                                   # about q99.9
GAP <- 0.009                                  # empty gap at the break
FSQ <- 0.018 / (max(d$cnv_score) - CUT)       # everything above CUT compressed into a height of 0.018
sq  <- function(v) ifelse(v <= CUT, v, CUT + GAP + (v - CUT) * FSQ)
lg$val <- ifelse(lg$feature == "cnv_score", sq(lg$val), lg$val)
CNV_BRK <- c(0, 0.01, 0.02, 0.03, CUT, sq(0.1), sq(0.3))
brk_fun <- function(lim) if (max(lim, na.rm = TRUE) < 0.5) CNV_BRK else scales::extended_breaks()(lim)   # CNV panel identified by its range
lab_fun <- function(b) {
  if (max(b, na.rm = TRUE) < 0.5)
    ifelse(b <= CUT, sprintf("%.2f", b), sprintf("%.1f", CUT + (b - CUT - GAP) / FSQ))
  else format(b, trim = TRUE)
}
ann <- data.frame(feature = factor("cnv_score", levels = FEAT), y = CUT + GAP / 2)

p <- ggplot(lg, aes(cl, val, fill = call_of_cl)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = .176, color = "grey30") +
  stat_summary(fun = median, geom = "point", size = .35, color = "grey15") +                  # median of each cluster
  scale_fill_manual(values = EPI_CALL_COL, name = "Majority call", drop = FALSE) +
  geom_text(data = ann, aes(x = .30, y = y), label = "≈", inherit.aes = FALSE, size = 6 / 2.845276, family = "Arial", colour = "grey25") +
  facet_wrap(~ feature, ncol = 1, scales = "free_y", strip.position = "left") +
  scale_y_continuous(breaks = brk_fun, labels = lab_fun, expand = expansion(mult = c(0.02, 0.06))) +
  coord_cartesian(clip = "off") +
  labs(x = "Seurat cluster", y = NULL, title = NULL) +
  theme_classic(base_size = 11) +
  theme(text = element_text(family = "Arial"), plot.background = element_blank(), panel.background = element_blank(),
        legend.background = element_blank(),
        strip.text.y.left = element_text(face = "bold.italic", size = 7, angle = 90, color = "black"),
        strip.background  = element_blank(),
        strip.placement   = "outside",
        axis.text.x  = element_text(size = 6, angle = 90, hjust = 1, vjust = .5, color = "black"),
        axis.text.y  = element_text(size = 6, color = "black"),
        axis.title.x = element_text(size = 7, color = "black", margin = margin(t = 4)),
        axis.line    = element_line(color = "grey30", linewidth = .176),
        axis.ticks   = element_line(color = "grey30", linewidth = .176),
        panel.spacing.y = unit(1, "mm"),
        legend.position = "none",
        plot.margin  = margin(1, 1, 1, 1))
savep(p, "FigS2C_violin", 78, 86)
