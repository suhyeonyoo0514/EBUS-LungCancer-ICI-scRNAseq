# =============================================================================
# 01 figures. Total immune cells: Figure 2A, 2B and Figure S4A-C
#
# Input : TOTAL_RDS (total_immune.rds, 02_immune_clustering_lv2.R section 4: integrated.umap, seurat_clusters = resolution 1.2,
#           imm_anno_lv1), CELLS (total_immune_cells_lv1_lv2.txt.gz, 02 section 4),
#         DEG_CSV (cluster DEGs at resolution 1.2, 01_immune_clustering_lv1.R),
#         SAMPLE_TABLE (one row per sample, all samples: orig.ident, Analysis_status = Core / Add, Tissue_origin, Histology,
#           DCB = DCB / NDB, missing = NA)
# Steps : 1. Figure 2A: UMAP of all immune cells coloured by lv1 subset
#         2. Figure 2B: lv1 marker genes (FindAllMarkers on the 17 lv1 subsets; low-quality, mitochondrial-high and ambiguous
#            cells excluded; top 3 genes per subset by log2FC, non-canonical genes excluded, each gene used once)
#            -> dot plot with a subset dendrogram (correlation of z-scores, Ward.D2) and the subset colour key
#         3. Figure S4A: UMAP coloured by resolution 1.2 cluster
#         4. Figure S4B: top 5 DEGs per cluster (padj < 0.05, by log2FC, each gene used once), all cells, scaled expression;
#            genes grouped by the lineage of the majority lv1 subset of their cluster
#         5. Figure S4C: per-sample lv1 composition (17 subsets), immune cell counts and sample annotations
# Output: Fig2A / Fig2B / FigS4A / FigS4B / FigS4C .png / .pdf, lv1_FindAllMarkers.csv, lv1_marker_features.csv
# Tools : Seurat 5, dplyr, ggplot2, ggrepel, patchwork, ggnewscale, ggdendro, dendextend, ComplexHeatmap, circlize, ragg
# =============================================================================
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggnewscale)
library(ComplexHeatmap)
library(circlize)
library(grid)
source("../00_common/color.R")
source("../00_common/plot_umap_from_table.R")      # DimPlot2_txt
source("../00_common/plot_dotplot_from_table.R")   # dotplot_stats, dotplot_dendro, DotPlot2_txt

TOTAL_RDS    <- "total_immune.rds"
CELLS        <- "total_immune_cells_lv1_lv2.txt.gz"
DEG_CSV      <- file.path("parameter_search_total_immune", "HVG2500_PC19_res1.2", "DEG_clusters_HVG2500_res1.2.csv")
SAMPLE_TABLE <- "sample_table.csv"

Mac <- paste0("M", intToUtf8(966))   # "Mφ"
LV_ORDER <- c("CD4+Tm", "Tn", "Treg", "CD8+Tem/Trm", "CD8+Temra", "CD8+T_CXCL13", "Tprof",
              "NK_CD16", "NK_NCAM1", "Bn", "Bm", "GC", "Plasma", "monocyte", Mac, "RTM", "DC")   # 17 lv1 subsets
CONTAM <- c("lowQ_T", "MT_high", "AMB")              # low quality, mitochondrial-high, ambiguous

tot <- readRDS(TOTAL_RDS)
DefaultAssay(tot) <- "RNA"
cl <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE, check.names = FALSE)
um <- Embeddings(tot, "integrated.umap")[, 1:2]

## ---- 1. Figure 2A: total immune UMAP by lv1 subset ----------------------------------------------------
## display labels of the final figure: only the low-quality / ambiguous groups are labelled on the UMAP (the lv1 subsets
## are identified by the colour key of Figure 2B), plus one label per lineage
LAB_FIG2A         <- c(lowQ_T = "LowQ_T", AMB = "AMB")
LAB_FIG2A_LINEAGE <- c(`NK/T` = "T / NK", `B/plasma` = "B / Plasma", Myeloid = "Myeloid")
d <- data.frame(cell = colnames(tot), UMAP1 = um[, 1], UMAP2 = um[, 2],
                celltype = factor(as.character(tot$imm_anno_lv1), levels = names(IMM_LV1_COL)),
                lineage = as.character(tot$cell_lineage))
p <- DimPlot2_txt(d, group.by = "celltype", dims = c("UMAP1", "UMAP2"), cols = IMM_LV1_COL,
                  label = FALSE, repel = TRUE, label.size = 4.6,
                  label.box.padding = 0.75, label.force = 14,
                  pt.size = 0.65, alpha = 0.9,
                  axis_labels = c("UMAP_1", "UMAP_2"), arrows = TRUE,
                  text_size = 12, legend.text.size = 11.5,
                  key.size = 0.62, legend.point.size = 4.2,
                  legend.title = "Cell type",
                  title = sprintf("Total immune: %s cells", format(nrow(d), big.mark = ","))) +
  theme(legend.position = "none")                   # subsets are identified by the Figure 2B colour key
ctr <- do.call(rbind, lapply(names(LAB_FIG2A), function(g) {                 # group labels at the group medians (as DimPlot2_txt)
  s <- d[d$celltype %in% g, ]; data.frame(x = median(s$UMAP1), y = median(s$UMAP2), lab = LAB_FIG2A[[g]]) }))
lin <- do.call(rbind, lapply(names(LAB_FIG2A_LINEAGE), function(g) {         # lineage labels above each lineage
  s <- d[d$lineage %in% g, ]; data.frame(x = median(s$UMAP1), y = max(s$UMAP2), lab = LAB_FIG2A_LINEAGE[[g]]) }))
p <- p +
  ggrepel::geom_text_repel(data = ctr, aes(x, y, label = lab), inherit.aes = FALSE, size = 4.6, fontface = "bold",
                           bg.color = "white", bg.r = 0.15, box.padding = 0.75, point.padding = 0.2, force = 14,
                           force_pull = 0.3, max.iter = 20000, min.segment.length = 0.3, segment.color = "grey40",
                           segment.size = 0.3, max.overlaps = Inf, seed = 42) +
  geom_text(data = lin, aes(x, y, label = lab), inherit.aes = FALSE, size = 4.6, vjust = -0.6)
ggsave("Fig2A_total_immune_UMAP.png", p, width = 6.6, height = 6.2, dpi = 600, bg = "white", device = ragg::agg_png)
ggsave("Fig2A_total_immune_UMAP.pdf", p, width = 6.6, height = 6.2, bg = "white", device = cairo_pdf)

## ---- 2. Figure 2B: lv1 marker dot plot ---------------------------------------------------------------
## 2a. lv1 markers: top 3 per subset by log2FC (subsets in LV_ORDER, a gene chosen once)
sub <- subset(tot, subset = imm_anno_lv1 %in% LV_ORDER)
sub$imm_anno_lv1 <- factor(as.character(sub$imm_anno_lv1), levels = LV_ORDER)
Idents(sub) <- "imm_anno_lv1"
mk <- FindAllMarkers(sub, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, test.use = "wilcox")
write.csv(mk, "lv1_FindAllMarkers.csv", row.names = FALSE)
rm(sub); gc()
EXCL <- "^ENSG[0-9]|^LINC[0-9]|-AS[0-9]*$|^A[CLP][0-9]{5,}|^IG[HKL]V|^IGHGP$|^MIR[0-9]"   # lncRNA, unannotated, antisense, Ig variable genes
sig <- mk %>% filter(p_val_adj < 0.05, avg_log2FC > 0, !grepl(EXCL, gene))
chosen <- character(0); feat_ct <- list()
for (ct in LV_ORDER) {
  g <- sig %>% filter(cluster == ct) %>% arrange(desc(avg_log2FC)) %>% pull(gene)
  take <- head(setdiff(g, chosen), 3); feat_ct[[ct]] <- take; chosen <- c(chosen, take)
}
fdf <- data.frame(gene = unlist(feat_ct[LV_ORDER], use.names = FALSE), celltype = rep(names(feat_ct), lengths(feat_ct)))
write.csv(fdf, "lv1_marker_features.csv", row.names = FALSE)   # 51 genes

## 2b. cell table: expression (log-normalized, 3 decimals) + subset
ex <- round(as.matrix(GetAssayData(tot, assay = "RNA", layer = "data")[fdf$gene, , drop = FALSE]), 3)
cells <- data.frame(cell = colnames(tot), orig.ident = tot$orig.ident, imm_anno_lv1 = as.character(tot$imm_anno_lv1),
                    t(ex), check.names = FALSE)
cells <- cells[!cells$imm_anno_lv1 %in% CONTAM, ]
rm(ex); gc()

## 2c. dendrogram of the subsets. The original dendrogram order of Figure 2B was obtained in the Windows locale
##     "English_United States.utf8" (the order of the groups entering hclust depends on the locale; see REVIEW).
##     On Linux / macOS use the corresponding UTF-8 English locale (e.g. "en_US.UTF-8").
invisible(Sys.setlocale("LC_ALL", "English_United States.utf8"))
st <- dotplot_stats(cells, group.by = "imm_anno_lv1", features = fdf$gene)
PRIORITY <- c("CD8+T_CXCL13", "CD8+Tem/Trm", "Tprof", "CD8+Temra", "NK_CD16", "NK_NCAM1",
              "Treg", "CD4+Tm", "Tn", "Bn", "GC", "Bm", "Plasma", Mac, "RTM", "DC", "monocyte")   # wanted row order (branch rotation only)
FAM <- setNames(c(rep("T/NK", 9), rep("B", 4), rep("Myeloid", 4)), PRIORITY)
dg <- dotplot_dendro(st, value = "zscore", dist = "correlation", method = "ward.D2",
                     priority = PRIORITY, family = FAM, family_colors = LV1_FAMILY_COL,
                     linewidth = 0.9, horizontal = TRUE)
dg$plot <- dg$plot + scale_x_continuous(expand = expansion(mult = c(0.02, 0.06)))
CT <- dg$order                                       # rows, top to bottom
gene_ord <- unlist(lapply(CT, function(ct) fdf$gene[fdf$celltype == ct]), use.names = FALSE)
gene_ord <- unique(c(gene_ord, setdiff(fdf$gene, gene_ord)))

## 2d. dot plot (x = gene, y = subset) and subset colour key (no tissue / histology composition bars in the final figure)
LAB_FIG2B_LEGEND <- c(size = "pct", fill = "z-score")   # legend titles of the final figure
p_dot <-DotPlot2_txt(st, gene_levels = gene_ord, group_levels = CT, flip = TRUE,
                      color_scheme = "BuRd", show_grid = FALSE, border = FALSE,
                      dot.range = c(0.5, 5.4), angle = 90, hjust = 1, vjust = 0.5,
                      legend_position = "right") +
  scale_size_continuous(range = c(0.5, 5.4), labels = function(x) 100 * x) +   # legend labels as in the final figure (0, 25, 50, 75)
  labs(size = LAB_FIG2B_LEGEND[["size"]], fill = LAB_FIG2B_LEGEND[["fill"]]) +
  theme(axis.text.x = element_text(size = 9, face = "italic", color = "black"),
        axis.text.y = element_text(size = 11, color = "black"),
        panel.border = element_rect(linewidth = 0.5, color = "grey30", fill = NA),
        legend.title = element_text(size = 10.5, face = "bold"),
        legend.text  = element_text(size = 9.5),
        legend.key.size = unit(0.52, "cm"),
        plot.margin = margin(5.5, 2, 5.5, 0))
key <- data.frame(celltype = factor(CT, levels = rev(CT)))
p_key <- ggplot(key, aes(x = 1, y = celltype, color = celltype)) +
  geom_point(size = 5.0) +
  scale_color_manual(values = IMM_LV1_COL[LV_ORDER], guide = "none") +   # same colours as Figure 2A
  scale_y_discrete(expand = expansion(add = 0.5)) +
  theme_void() + theme(plot.margin = margin(5.5, 0, 5.5, 0))

p <- dg$plot + p_key + p_dot +
  plot_layout(nrow = 1, widths = c(0.10, 0.018, 1), guides = "collect") &   # all legends on the right
  theme(legend.position = "right")
## width 13.0 in of the original output minus the two composition bars (same dot plot width)
ggsave("Fig2B_lv1_marker_dotplot.png", p, width = 11.4, height = 5.6, dpi = 600, bg = "white")
ggsave("Fig2B_lv1_marker_dotplot.pdf", p, width = 11.4, height = 5.6, bg = "white")
rm(cells, st); gc()

## ---- 3. Figure S4A: UMAP by cluster (resolution 1.2) -----------------------------------------------------
d <- data.frame(cell = colnames(tot), UMAP1 = um[, 1], UMAP2 = um[, 2],
                seurat_clusters = as.integer(as.character(tot$seurat_clusters)))
cl_ids <- sort(unique(d$seurat_clusters))
d$cluster <- factor(as.character(d$seurat_clusters), levels = as.character(cl_ids))
pal <- setNames(scales::hue_pal()(length(cl_ids)), as.character(cl_ids))   # Seurat default colours
p <- DimPlot2_txt(d, group.by = "cluster", dims = c("UMAP1", "UMAP2"), cols = pal,
                  label = TRUE, repel = FALSE, label.size = 5.0,
                  pt.size = 0.65, alpha = 0.9,
                  axis_labels = c("UMAP_1", "UMAP_2"), arrows = TRUE,
                  text_size = 12,
                  title = sprintf("Total immune: %s cells; %d clusters", format(nrow(d), big.mark = ","), length(cl_ids))) +
  theme(legend.position = "none")                   # cluster numbers on the plot
ggsave("FigS4A_cluster_UMAP.png", p, width = 6.6, height = 6.2, dpi = 600, bg = "white", device = ragg::agg_png)
ggsave("FigS4A_cluster_UMAP.pdf", p, width = 6.6, height = 6.2, bg = "white", device = cairo_pdf)

## ---- 4. Figure S4B: top 5 DEGs per cluster, all cells --------------------------------------------------------
ALL_CT  <- c(LV_ORDER, CONTAM)
lin_map <- setNames(c(rep("T/NK", 9), rep("B", 4), rep("Myeloid", 4), rep("Contam", 3)), ALL_CT)
LIN_LEVELS <- c("T/NK", "B", "Myeloid", "Contam")
lab <- as.character(tot$imm_anno_lv1)
clv <- as.character(tot$seurat_clusters)

## majority lv1 subset of each cluster; clusters ordered by lineage -> subset -> cluster number
cl2ct <- tapply(lab, clv, function(x) names(sort(table(x), decreasing = TRUE))[1])
stopifnot(all(cl2ct %in% ALL_CT))
keep_cl <- names(cl2ct)
cl_ord <- keep_cl[order(factor(lin_map[cl2ct[keep_cl]], levels = LIN_LEVELS),
                        factor(cl2ct[keep_cl], levels = ALL_CT),
                        as.integer(keep_cl))]

## top 5 DEGs per cluster (padj < 0.05, by avg_log2FC); a gene is used for its first cluster only
deg <- read.csv(DEG_CSV, stringsAsFactors = FALSE)
deg <- deg[deg$p_val_adj < 0.05 & deg$avg_log2FC > 0, ]
deg$cluster <- as.character(deg$cluster)
gsel <- character(0); gclu <- character(0)
for (k in cl_ord) {
  g <- deg$gene[deg$cluster == k][order(-deg$avg_log2FC[deg$cluster == k])]
  g <- setdiff(g, gsel)
  g <- head(g[g %in% rownames(tot)], 5)
  gsel <- c(gsel, g); gclu <- c(gclu, rep(k, length(g)))
}

## scaled expression over all cells (no downsampling), clipped at +-2.5; cells ordered by cluster block
keep_cells <- colnames(tot)[clv %in% keep_cl]
mat <- as.matrix(GetAssayData(tot, assay = "RNA", layer = "data")[gsel, keep_cells, drop = FALSE])
mu <- rowMeans(mat); sdv <- apply(mat, 1, sd); sdv[sdv == 0] <- 1
z <- (mat - mu) / sdv; z[!is.finite(z)] <- 0; z <- round(pmax(pmin(z, 2.5), -2.5), 3)
rm(mat); gc()
cl_cell <- clv[match(keep_cells, colnames(tot))]
ordv <- order(factor(cl_cell, levels = cl_ord))
z <- z[, ordv, drop = FALSE]; cl_cell <- cl_cell[ordv]

gene_lin  <- factor(lin_map[cl2ct[gclu]], levels = LIN_LEVELS)
col_split <- factor(cl_cell, levels = cl_ord)

## cluster numbers: inside the colour block for clusters with >= 1,500 cells, above with a leader line for smaller clusters
r  <- rle(as.character(col_split)); cb <- cumsum(r$lengths); cs <- cb - r$lengths + 1
at <- round((cs + cb) / 2)
is_minor <- r$lengths < 1500
slice_title <- ifelse(is_minor, "", r$values)
col_fun <- colorRamp2(c(-2.5, 0, 2.5), CLUSTER_DEG_COL)
cl_all  <- sort(as.integer(names(cl2ct)))
clu_pal <- setNames(scales::hue_pal()(length(cl_all)), as.character(cl_all))   # same colours as Figure S4A
ha <- HeatmapAnnotation(
  num   = anno_mark(at = at[is_minor], labels = r$values[is_minor], which = "column", side = "top",
                    labels_gp = gpar(fontsize = 5.5), lines_gp = gpar(lwd = 0.4, col = "grey40"),
                    link_height = unit(4, "mm")),
  block = anno_block(gp = gpar(fill = unname(clu_pal[cl_ord]), col = NA),
                     labels = slice_title, labels_gp = gpar(fontsize = 5.5, col = "black"),
                     height = unit(3.5, "mm")),
  show_annotation_name = FALSE, gap = unit(0.5, "mm"))
ht <- Heatmap(
  z, name = "Scaled\nexpression", col = col_fun,
  row_split = gene_lin, column_split = col_split,
  cluster_rows = FALSE, cluster_columns = FALSE, cluster_column_slices = FALSE,
  show_column_names = FALSE, show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 4.0, fontface = "italic"), row_names_side = "left",
  row_title_gp = gpar(fontsize = 8, fontface = "bold"), row_title_rot = 90,
  column_title = NULL,
  column_gap = unit(0.2, "mm"), row_gap = unit(1.0, "mm"),
  border = FALSE, top_annotation = ha,
  use_raster = TRUE, raster_quality = 5,
  heatmap_legend_param = list(at = c(-4, -2, 0, 2, 4),     # ticks of the placed figure (ComplexHeatmap 2.22 default for these breaks)
                              title_gp = gpar(fontsize = 7, fontface = "bold"),
                              labels_gp = gpar(fontsize = 6),
                              legend_height = unit(2.0, "cm")))
png("FigS4B_cluster_DEG_heatmap.png", width = 7.7, height = 8.0, units = "in", res = 600, bg = "white")
draw(ht, heatmap_legend_side = "right")   # the cluster colour legend of the original was removed in the final figure
invisible(dev.off())
cairo_pdf("FigS4B_cluster_DEG_heatmap.pdf", width = 7.7, height = 8.0, bg = "white")
draw(ht, heatmap_legend_side = "right")   # the cluster colour legend of the original was removed in the final figure
invisible(dev.off())
rm(z); gc()

## ---- 5. Figure S4C: per-sample composition -----------------------------------------------------------------
sub_lv  <- c("CD8+T_CXCL13", setdiff(LV_ORDER, "CD8+T_CXCL13"))   # stacking order: CD8+T_CXCL13 at the bottom
sub_pal <- IMM_LV1_COL[sub_lv]
dcb_pal <- c(DCB_COL, DCB_NA_COL)

mc <- read.delim(CELLS, check.names = FALSE)
d <- mc[!mc$imm_anno_lv1 %in% CONTAM, ]             # 17 subsets
d$ct <- factor(d$imm_anno_lv1, levels = sub_lv)
cnt <- as.data.frame.matrix(table(d$orig.ident, d$ct))                    # sample x subset
anno <- cl[cl$orig.ident %in% d$orig.ident, c("orig.ident", "Analysis_status", "Tissue_origin", "Histology", "DCB")]
rownames(anno) <- anno$orig.ident
anno$total <- rowSums(cnt[anno$orig.ident, , drop = FALSE])

## sample order: Core -> Add | NSCLC -> SCLC -> other | DCB -> NDB -> NA | CD8+T_CXCL13 fraction (high -> low)
anno$hist_grp  <- ifelse(anno$Histology %in% c("LUAD", "LUSC"), "NSCLC", ifelse(anno$Histology == "SCLC", "SCLC", "other"))
anno$core_rank <- match(anno$Analysis_status, c("Core", "Add"))
anno$hist_rank <- match(anno$hist_grp, c("NSCLC", "SCLC", "other"))
anno$dcb_rank  <- match(anno$DCB, c("DCB", "NDB")); anno$dcb_rank[is.na(anno$dcb_rank)] <- 3
anno$tptr_prop <- cnt[anno$orig.ident, "CD8+T_CXCL13"] / anno$total
ord <- anno$orig.ident[order(anno$core_rank, anno$hist_rank, anno$dcb_rank, -anno$tptr_prop)]

anno$sample <- factor(anno$orig.ident, levels = ord)
anno$DCBc   <- ifelse(is.na(anno$DCB) | anno$DCB == "NA", "NA", anno$DCB)
anno$DCBc            <- factor(anno$DCBc, levels = c("DCB", "NDB", "NA"))     # legend order
anno$Tissue_origin   <- factor(anno$Tissue_origin, levels = names(TISSUE_COL))
anno$Histology       <- factor(anno$Histology, levels = names(HISTOLOGY_COL))
anno$Analysis_status <- factor(anno$Analysis_status, levels = names(CORE_STATUS_COL))
long <- as.data.frame(as.table(as.matrix(cnt))); colnames(long) <- c("sample", "celltype", "count")
long$sample   <- factor(long$sample, levels = ord)
long$celltype <- factor(as.character(long$celltype), levels = sub_lv)
blankx <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank())

## (1) sample annotations (legend order = row order)
pA <- ggplot(anno) +
  geom_tile(aes(sample, 4, fill = Analysis_status), color = "white", linewidth = 0.15) +
    scale_fill_manual(values = CORE_STATUS_COL, name = "Core status", guide = guide_legend(order = 1)) + new_scale_fill() +
  geom_tile(aes(sample, 3, fill = Tissue_origin), color = "white", linewidth = 0.15) +
    scale_fill_manual(values = TISSUE_COL, name = "Tissue", guide = guide_legend(order = 2)) + new_scale_fill() +
  geom_tile(aes(sample, 2, fill = Histology), color = "white", linewidth = 0.15) +
    scale_fill_manual(values = HISTOLOGY_COL, name = "Histology", guide = guide_legend(order = 3)) + new_scale_fill() +
  geom_tile(aes(sample, 1, fill = DCBc), color = "white", linewidth = 0.15) +
    scale_fill_manual(values = dcb_pal, name = "DCB", guide = guide_legend(order = 4)) +
  scale_y_continuous(breaks = 1:4, labels = c("DCB", "Histology", "Tissue", "Core"), expand = c(0, 0)) +
  scale_x_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) + theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(), axis.text.y = element_text(size = 11, color = "black"), legend.position = "right",
        legend.key.size = unit(0.42, "cm"), legend.text = element_text(size = 10), legend.title = element_text(size = 11, face = "bold")) +
  blankx

## (2) immune cell counts
pC <- ggplot(anno, aes(sample, total)) + geom_col(fill = "grey45", width = 0.82) +
  scale_x_discrete(expand = c(0, 0)) + scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "immune cells") + theme_classic(base_size = 12) +
  theme(axis.text.y = element_text(size = 10, color = "black"), axis.title.y = element_text(size = 12),
        axis.line = element_line(color = "grey40", linewidth = 0.3), axis.ticks = element_line(color = "grey40", linewidth = 0.3)) +
  blankx

## (3) stacked proportions
pP <- ggplot(long, aes(sample, count, fill = celltype)) +
  geom_col(position = position_fill(reverse = TRUE), width = 0.82) +
  scale_fill_manual(values = sub_pal, name = "Immune celltype", guide = guide_legend(reverse = TRUE, order = 5)) +
  scale_x_discrete(expand = c(0, 0)) + scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "proportion of immune") + theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7.5, color = "black"),
        axis.text.y = element_text(size = 10, color = "black"), axis.title.y = element_text(size = 12),
        axis.line = element_line(color = "grey40", linewidth = 0.3), axis.ticks = element_line(color = "grey40", linewidth = 0.3),
        legend.position = "right", legend.key.size = unit(0.42, "cm"), legend.text = element_text(size = 9.5),
        legend.title = element_text(size = 11, face = "bold"))

g <- pA / pC / pP + plot_layout(heights = c(0.8, 1.05, 4.15), guides = "collect")   # legends collected in one column; no title (final figure)
ggsave("FigS4C_persample_composition.png", g, width = 12.5, height = 9.2, dpi = 600, bg = "white")
ggsave("FigS4C_persample_composition.pdf", g, width = 12.5, height = 9.2, bg = "white")
