# =============================================================================
# 02 figures. Myeloid subtypes: Figure S6A, S6B
#
# Input : MYELOID_RDS (myeloid_subclusters.rds, 02_immune_clustering_lv2.R section 3: integrated.umap, imm_anno_lv2),
#         SAMPLE_TABLE (one row per sample: orig.ident, Tissue_origin)
# Steps : 1. Figure S6A: UMAP of the myeloid cells coloured by subtype (imm_anno_lv2)
#         2. Figure S6B: subtype DEGs (FindAllMarkers on the 12 subtypes, Wilcoxon, only.pos, min.pct 0.1, log2FC >= 0.25)
#            -> markers: per subtype the top 15 genes by log2FC (padj < 0.05; AMB, unannotated, lncRNA, antisense, microRNA
#               and pseudogenes excluded), of which the 5 with the highest pct.1 - pct.2; the gene in the subtype name is
#               always included; each gene used once
#            -> dot plot (AMB excluded) with a subtype dendrogram (correlation of z-scores, Ward.D2) and tissue composition bar
# Output: FigS6A / FigS6B .png / .pdf, myeloid_lv2_DEG.csv, myeloid_marker_candidates.csv, myeloid_marker_features.csv
# Tools : Seurat 5, dplyr, ggplot2, ggrepel, patchwork, ggdendro, dendextend, ragg
# =============================================================================
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
source("../00_common/color.R")
source("../00_common/plot_umap_from_table.R")      # DimPlot2_txt
source("../00_common/plot_dotplot_from_table.R")   # dotplot_stats, dotplot_dendro, DotPlot2_txt

MYELOID_RDS  <- "myeloid_subclusters.rds"
SAMPLE_TABLE <- "sample_table.csv"

M <- function(x) paste0("M", intToUtf8(966), "_", x)   # "Mφ_<x>"
FINAL_ORDER  <- names(MYELOID_SUBTYPE_COL)              # Monocyte, Mφ_trans, Mφ_FOLR2, Mφ_SPP1, Mφ_CXCL10, Alveolar_FABP4,
                                                        # Macprof_MKI67, cDC1, cDC2, DC_LAMP3, lowQ_Mac, AMB
FINAL_CONTAM <- "AMB"                                   # ambiguous; excluded from the dot plot
FINAL_FAM <- setNames(rep("Mono/Mac", length(FINAL_ORDER)), FINAL_ORDER)   # dendrogram branch colours
FINAL_FAM[c("cDC1", "cDC2", "DC_LAMP3")] <- "DC"
FINAL_FAM[c("lowQ_Mac", "AMB")] <- "Other"

o <- readRDS(MYELOID_RDS)
DefaultAssay(o) <- "RNA"
o$final <- as.character(o$imm_anno_lv2)
stopifnot(!any(is.na(o$final)), all(o$final %in% FINAL_ORDER))
cl <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE, check.names = FALSE)

## ---- 1. Figure S6A: myeloid UMAP ---------------------------------------------------------------------------
LAB_FIGS6A <- c(Macprof_MKI67 = "Mac_MKI67")                         # display label of the final figure (UMAP only)
relab_s6a <- function(x) ifelse(x %in% names(LAB_FIGS6A), LAB_FIGS6A[x], x)
COL_S6A <- setNames(MYELOID_SUBTYPE_COL, relab_s6a(names(MYELOID_SUBTYPE_COL)))
em <- Embeddings(o, "integrated.umap")[, 1:2]
d <- data.frame(cell = colnames(o), UMAP1 = em[, 1], UMAP2 = em[, 2], celltype = factor(relab_s6a(o$final), levels = names(COL_S6A)))
p <- DimPlot2_txt(d, group.by = "celltype", dims = c("UMAP1", "UMAP2"), cols = COL_S6A,
                  label = TRUE, repel = TRUE, label.size = 3.8,
                  label.box.padding = 0.75, label.force = 14,
                  pt.size = 0.9, alpha = 0.9,
                  axis_labels = c("UMAP_1", "UMAP_2"), arrows = TRUE,
                  text_size = 12, legend.text.size = 11,
                  key.size = 0.58, legend.point.size = 4.0,
                  legend.title = "Cell type",
                  title = sprintf("%s myeloid cells", format(nrow(d), big.mark = ","))) +
  theme(legend.position = "none")                   # subtypes are labelled on the plot
ggsave("FigS6A_myeloid_UMAP.png", p, width = 6.6, height = 6.2, dpi = 600, bg = "white", device = ragg::agg_png)
ggsave("FigS6A_myeloid_UMAP.pdf", p, width = 6.6, height = 6.2, bg = "white", device = cairo_pdf)

## ---- 2. Figure S6B: marker dot plot ------------------------------------------------------------------------
## 2a. subtype DEGs
set.seed(1)
Idents(o) <- factor(o$final, levels = FINAL_ORDER)
mk <- FindAllMarkers(o, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25, test.use = "wilcox", verbose = FALSE)
write.csv(mk, "myeloid_lv2_DEG.csv", row.names = FALSE)

## 2b. markers: top 15 by log2FC -> 5 most specific (pct.1 - pct.2); the gene in the subtype name always included
UNI <- unique(mk$gene)
is_pseudo <- function(g) {                           # pseudogene = <gene in the DEG table>P<number>
  m <- regmatches(g, regexec("^(.+)P[0-9]+$", g))
  vapply(seq_along(g), function(i) length(m[[i]]) == 2 && m[[i]][2] %in% UNI, logical(1))
}
noise <- function(g) grepl("^ENSG|^LINC|-AS[0-9]?$|^MIR", g) | is_pseudo(g)
NAMESAKE <- setNames(c("FABP4", "SPP1", "LAMP3", "CXCL10", "FOLR2", "MKI67"),
                     c("Alveolar_FABP4", M("SPP1"), "DC_LAMP3", M("CXCL10"), M("FOLR2"), "Macprof_MKI67"))
cand <- mk %>% filter(p_val_adj < 0.05, !cluster %in% FINAL_CONTAM, !noise(gene)) %>%
  group_by(cluster) %>% slice_max(avg_log2FC, n = 15, with_ties = FALSE) %>% ungroup() %>%
  mutate(spec = pct.1 - pct.2)
force <- mk %>% filter(p_val_adj < 0.05) %>%
  inner_join(data.frame(cluster = names(NAMESAKE), gene = unname(NAMESAKE)), by = c("cluster", "gene")) %>%
  mutate(spec = pct.1 - pct.2, forced = TRUE)
fdf <- bind_rows(force, cand %>% mutate(forced = FALSE)) %>%
  distinct(cluster, gene, .keep_all = TRUE) %>%
  group_by(cluster) %>% arrange(desc(forced), desc(spec), .by_group = TRUE) %>%
  slice_head(n = 5) %>% ungroup() %>%
  transmute(celltype = as.character(cluster), gene, avg_log2FC, spec, forced)
fdf <- fdf[!duplicated(fdf$gene), ]
write.csv(cand, "myeloid_marker_candidates.csv", row.names = FALSE)
write.csv(fdf[, c("celltype", "gene")], "myeloid_marker_features.csv", row.names = FALSE)

## 2c. cell table: expression of the marker genes + subtype (AMB excluded); tissue of the sample
g <- intersect(fdf$gene, rownames(o))
cells <- data.frame(cell = colnames(o), celltype = o$final,
                    as.matrix(t(GetAssayData(o, assay = "RNA", layer = "data")[g, , drop = FALSE])), check.names = FALSE)
meta  <- data.frame(celltype = o$final, Tissue_origin = cl$Tissue_origin[match(o$orig.ident, cl$orig.ident)])
cells <- cells[!cells$celltype %in% FINAL_CONTAM, ]
meta  <- meta[!meta$celltype %in% FINAL_CONTAM, ]

## 2d. dendrogram (AMB excluded), dot plot, subtype colour key, tissue bar
st <- dotplot_stats(cells, group.by = "celltype", features = fdf$gene)
CLUST <- setdiff(FINAL_ORDER, FINAL_CONTAM)
dg <- dotplot_dendro(st, value = "zscore", dist = "correlation", method = "ward.D2",
                     groups = CLUST, priority = CLUST, family = FINAL_FAM[CLUST],
                     family_colors = MYELOID_FAMILY_COL, linewidth = 0.9, horizontal = TRUE)
CT <- dg$order                                       # rows, top to bottom
gene_ord <- unlist(lapply(CT, function(ct) fdf$gene[fdf$celltype == ct]), use.names = FALSE)
gene_ord <- unique(c(gene_ord, setdiff(fdf$gene, gene_ord)))

p_dot <- DotPlot2_txt(st, gene_levels = gene_ord, group_levels = CT, flip = TRUE,
                      color_scheme = "BuRd", show_grid = FALSE, border = FALSE,
                      dot.range = c(0.5, 5.4), angle = 90, hjust = 1, vjust = 0.5,
                      legend_position = "right") +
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
  scale_color_manual(values = MYELOID_SUBTYPE_COL, guide = "none") +   # same colours as Figure S6A
  scale_y_discrete(expand = expansion(add = 0.5)) +
  theme_void() + theme(plot.margin = margin(5.5, 0, 5.5, 0))

lv <- intersect(names(TISSUE_COL), unique(as.character(meta$Tissue_origin)))
tb <- as.data.frame(table(celltype = meta$celltype, grp = meta$Tissue_origin), stringsAsFactors = FALSE)
tb <- tb[tb$celltype %in% CT & tb$grp %in% lv, ]
tb$celltype <- factor(tb$celltype, levels = rev(CT))
tb$grp <- factor(tb$grp, levels = lv)
p_tis <- ggplot(tb, aes(celltype, Freq, fill = grp)) +
  geom_col(position = "fill", width = 0.8) +
  scale_fill_manual(values = TISSUE_COL[lv], name = "Tissue origin", drop = FALSE) +
  scale_x_discrete(expand = expansion(add = 0.5)) +
  scale_y_continuous(expand = c(0, 0), breaks = c(0, 0.5, 1), labels = c("0", "", "1")) +
  coord_flip() + labs(x = NULL, y = NULL) +
  theme_bw() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.x = element_text(size = 8, color = "black"),
        panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 0.5, color = "grey30", fill = NA),
        legend.title = element_text(size = 10.5, face = "bold"),
        legend.text  = element_text(size = 9.5),
        legend.key.size = unit(0.42, "cm"),
        plot.margin = margin(5.5, 7, 5.5, 7))      # bar title removed as in the final figure ("Tissue origin" = legend title)

p <- dg$plot + p_key + p_dot + p_tis +
  plot_layout(nrow = 1, widths = c(0.10, 0.018, 1, 0.11), guides = "collect") &
  theme(legend.position = "right")
ggsave("FigS6B_myeloid_marker_dotplot.png", p, width = 12.0, height = 5.2, dpi = 600, bg = "white")
ggsave("FigS6B_myeloid_marker_dotplot.pdf", p, width = 12.0, height = 5.2, bg = "white")
