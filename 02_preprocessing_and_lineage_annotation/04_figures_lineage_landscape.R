# =============================================================================
# 04 figures. Cellular landscape: Figure 1B-E
#
# Input : LINEAGE_RDS (integrated_lineage.rds, 03_integration_clustering_lineage.R: integrated.umap, cell_lineage)
#         EPI_RDS (epithelial_classified.rds, 03_malignant_cells_and_metaprograms/02_cnv_score_and_malignant_classification.R:
#           subcluster = tumor / normal / AMB of the epithelial cells of tumour samples)
#         SAMPLE_TABLE (one row per sample: orig.ident, Analysis_status = Core / Add, Histology, Tissue_origin,
#           DCB = DCB / NDB (missing = NA), Platform = 3P / 5P, Treatment_status = pre / post, Stage,
#           Immunotherapy = regimen text of the clinical table, e.g. "Pembrolizumab+Pemetexed+Carboplatin")
# Steps : 0. epithelial cells split by the malignant call (Tumor / Normal epithelial; AMB call or no call = unassigned)
#         1. Figure 1B: UMAP of all cells coloured by lineage with the split epithelium (point layer rasterised)
#         2. Figure 1C: per-sample lineage composition of the Core and Add samples with 7 sample annotation rows.
#            Excluded cells: AMB and RBC lineages; oligodendrocytes except in the brain sample NS_32; epithelial cells
#            with an AMB call or without a call (removed from counts and denominators)
#         3. Figure 1D: tumour and immune (NK/T + myeloid + B/plasma + mast) % of all cells in NSCLC vs SCLC tumour specimens
#            (Core + Add; normal tissue and NUT excluded), two-sided Wilcoxon rank-sum test
#         4. Figure 1E: NK/T, B/plasma and myeloid % of immune cells (NK/T + myeloid + B/plasma + mast), DCB vs NDB within
#            histology (Core samples; point shape = metastatic LN or other site), two-sided Wilcoxon rank-sum test
# Output: Fig1B_lineage_UMAP.png / .pdf, Fig1C_lineage_composition.png / .pdf (+ Fig1C_lineage_proportion.csv,
#         Fig1C_sample_annotation.csv), Fig1D_tumor_immune_by_histology.png / .pdf (+ _stats.csv),
#         Fig1E_immune_lineage_DCB.png / .pdf (+ _table.csv, _stats.csv)
# Tools : Seurat 5, dplyr, tidyr, ggplot2, patchwork, ggnewscale, ggrepel, ggrastr, ragg
# =============================================================================
library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(ggnewscale)
library(ggrastr)
source("../00_common/color.R")
source("../00_common/plot_umap_from_table.R")   # DimPlot2_txt

LINEAGE_RDS  <- "integrated_lineage.rds"
EPI_RDS      <- "epithelial_classified.rds"
SAMPLE_TABLE <- "sample_table.csv"

## ---- 0. cell table: integrated UMAP, lineage, malignant call of epithelial cells -------------------------------------
obj <- readRDS(LINEAGE_RDS)
um  <- Embeddings(obj, "integrated.umap")[, 1:2]
cells <- data.frame(cell = colnames(obj), UMAP1 = um[, 1], UMAP2 = um[, 2], orig.ident = as.character(obj$orig.ident),
                    cell_lineage = as.character(obj$cell_lineage), stringsAsFactors = FALSE)
rm(obj, um); invisible(gc())
epi <- readRDS(EPI_RDS)
epi_call <- data.frame(cell = colnames(epi), subcluster = as.character(epi$subcluster), stringsAsFactors = FALSE)
rm(epi); invisible(gc())
cl <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE, check.names = FALSE)

## ---- 1. Figure 1B: lineage UMAP with the epithelium split by malignant call ------------------------------------------
UNASG <- "Epithelial (unassigned)"
LV    <- names(CELL_LINEAGE_CALL_COL)
d <- cells
call <- epi_call$subcluster[match(d$cell, epi_call$cell)]
ie <- d$cell_lineage == "Epithelial"
d$lin <- d$cell_lineage
d$lin[ie] <- ifelse(is.na(call[ie]) | call[ie] == "AMB", UNASG,
                    c(tumor = "Tumor", normal = "Normal epithelial")[call[ie]])
stopifnot(!anyNA(d$lin), all(d$lin %in% LV))
print(table(factor(d$lin, LV)))
d$lin <- factor(d$lin, levels = LV)
d <- d[order(-as.integer(table(d$lin)[as.character(d$lin)])), ]   # large groups first (DimPlot2_txt then shuffles the drawing order)

p <- DimPlot2_txt(d, group.by = "lin", dims = c("UMAP1", "UMAP2"),
                  cols = CELL_LINEAGE_CALL_COL, label = TRUE, repel = TRUE,
                  label.size = 4.2, label.box.padding = 0.6, label.force = 10,
                  pt.size = 0.55, alpha = 0.9,
                  axis_labels = c("UMAP_1", "UMAP_2"), arrows = TRUE,
                  text_size = 12.5,
                  title = sprintf("Cell lineage %s %s cells", intToUtf8(8212), format(nrow(d), big.mark = ","))) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", size = 16, hjust = 0))
# unassigned epithelial cells: grey, no label
for (i in seq_along(p$layers)) if ("lab" %in% names(p$layers[[i]]$data)) p$layers[[i]]$data <- p$layers[[i]]$data[p$layers[[i]]$data$lab != UNASG, ]
# cells as a raster layer (408 dpi at 6.6 in = 1,200 ppi at the 57 mm placed width); labels, title and axes stay vector
p$layers[[1]] <- rasterise(p$layers[[1]], dpi = 408)
ggsave("Fig1B_lineage_UMAP.png", p, width = 6.6, height = 6.2, dpi = 600, bg = "white", device = ragg::agg_png)
ggsave("Fig1B_lineage_UMAP.pdf", p, width = 6.6, height = 6.2, bg = "white", device = cairo_pdf)

## ---- 2. Figure 1C: per-sample lineage composition with sample annotations ---------------------------------------------
EXCL       <- c("AMB", "RBC")
OLIGO_KEEP <- "NS_32"                    # brain sample: oligodendrocytes are tissue cells (stray 1-2 cells elsewhere stay excluded)
NOCNV      <- "Epithelial (CNV not assessed)"
ST_LV      <- c("Core", "Add")
lin_order  <- c("Tumor", "Normal epithelial", "NK/T", "Myeloid", "B/plasma", "Stromal", "Mast", "Oligodendrocyte")
lin_cols   <- CELL_LINEAGE_CALL_COL[lin_order]
ANNO <- list(                            # order of the entries = legend order and sample sort order
  Histology = HISTOLOGY_COL[c("LUAD", "LUSC", "NUT", "SCLC")],
  Tissue    = c(TISSUE_COL, NECK_LN_COL)[c("Metastatic LN", "Metastatic Liver", "Tumor Lung", "Malignant PE", "Bronchus",
                                           "Normal LN", "Normal Lung", "Normal Brain", "Neck LN")],
  DCB       = DCB_COL,
  Platform  = PLATFORM_COL,
  "Treatment status" = TREATMENT_STATUS_COL,
  Stage     = STAGE_COL,
  "IO type" = IO_TYPE_COL)
LEGEND_TITLE <- c(Stage = "Stage at diagnosis")   # legend title shown in the figure (the annotation row label stays "Stage")

## 2a. sample annotations (Core + Add samples)
clin <- cl[cl$Analysis_status %in% ST_LV, ]
clin$status <- factor(clin$Analysis_status, levels = ST_LV)
print(table(clin$status))
clin$Tissue <- ifelse(clin$Tissue_origin == "Neck L/N", "Neck LN", clin$Tissue_origin)
clin$Stage[clin$Stage %in% "IVA"] <- "IV"
imm <- trimws(clin$Immunotherapy)
# IO type: "Adjuvant..." -> Adjuvant IO; regimen containing a chemotherapy drug -> IO + chemo; otherwise IO (incl. IO + IO)
clin$IO_type <- ifelse(is.na(imm), NA, ifelse(grepl("^Adjuvant", imm), "Adjuvant IO",
  ifelse(grepl("Pemetrexed|Pemetexed|Carboplatin|Cisplatin|Paclitaxel|Etoposide|Gemcitabine|Docetaxel|Nab", imm, ignore.case = TRUE), "IO + chemo", "IO")))
print(table(clin$IO_type, useNA = "always"))
for (a in c("Histology", "Tissue", "DCB", "Platform", "Stage")) {
  bad <- setdiff(na.omit(unique(clin[[a]])), names(ANNO[[a]])); if (length(bad)) stop(a, " unknown levels: ", paste(bad, collapse = ","))
}
stopifnot(all(na.omit(clin$Treatment_status) %in% names(ANNO[["Treatment status"]])))

## 2b. cells: exclusions, epithelium split by malignant call
md <- cells
stopifnot(setequal(unique(md$orig.ident), clin$orig.ident))   # every Core / Add sample has cells, every cell has a sample row
print(table(md$orig.ident[md$cell_lineage == "Oligodendrocyte"]))
md <- md[!md$cell_lineage %in% EXCL & !(md$cell_lineage == "Oligodendrocyte" & !md$orig.ident %in% OLIGO_KEEP), ]
call <- epi_call$subcluster[match(md$cell, epi_call$cell)]
ie <- md$cell_lineage == "Epithelial"
md$cell_lineage[ie] <- ifelse(is.na(call[ie]), NOCNV,
                              c(tumor = "Tumor", normal = "Normal epithelial", AMB = "Epithelial (ambiguous)")[call[ie]])
stopifnot(!anyNA(md$cell_lineage))
print(table(md$orig.ident[md$cell_lineage == NOCNV]))           # epithelial cells without a call (normal-tissue samples)
md <- md[!md$cell_lineage %in% c("Epithelial (ambiguous)", NOCNV), ]
print(table(md$cell_lineage))

prop <- md %>% count(orig.ident, cell_lineage, name = "n") %>% group_by(orig.ident) %>%
  mutate(total = sum(n), prop = 100 * n / total) %>% ungroup() %>% as.data.frame()
prop$status <- clin$status[match(prop$orig.ident, clin$orig.ident)]

## 2c. sample order: status -> NS_32 (Normal Brain, post-treatment) last within Add -> histology -> response -> tissue
##     -> tumour % (descending) -> sample name
tum <- prop %>% filter(cell_lineage == "Tumor") %>% select(orig.ident, tum = prop)
clin <- clin %>% left_join(tum, by = "orig.ident") %>% mutate(Tumor_pct = replace_na(tum, 0)) %>% select(-tum)
ord <- order(clin$status, clin$orig.ident == "NS_32", factor(clin$Histology, levels = names(ANNO$Histology)), factor(clin$DCB, levels = c("DCB", "NDB")),
             factor(clin$Tissue, levels = names(ANNO$Tissue)), -clin$Tumor_pct, clin$orig.ident, na.last = TRUE)
clin <- clin[ord, ]; clin$plot_order <- seq_len(nrow(clin))
lv <- clin$orig.ident
prop <- prop %>% mutate(status = factor(status, levels = ST_LV), orig.ident = factor(orig.ident, levels = lv),
                        cell_lineage = factor(cell_lineage, levels = rev(lin_order))) %>% arrange(orig.ident, cell_lineage)
write.csv(prop[, c("status", "orig.ident", "cell_lineage", "n", "total", "prop")], "Fig1C_lineage_proportion.csv", row.names = FALSE)
clin_out <- data.frame(orig.ident = clin$orig.ident, status = clin$status, Histology = clin$Histology, Tissue = clin$Tissue,
                       DCB = clin$DCB, Platform = clin$Platform, Treatment_status = clin$Treatment_status, Stage = clin$Stage,
                       IO_type = clin$IO_type, Immunotherapy_raw = clin$Immunotherapy, Tumor_pct = clin$Tumor_pct, plot_order = clin$plot_order)
write.csv(clin_out, "Fig1C_sample_annotation.csv", row.names = FALSE)

## 2d. annotation rows (top) + stacked lineage bars (bottom)
src <- c(Histology = "Histology", Tissue = "Tissue", DCB = "DCB", Platform = "Platform",
         "Treatment status" = "Treatment_status", Stage = "Stage", "IO type" = "IO_type")
an <- do.call(rbind, lapply(names(src), function(a) data.frame(orig.ident = clin$orig.ident, status = clin$status, anno = a,
                                                               value = clin[[src[a]]], stringsAsFactors = FALSE)))
an$orig.ident <- factor(an$orig.ident, levels = lv); an$status <- factor(an$status, levels = ST_LV)
an$anno <- factor(an$anno, levels = rev(names(src)))

k <- 0.62   # font / element scale for the 15 x 5 in panel
th <- theme_classic(base_size = 14 * k) + theme(
  axis.text.y = element_text(size = 12 * k, color = "black"), axis.title.y = element_text(size = 14 * k, color = "black", margin = margin(r = 5)),
  axis.line = element_line(color = "grey30", linewidth = 0.5 * k), axis.ticks = element_line(color = "grey30", linewidth = 0.5 * k),
  strip.background = element_blank(), strip.text.x = element_blank(),   # Core / Full (Core + Add) braces drawn in Illustrator
  panel.spacing = unit(0.35 * k, "cm"), legend.title = element_text(size = 12 * k, face = "bold", color = "black"),
  legend.text = element_text(size = 11 * k, color = "black"), legend.key.size = unit(0.42 * k, "cm"))

pa <- ggplot(an, aes(x = orig.ident, y = anno)) +
  # invisible carrier so that the Cell lineage legend is collected first
  geom_tile(data = prop, aes(x = orig.ident, y = "Histology", fill = cell_lineage), alpha = 0, inherit.aes = FALSE) +
  scale_fill_manual(name = "Cell lineage", values = lin_cols, breaks = lin_order,
                    guide = guide_legend(order = 1, ncol = 1, override.aes = list(alpha = 1)))
LEG_NCOL <- c("Histology" = 2, "Tissue" = 2, "DCB" = 2, "Platform" = 2, "Treatment status" = 2, "Stage" = 3, "IO type" = 3)
for (i in seq_along(src)) {
  a <- names(src)[i]
  pa <- pa + new_scale_fill()
  pa <- pa + geom_tile(data = an[an$anno == a, ], aes(fill = value), width = 0.82, height = 0.88, color = NA) +
    scale_fill_manual(name = if (a %in% names(LEGEND_TITLE)) LEGEND_TITLE[[a]] else a, values = ANNO[[a]],
                      breaks = names(ANNO[[a]])[names(ANNO[[a]]) %in% an$value[an$anno == a]],
                      na.value = ANNO_NA_COL, guide = guide_legend(order = i + 1, ncol = LEG_NCOL[[a]], byrow = TRUE))
}
pa <- pa + facet_grid(. ~ status, scales = "free_x", space = "free_x") +
  scale_y_discrete(limits = rev(names(src)), expand = c(0, 0)) + labs(x = NULL, y = NULL) + th +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank(),
        axis.text.y = element_text(size = 11.5 * k, color = "black"))

p <- ggplot(prop, aes(x = orig.ident, y = prop, fill = cell_lineage)) +
  geom_col(position = "stack", width = 0.82) +
  facet_grid(. ~ status, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = lin_cols, breaks = lin_order, name = "Cell lineage", drop = TRUE, guide = "none") +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 100, 25), labels = function(x) paste0(x, "%")) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(x = NULL, y = "Proportion (%)") + th +
  theme(axis.line.x = element_blank(),
        axis.text.x = element_text(size = 11 * k, color = "black", angle = 90, hjust = 1, vjust = 0.5))
pp <- pa / p + plot_layout(heights = c(0.50, 1), guides = "collect") &
  theme(legend.position = "right", legend.box = "vertical", legend.direction = "vertical",
        legend.justification = "top", legend.box.just = "left", legend.spacing.x = unit(0.15, "cm"), legend.spacing.y = unit(0.05, "cm"), legend.box.spacing = unit(0.3, "cm"))
ggsave("Fig1C_lineage_composition.png", pp, width = 15, height = 5, dpi = 600, bg = "white", device = ragg::agg_png)
ggsave("Fig1C_lineage_composition.pdf", pp, width = 15, height = 5, bg = "white", device = cairo_pdf)

## ---- 3. Figure 1D: tumour and immune % of all cells, NSCLC vs SCLC -------------------------------------------------------
IMM <- c("NK/T", "Myeloid", "B/plasma", "Mast")
a <- clin_out
# NSCLC = LUAD + LUSC tumour specimens; excluded: normal tissue (Normal LN / Lung / Brain) and NUT
a$hist <- ifelse(grepl("^Normal", a$Tissue) | a$Histology == "NUT", NA, ifelse(a$Histology == "SCLC", "SCLC", "NSCLC"))
a <- a[!is.na(a$hist), ]
a$Tumor  <- sapply(a$orig.ident, function(s) sum(prop$prop[prop$orig.ident == s & prop$cell_lineage == "Tumor"]))
a$Immune <- sapply(a$orig.ident, function(s) sum(prop$prop[prop$orig.ident == s & prop$cell_lineage %in% IMM]))
a$resp <- ifelse(is.na(a$DCB) | a$DCB == "", "Unknown", a$DCB)
stopifnot(!anyDuplicated(a$orig.ident), all(a$resp %in% c("DCB", "NDB", "Unknown")))
print(with(a, table(hist, status, resp)))
HL <- c("NSCLC", "SCLC"); PN <- c("Tumor", "Immune")
d <- rbind(data.frame(a[, c("orig.ident", "status", "hist", "resp")], panel = "Tumor", pct = a$Tumor),
           data.frame(a[, c("orig.ident", "status", "hist", "resp")], panel = "Immune", pct = a$Immune))
d$resp <- factor(d$resp, c("DCB", "NDB", "Unknown"))
d$hist <- factor(d$hist, HL); d$panel <- factor(d$panel, PN)
st <- do.call(rbind, lapply(PN, function(l) { s <- d[d$panel == l, ]
  data.frame(panel = factor(l, PN), median_NSCLC = median(s$pct[s$hist == "NSCLC"]), median_SCLC = median(s$pct[s$hist == "SCLC"]),
             P = wilcox.test(s$pct[s$hist == "NSCLC"], s$pct[s$hist == "SCLC"], exact = FALSE)$p.value) }))
print(st, row.names = FALSE, digits = 3)
write.csv(st, "Fig1D_tumor_immune_by_histology_stats.csv", row.names = FALSE)
st$lab <- sapply(st$P, function(p) if (p < 0.001) sprintf("italic(P)~'='~'%.1f'%%*%%10^%d", p / 10^floor(log10(p)), floor(log10(p))) else sprintf("italic(P)~'='~'%.2f'", p))
xlab <- sapply(HL, function(h) sprintf("%s\n(n=%d)", h, sum(a$hist == h)))
p <- ggplot(d, aes(hist, pct)) +
  geom_boxplot(aes(colour = hist), fill = NA, width = 0.6, outlier.shape = NA, linewidth = 0.6) +
  geom_point(aes(shape = status, fill = resp), position = position_jitter(width = 0.15, height = 0, seed = 1),
             size = 1.3, stroke = 0.3, colour = "grey15") +
  geom_segment(data = st, aes(x = 1, xend = 2, y = 106, yend = 106), inherit.aes = FALSE, linewidth = 0.35) +
  geom_segment(data = rbind(transform(st, xx = 1), transform(st, xx = 2)), aes(x = xx, xend = xx, y = 106, yend = 103.5), inherit.aes = FALSE, linewidth = 0.35) +
  geom_text(data = st, aes(x = 1.5, y = 108, label = lab), inherit.aes = FALSE, parse = TRUE, size = 2.1, vjust = 0) +
  facet_wrap(~ panel, nrow = 1) +
  scale_colour_manual(values = HIST2_BOX_COL, guide = "none") +
  scale_fill_manual(values = c(DCB_COL, RESPONSE_UNKNOWN_COL), name = NULL, guide = guide_legend(override.aes = list(shape = 21, size = 1.8))) +
  scale_shape_manual(values = c(Core = 21, Add = 24), name = NULL) +
  scale_x_discrete(labels = xlab) +
  scale_y_continuous(limits = c(0, 118), breaks = seq(0, 100, 25), labels = function(x) paste0(x, "%"), expand = c(0, 0)) +
  labs(x = NULL, y = "% of all cells") +
  theme_classic(base_size = 7) +
  theme(axis.text = element_text(colour = "black", size = 6.3), axis.title.y = element_text(colour = "black"),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 7.5, colour = "black"),
        legend.position = "top", legend.text = element_text(size = 6.5, colour = "black"),
        legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(3, "mm"), panel.spacing = unit(3, "mm"))
ggsave("Fig1D_tumor_immune_by_histology.png", p, width = 70 / 25.4, height = 62 / 25.4, dpi = 600, bg = "white", device = ragg::agg_png)
ggsave("Fig1D_tumor_immune_by_histology.pdf", p, width = 70 / 25.4, height = 62 / 25.4, bg = "white", device = cairo_pdf)

## ---- 4. Figure 1E: immune lineages (% of immune cells), DCB vs NDB, Core samples ---------------------------------------
ce <- clin_out[clin_out$status == "Core", ]
stopifnot(nrow(ce) == 33, !anyNA(ce$DCB), all(ce$Histology %in% c("LUAD", "LUSC", "SCLC")))
ce$hist <- factor(ifelse(ce$Histology == "SCLC", "SCLC", "NSCLC"), c("NSCLC", "SCLC"))
ce$site <- factor(ifelse(ce$Tissue == "Metastatic LN", "mLN", "Other site"), c("mLN", "Other site"))
print(table(ce$hist, ce$DCB)); print(table(ce$hist, ce$site))

SHOW <- c("NK/T", "B/plasma", "Myeloid")                        # mast cells: in the denominator, not plotted
tb <- data.frame(orig.ident = as.character(prop$orig.ident), cell_lineage = as.character(prop$cell_lineage), n = prop$n,
                 stringsAsFactors = FALSE)
tb <- tb[tb$orig.ident %in% ce$orig.ident & tb$cell_lineage %in% IMM, ]
tb$pct <- 100 * tb$n / ave(tb$n, tb$orig.ident, FUN = sum)
d <- expand.grid(orig.ident = ce$orig.ident, lineage = SHOW, stringsAsFactors = FALSE)
d$pct <- tb$pct[match(paste(d$orig.ident, d$lineage), paste(tb$orig.ident, tb$cell_lineage))]
d$pct[is.na(d$pct)] <- 0
d <- cbind(d, ce[match(d$orig.ident, ce$orig.ident), c("hist", "DCB", "site")])
d$DCB <- factor(d$DCB, c("DCB", "NDB")); d$lineage <- factor(d$lineage, SHOW)

st <- do.call(rbind, lapply(SHOW, function(l) do.call(rbind, lapply(levels(d$hist), function(h) {
  s <- d[d$lineage == l & d$hist == h, ]
  data.frame(lineage = l, hist = h, n_DCB = sum(s$DCB == "DCB"), n_NDB = sum(s$DCB == "NDB"),
             median_DCB = median(s$pct[s$DCB == "DCB"]), median_NDB = median(s$pct[s$DCB == "NDB"]),
             wilcox_P = wilcox.test(s$pct[s$DCB == "DCB"], s$pct[s$DCB == "NDB"], exact = FALSE)$p.value)
}))))
print(st, row.names = FALSE, digits = 3)
write.csv(d, "Fig1E_immune_lineage_DCB_table.csv", row.names = FALSE)
write.csv(st, "Fig1E_immune_lineage_DCB_stats.csv", row.names = FALSE)

DG <- 0.75
st$x <- match(st$hist, levels(d$hist)); st$lineage <- factor(st$lineage, SHOW)
ymax <- tapply(d$pct, d$lineage, max)                            # per-panel y range (free axis)
st$yb <- ymax[as.character(st$lineage)] * 1.08; st$yt <- ymax[as.character(st$lineage)] * 1.11
lim <- data.frame(lineage = factor(SHOW, SHOW), hist = "NSCLC", pct = ymax[SHOW] * 1.25)
st$lab <- sapply(st$wilcox_P, function(p) if (p < 0.001) sprintf("italic(P)~'='~'%.1f'%%*%%10^%d", p / 10^floor(log10(p)), floor(log10(p))) else sprintf("italic(P)~'='~'%s'", formatC(signif(p, 2), format = "fg", digits = 2, flag = "#")))
xlab <- sapply(levels(d$hist), function(h) sprintf("%s\n(%d vs %d)", h, sum(ce$hist == h & ce$DCB == "DCB"), sum(ce$hist == h & ce$DCB == "NDB")))
p <- ggplot(d, aes(hist, pct)) +
  geom_boxplot(aes(colour = DCB), fill = NA, position = position_dodge(DG), width = 0.65, outlier.shape = NA, linewidth = 0.5) +
  geom_point(aes(fill = DCB, shape = site, group = DCB), position = position_jitterdodge(jitter.width = 0.15, jitter.height = 0, dodge.width = DG, seed = 1),
             size = 1.3, stroke = 0.3, colour = "grey15") +
  geom_segment(data = st, aes(x = x - DG / 4, xend = x + DG / 4, y = yb, yend = yb), inherit.aes = FALSE, linewidth = 0.35) +
  geom_text(data = st, aes(x = x, y = yt, label = lab), inherit.aes = FALSE, parse = TRUE, size = 2.2, vjust = 0) +
  geom_blank(data = lim) +
  facet_wrap(~ lineage, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = DCB_COL, guide = "none") +
  scale_fill_manual(values = DCB_COL, name = NULL, guide = guide_legend(override.aes = list(shape = 21, size = 1.8))) +
  scale_shape_manual(values = c(mLN = 21, "Other site" = 24), name = NULL) +
  scale_x_discrete(labels = xlab) +
  scale_y_continuous(limits = c(0, NA), labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "% of immune cells") +
  theme_classic(base_size = 7) +
  theme(axis.text = element_text(colour = "black", size = 6.5), axis.title.y = element_text(colour = "black"),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 7.5, colour = "black"),
        legend.position = "top", legend.text = element_text(size = 6.5, colour = "black"),
        legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(3, "mm"), panel.spacing = unit(4, "mm"))
ggsave("Fig1E_immune_lineage_DCB.png", p, width = 150 / 25.4, height = 60 / 25.4, dpi = 600, bg = "white", device = ragg::agg_png)
ggsave("Fig1E_immune_lineage_DCB.pdf", p, width = 150 / 25.4, height = 60 / 25.4, bg = "white", device = cairo_pdf)
