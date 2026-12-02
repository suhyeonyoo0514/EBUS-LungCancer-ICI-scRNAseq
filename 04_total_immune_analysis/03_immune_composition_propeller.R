# =============================================================================
# 03. Immune composition between DCB and NDB samples (propeller) and external validation in melanoma lymph nodes
#
# Input : CELLS (total_immune_cells_lv1_lv2.txt.gz, 02_immune_clustering_lv2.R), MYELOID_META (myeloid_subclusters_metadata.txt, 02),
#         SAMPLE_TABLE (one row per sample: orig.ident, Analysis_status, Histology, hist2 = NSCLC / SCLC, DCB = DCB / NDB,
#           Platform = 3P / 5P, Regimen = IOonly / chemoIO, Tissue_origin, SCLC_subtype = SCLC-A / SCLC-AN / SCLC-N (Figure S3C))
#         Pozniak et al., 2024 (melanoma, KU Leuven): POZ_IMMUNE (GC_all_immune_sharing.rds, author annotations), POZ_CLIN (clinical_metadata.xlsx)
# Steps : 1. lv1 subsets (17; low-quality, mitochondrial-high and ambiguous clusters excluded), Core samples, per histology x regimen:
#            propeller (logit proportions, limma ~ Platform + Site + DCB, Site = mLN vs other tumor site, robust eBayes; a covariate is
#            dropped when it has one level in the subset or would leave < 2 residual df) -> Figure 2C heatmap (NSCLC rows)
#         2. Figure S5A: per-sample proportions behind Figure 2C (NSCLC)
#         3. Figure 2D: CD8+T_CXCL13, Tn, Bm in NSCLC (all Core) and SCLC (Core samples with >= 100 immune cells), same model
#         4. Figure 2E: SCLC samples with >= 100 immune cells, % of immune cells z-scored per subset (descriptive),
#            immune cell count bar on top
#         5. Figure S6E: myeloid subtypes, NSCLC (LUAD / LUSC) Core, AMB and lowQ_Mac excluded, propeller ~ Platform + DCB
#         6. Figure S5B-C: Pozniak et al. author annotations; S5C pre-treatment lymph nodes, low-resolution cell types,
#            propeller ~ 0 + Response + Library (contrast R - NR, robust); S5B marker dot plot of the author T/NK groups
# Output: immune_lv1_propeller_stats.csv, Fig2C / Fig2D / Fig2E / FigS5A / FigS5B / FigS5C / FigS6E .png / .pdf,
#         myeloid_propeller.csv, Pozniak_lowres_propeller.csv, Pozniak_lowres_wilcox.csv, Pozniak_TNK_marker_values.csv
# Tools : speckle 0.0.3 (propeller, getTransformedProps), limma, ComplexHeatmap, circlize, ggplot2, ggh4x, dendextend, readxl, Seurat 5
# =============================================================================
library(Seurat)
library(speckle)
library(limma)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(ggplot2)
library(ggh4x)
source("../00_common/color.R")

CELLS        <- "total_immune_cells_lv1_lv2.txt.gz"
MYELOID_META <- "myeloid_subclusters_metadata.txt"
SAMPLE_TABLE <- "sample_table.csv"
POZ_IMMUNE   <- "GC_all_immune_sharing.rds"
POZ_CLIN     <- "clinical_metadata.xlsx"

MAC <- paste0("M", intToUtf8(966))   # "Mφ"
LV1 <- c("CD8+T_CXCL13", "CD8+Tem/Trm", "CD8+Temra", "Tprof", "Tn", "CD4+Tm", "Treg", "NK_CD16", "NK_NCAM1",
         "Bn", "Bm", "GC", "Plasma", "monocyte", MAC, "RTM", "DC")

pc <- read.delim(CELLS, check.names = FALSE)[, c("orig.ident", "imm_anno_lv1", "imm_anno_lv2")]; names(pc)[2:3] <- c("lv1", "lv2")
pc <- pc[pc$lv1 %in% LV1 & !pc$lv2 %in% c("AMB", "Unassigned", "MT_high"), ]   # also cells labelled ambiguous / low quality in the lineage subclusters
cl <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE, check.names = FALSE)
cl <- cl[cl$Analysis_status == "Core", ]
cl$Site <- ifelse(cl$Tissue_origin == "Metastatic LN", "mLN", "other")

## propeller DCB vs NDB in a set of samples s (rows of cl)
## model (limma on logit proportions, robust eBayes; reference NDB): logit(proportion) ~ factor(Platform) + factor(Site) + DCB
##   a covariate with one level is left out; covariates are dropped from the end until the design has full rank and >= 2 residual df
fit <- function(s) {
  x <- pc[pc$orig.ident %in% s$orig.ident, ]
  gp <- getTransformedProps(clusters = factor(x$lv1, LV1), sample = x$orig.ident, transform = "logit")
  tp <- as.matrix(unclass(gp$TransformedProps)); pp <- 100 * as.matrix(unclass(gp$Proportions))
  info <- s[match(colnames(tp), s$orig.ident), ]; info$DCB <- relevel(factor(info$DCB), "NDB")
  CV <- c("Platform", "Site")
  cov <- CV[sapply(CV, function(v) nlevels(factor(info[[v]])) > 1)]
  repeat {
    des <- model.matrix(as.formula(paste("~", paste(c(sprintf("factor(%s)", cov), "DCB"), collapse = " + "))), info)
    if ((qr(des)$rank == ncol(des) && nrow(des) - ncol(des) >= 2) || !length(cov)) break
    cov <- head(cov, -1)
  }
  r <- topTable(eBayes(lmFit(tp, des), robust = TRUE), coef = "DCBDCB", number = Inf, sort.by = "none")
  present <- tapply(x$lv1, factor(x$lv1, LV1), length); present[is.na(present)] <- 0
  dl <- rowMeans(pp[rownames(r), info$DCB == "DCB", drop = FALSE]) - rowMeans(pp[rownames(r), info$DCB == "NDB", drop = FALSE])
  data.frame(ct = rownames(r), coef = r$logFC, delta = dl, P = r$P.Value, n_cells = as.integer(present[rownames(r)]),
             n = sprintf("%d vs %d", sum(info$DCB == "DCB"), sum(info$DCB == "NDB")),
             covars = if (length(cov)) paste(sub("Site", "Tissue site", cov), collapse = " + ") else "none")
}

## ---- 1. Figure 2C: DCB vs NDB by histology x regimen ------------------------------------------------
G <- list(`NSCLC all` = cl[cl$hist2 == "NSCLC", ],
          `NSCLC IO` = cl[cl$hist2 == "NSCLC" & cl$Regimen == "IOonly", ],
          `NSCLC IO + Chemo` = cl[cl$hist2 == "NSCLC" & cl$Regimen == "chemoIO", ],
          `SCLC all` = cl[cl$hist2 == "SCLC", ],
          `SCLC IO + Chemo` = cl[cl$hist2 == "SCLC" & cl$Regimen == "chemoIO", ])     # SCLC IO (2 vs 1) not tested
R <- do.call(rbind, lapply(names(G), function(g) cbind(group = g, suppressMessages(fit(G[[g]])))))
R$coef[R$n_cells == 0] <- NA; R$delta[R$n_cells == 0] <- NA; R$P[R$n_cells == 0] <- NA
write.csv(R, "immune_lv1_propeller_stats.csv", row.names = FALSE)

rl <- unique(sprintf("%s (%s)", R$group, R$n))
M  <- matrix(R$coef, nrow = length(rl), byrow = TRUE, dimnames = list(rl, LV1))
Pm <- matrix(R$P, nrow = length(rl), byrow = TRUE, dimnames = list(rl, LV1))
star <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", ""))))
Mc <- M; Mc[is.na(Mc)] <- 0
hc <- hclust(dist(t(Mc)), method = "complete")                     # columns clustered on the coefficients of all groups
## rotate branches only (topology unchanged): CD8+T_CXCL13 leftmost; RTM / GC / Plasma next to CD4+Tm
WT <- setNames(rep(0, ncol(Mc)), colnames(Mc))
WT["CD8+T_CXCL13"] <- -10; WT[c("RTM", "GC", "Plasma")] <- 5; WT["CD4+Tm"] <- 4; WT[c("Tn", "Bn", "Bm")] <- 10
hc_d <- reorder(as.dendrogram(hc), wts = WT[colnames(Mc)], agglo.FUN = mean)
M <- matrix(R$delta, nrow = length(rl), byrow = TRUE, dimnames = list(rl, LV1))   # fill: difference in mean % (DCB - NDB)
lim <- quantile(abs(M), 0.98, na.rm = TRUE)
HIS <- ifelse(grepl("^NSCLC", rl), "NSCLC", "SCLC")
REG <- ifelse(grepl("IO + Chemo", rl, fixed = TRUE), "IO + Chemo", ifelse(grepl(" IO ", rl), "IO", "Pooled"))
rownames(M) <- rownames(Pm) <- sub("^(NSCLC|SCLC) all", "Pooled", sub("^(NSCLC|SCLC) ", "", rl))
rownames(M)[grepl("^all", rownames(M))] <- sub("^all", "Pooled", rownames(M)[grepl("^all", rownames(M))])
k <- HIS == "NSCLC"; M <- M[k, , drop = FALSE]; Pm <- Pm[k, , drop = FALSE]; REG <- REG[k]; HIS <- HIS[k]   # NSCLC rows shown
la <- rowAnnotation(Histology = HIS, Regimen = REG, col = list(Histology = HIST2_COL, Regimen = REGIMEN_COL),
                    simple_anno_size = unit(2.5, "mm"), annotation_name_gp = gpar(fontsize = 6), annotation_name_side = "top", annotation_name_rot = 90,
                    gap = unit(0.6, "mm"),
                    annotation_legend_param = list(Histology = list(title_gp = gpar(fontsize = 6, fontface = "bold"), labels_gp = gpar(fontsize = 5.5)),
                                                   Regimen = list(title_gp = gpar(fontsize = 6, fontface = "bold"), labels_gp = gpar(fontsize = 5.5),
                                                                  at = c("Pooled", "IO", "IO + Chemo"))))
ht <- Heatmap(M, left_annotation = la, name = "Δ mean %\n(DCB − NDB)",
              col = colorRamp2(c(-lim, 0, lim), c(DCB_COL[["NDB"]], "white", DCB_COL[["DCB"]])), na_col = "grey85",
              cluster_columns = hc_d, column_dend_height = unit(8, "mm"), column_dend_gp = gpar(lwd = 0.5),
              cluster_rows = FALSE, row_title = NULL, rect_gp = gpar(col = "white", lwd = 1),
              cell_fun = function(j, i, x, y, w, h, fill) grid.text(star(Pm[i, j]), x, y, vjust = 0.75, gp = gpar(fontsize = 7, fontface = "bold")),
              row_names_side = "left", row_names_gp = gpar(fontsize = 6.5), column_names_gp = gpar(fontsize = 6.3), column_names_rot = 45,
              heatmap_legend_param = list(title_gp = gpar(fontsize = 6, fontface = "bold"), labels_gp = gpar(fontsize = 5.5)))
png("Fig2C_immune_lv1_propeller_heatmap.png", width = 170 / 25.4, height = 72 / 25.4, units = "in", res = 600, type = "cairo")
draw(ht, merge_legend = TRUE, padding = unit(c(2, 2, 2, 2), "mm")); invisible(dev.off())
cairo_pdf("Fig2C_immune_lv1_propeller_heatmap.pdf", width = 170 / 25.4, height = 72 / 25.4, family = "Arial")
draw(ht, merge_legend = TRUE, padding = unit(c(2, 2, 2, 2), "mm")); invisible(dev.off())
ORD <- labels(hc_d)                                                # Figure 2C column order (used in Figure S5A)

## ---- 2. Figure S5A: per-sample proportions behind Figure 2C (NSCLC rows) -----------------------------------
GN  <- G[grepl("^NSCLC", names(G))]
lab <- function(g, s) sprintf("%s\n%s (%d vs %d)", sub(" .*", "", g),
                              c(all = "Pooled", IO = "IO", `IO + Chemo` = "IO + Chemo")[sub("^(NSCLC|SCLC) ", "", g)],
                              sum(s$DCB == "DCB"), sum(s$DCB == "NDB"))
L <- do.call(rbind, lapply(names(GN), function(g) {
  s <- GN[[g]]; x <- pc[pc$orig.ident %in% s$orig.ident, ]
  pr <- 100 * as.matrix(unclass(getTransformedProps(clusters = factor(x$lv1, LV1), sample = x$orig.ident, transform = "logit")$Proportions))
  data.frame(group = g, row = lab(g, s), ct = rep(rownames(pr), ncol(pr)), sample = rep(colnames(pr), each = nrow(pr)),
             val = as.vector(pr), DCB = s$DCB[match(rep(colnames(pr), each = nrow(pr)), s$orig.ident)])
}))
rl <- unique(L$row); L$row <- factor(L$row, rl); L$ct <- factor(L$ct, ORD); L$DCB <- factor(L$DCB, c("DCB", "NDB"))
st <- R[!is.na(R$P) & R$group %in% names(GN), ]
st$row <- factor(rl[match(st$group, names(GN))], rl); st$ct <- factor(st$ct, ORD)
ymax <- aggregate(val ~ row + ct, L, max); st$y <- ymax$val[match(paste(st$row, st$ct), paste(ymax$row, ymax$ct))] * 1.12
st$lab <- ifelse(st$P < 0.001, formatC(st$P, format = "e", digits = 1), ifelse(st$P < 0.1, sprintf("%.3f", st$P), sprintf("%.2f", st$P)))
st$face <- ifelse(st$P < 0.05, "bold", "plain"); st$col <- ifelse(st$P < 0.05, "black", "grey55")
L <- L[paste(L$row, L$ct) %in% paste(st$row, st$ct), ]          # cell types absent in a subset (grey in Figure 2C) left empty
p <- ggplot(L, aes(DCB, val)) +
  geom_boxplot(aes(colour = DCB), outlier.shape = NA, linewidth = 0.3, width = 0.6, fill = NA) +
  geom_jitter(aes(colour = DCB), width = 0.12, size = 0.6, alpha = 0.8, stroke = 0) +
  geom_text(data = st, aes(x = 1.5, y = y, label = lab, fontface = face, colour = I(col)), inherit.aes = FALSE, size = 4.6 / .pt, family = "Arial", vjust = 0) +
  facet_grid2(row ~ ct, scales = "free_y", independent = "y", switch = "y") +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.2))) +
  scale_colour_manual(values = DCB_COL, name = NULL) +
  labs(x = NULL, y = "% of immune cells") +
  theme_classic(base_size = 6, base_family = "Arial") +
  theme(axis.text = element_text(colour = "black", size = 4.8), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25),
        strip.background = element_blank(), strip.text.x = element_text(face = "bold", size = 5.2, angle = 90, hjust = 0),
        strip.text.y.left = element_text(face = "bold", size = 5.5, angle = 0, hjust = 1), strip.placement = "outside",
        panel.spacing.x = unit(1, "mm"), panel.spacing.y = unit(2.5, "mm"),
        legend.position = "top", legend.key.size = unit(2.5, "mm"), legend.margin = margin(0, 0, -3, 0))
ggsave("FigS5A_immune_lv1_boxplot_NSCLC.png", p, width = 230 / 25.4, height = 100 / 25.4, dpi = 600, bg = "white", device = ragg::agg_png)
ggsave("FigS5A_immune_lv1_boxplot_NSCLC.pdf", p, width = 230 / 25.4, height = 100 / 25.4, bg = "white", device = cairo_pdf)

## ---- 3. Figure 2D: CD8+T_CXCL13, Tn, Bm in NSCLC and SCLC ----------------------------------------------------
KEY <- c("CD8+T_CXCL13", "Tn", "Bm")
nimm <- table(pc$orig.ident)
S2 <- list(NSCLC = G[["NSCLC all"]], SCLC = cl[cl$hist2 == "SCLC" & cl$orig.ident %in% names(nimm)[nimm >= 100], ])   # SCLC: >= 100 cells of the 17 subsets
D2 <- do.call(rbind, lapply(names(S2), function(h) {
  s <- S2[[h]]; x <- pc[pc$orig.ident %in% s$orig.ident, ]
  pr <- 100 * as.matrix(unclass(getTransformedProps(clusters = factor(x$lv1, LV1), sample = x$orig.ident, transform = "logit")$Proportions))
  data.frame(hist = h, ct = rep(KEY, ncol(pr)), sample = rep(colnames(pr), each = length(KEY)), val = as.vector(pr[KEY, ]),
             DCB = s$DCB[match(rep(colnames(pr), each = length(KEY)), s$orig.ident)])
}))
P2 <- do.call(rbind, lapply(names(S2), function(h) { r <- suppressMessages(fit(S2[[h]])); cbind(hist = h, r[r$ct %in% KEY, ]) }))
write.csv(P2, "Fig2D_propeller_stats.csv", row.names = FALSE)
## display as in the final figure: one panel per subset, x = histology_response (n = samples), "P=" above a bracket per histology
GRP2 <- c("NSCLC_DCB", "NSCLC_NDB", "SCLC_DCB", "SCLC_NDB")
D2$grp <- factor(paste(D2$hist, D2$DCB, sep = "_"), GRP2)
n2 <- tapply(D2$sample, D2$grp, function(v) length(unique(v)))
LAB_FIG2D <- setNames(sprintf("%s (n=%d)", GRP2, n2[GRP2]), GRP2)        # x labels, e.g. "NSCLC_DCB (n=7)"
D2$ct <- factor(D2$ct, KEY); P2$ct <- factor(P2$ct, KEY); D2$DCB <- factor(D2$DCB, c("DCB", "NDB"))
P2$lab <- sprintf("P=%.2g", P2$P); P2$face <- ifelse(P2$P < 0.05, "bold", "plain")
P2$x <- ifelse(P2$hist == "NSCLC", 1.5, 3.5)                              # centre of each DCB / NDB pair
ymx <- tapply(D2$val, D2$ct, max); P2$y <- ymx[as.character(P2$ct)] * 1.08; P2$tk <- ymx[as.character(P2$ct)] * 0.03
p <- ggplot(D2, aes(grp, val)) +
  geom_boxplot(aes(colour = DCB), outlier.shape = NA, linewidth = 0.3, width = 0.6, fill = NA) +
  geom_jitter(aes(colour = DCB), width = 0.12, size = 0.6, alpha = 0.8, stroke = 0) +
  geom_segment(data = P2, aes(x = x - 0.5, xend = x + 0.5, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.25) +
  geom_segment(data = P2, aes(x = x - 0.5, xend = x - 0.5, y = y, yend = y - tk), inherit.aes = FALSE, linewidth = 0.25) +
  geom_segment(data = P2, aes(x = x + 0.5, xend = x + 0.5, y = y, yend = y - tk), inherit.aes = FALSE, linewidth = 0.25) +
  geom_text(data = P2, aes(x = x, y = y, label = lab, fontface = face), inherit.aes = FALSE, size = 5 / .pt, vjust = -0.5, family = "Arial") +
  facet_wrap(~ ct, nrow = 1, scales = "free_y") +
  scale_x_discrete(labels = LAB_FIG2D) +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.15))) +
  scale_colour_manual(values = DCB_COL, name = NULL) +
  labs(x = NULL, y = "% of immune cells") +
  theme_classic(base_size = 6, base_family = "Arial") +
  theme(axis.text = element_text(colour = "black", size = 5), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 6), legend.position = "none")
ggsave("Fig2D_key_subsets_boxplot.png", p, width = 75 / 25.4, height = 60 / 25.4, dpi = 600, bg = "white")
ggsave("Fig2D_key_subsets_boxplot.pdf", p, width = 75 / 25.4, height = 60 / 25.4, bg = "white", device = cairo_pdf)

## ---- 4. Figure 2E: SCLC immune composition (descriptive) -------------------------------------------------------
cc_all <- read.delim(CELLS, check.names = FALSE)                      # all lv1 labels: n_immune counts every immune cell
cc_all <- cc_all[cc_all$orig.ident %in% cl$orig.ident[cl$hist2 == "SCLC"], ]
n_immune <- table(cc_all$orig.ident)
s <- cl[cl$hist2 == "SCLC" & cl$orig.ident %in% names(n_immune)[n_immune >= 100], ]
s$panel <- factor(ifelse(s$Tissue_origin == "Metastatic Liver", "Liver DCB", paste("mLN", s$DCB)), c("mLN DCB", "mLN NDB", "Liver DCB"))
s$group <- paste(s$SCLC_subtype, s$DCB, sep = "_")
SCLC_ORDER <- c("EBUS_16", "EBUS_IO_16", "EBUS_25", "EBUS_IO_34", "EBUS_IO_21", "EBUS_IO_32", "LM_16", "LM_115")   # sample order of Figure 2E
s <- s[match(SCLC_ORDER, s$orig.ident), ]
x <- cc_all[!cc_all$imm_anno_lv1 %in% c("AMB", "MT_high", "lowQ_T"), ]                   # denominator = remaining immune cells
m <- as.matrix(table(factor(x$orig.ident, s$orig.ident), x$imm_anno_lv1))
P <- t(100 * m / rowSums(m))
P <- P[c("CD8+T_CXCL13", "CD8+Tem/Trm", "CD8+Temra", "monocyte"), ]
Z <- t(scale(t(P))); Z[!is.finite(Z)] <- 0
## top annotation as in the final figure: Group, then the immune cell count bar ("counts" = all lv1 immune cells of the sample,
## the >= 100 criterion above; original: anno_barplot of n_immune, 8 mm, grey60); the tumour APM row of the original was removed
ta <- HeatmapAnnotation(Group = s$group,
                        counts = anno_barplot(as.vector(n_immune[s$orig.ident]), height = unit(8, "mm"), gp = gpar(fill = "grey60", col = NA),
                                              axis_param = list(gp = gpar(fontsize = 5))),
                        col = list(Group = SCLC_GROUP_COL), simple_anno_size = unit(2.5, "mm"),
                        annotation_name_gp = gpar(fontsize = 6), annotation_name_side = "left",
                        annotation_legend_param = list(Group = list(labels_gp = gpar(fontsize = 5.5), title_gp = gpar(fontsize = 6, fontface = "bold"))))
ht <- Heatmap(Z, name = "z-score", col = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B")), rect_gp = gpar(col = "white", lwd = 0.5),
              column_split = s$panel, cluster_column_slices = FALSE, cluster_columns = FALSE, column_title_gp = gpar(fontsize = 7, fontface = "bold"),
              column_gap = unit(1.5, "mm"), cluster_rows = FALSE, row_names_side = "left",
              row_names_gp = gpar(fontsize = 6), column_names_gp = gpar(fontsize = 6), column_names_rot = 45, top_annotation = ta,
              width = unit(ncol(Z) * 7, "mm"), height = unit(nrow(Z) * 6, "mm"),
              heatmap_legend_param = list(labels_gp = gpar(fontsize = 5.5), title_gp = gpar(fontsize = 6, fontface = "bold")))
png("Fig2E_SCLC_immune_lv1_heatmap.png", width = 130, height = 75, units = "mm", res = 600); draw(ht, merge_legend = TRUE); invisible(dev.off())
cairo_pdf("Fig2E_SCLC_immune_lv1_heatmap.pdf", width = 130 / 25.4, height = 75 / 25.4); draw(ht, merge_legend = TRUE); invisible(dev.off())

## ---- 5. Figure S6E: myeloid subtypes, NSCLC Core (~ Platform + DCB) ----------------------------------------------
mm <- read.delim(MYELOID_META, check.names = FALSE)
mm <- merge(mm[, c("orig.ident", "imm_anno_lv2")], cl[, c("orig.ident", "Histology", "DCB", "Platform")], by = "orig.ident")
mm <- mm[mm$Histology %in% c("LUAD", "LUSC") & mm$DCB %in% c("DCB", "NDB") & !mm$imm_anno_lv2 %in% c("AMB", "lowQ_Mac"), ]
props <- getTransformedProps(clusters = mm$imm_anno_lv2, sample = mm$orig.ident, transform = "logit")
tp <- as.matrix(unclass(props$TransformedProps)); pr <- as.matrix(unclass(props$Proportions))
info <- unique(mm[, c("orig.ident", "DCB", "Platform")]); rownames(info) <- info$orig.ident; info <- info[colnames(tp), ]
info$DCB <- relevel(factor(info$DCB), ref = "NDB"); info$Platform <- factor(info$Platform)
des <- model.matrix(~ Platform + DCB, data = info)       # model: logit(proportion) ~ Platform + DCB (reference NDB)
tt <- topTable(eBayes(lmFit(tp, des), robust = TRUE), coef = "DCBDCB", number = Inf, confint = TRUE, sort.by = "none")
tt$celltype <- rownames(tt)
write.csv(tt, "myeloid_propeller.csv", row.names = FALSE)

long <- as.data.frame(as.table(pr)); colnames(long) <- c("celltype", "sample", "prop")
long$prop <- long$prop * 100
long$DCB  <- factor(info$DCB[match(long$sample, info$orig.ident)], levels = c("DCB", "NDB"))
ord <- tt$celltype[order(-tt$logFC)]
long$celltype <- factor(as.character(long$celltype), levels = ord)
lab <- data.frame(celltype = factor(tt$celltype, levels = ord), sig = tt$P.Value < 0.05,
                  txt = sprintf("P = %.3f", tt$P.Value))                    # FDR not shown in the final figure (adj.P.Val in myeloid_propeller.csv)
set.seed(1)
p <- ggplot(long, aes(DCB, prop)) +
  geom_boxplot(aes(fill = DCB), outlier.shape = NA, width = 0.6, linewidth = 0.3, alpha = 0.45) +
  geom_jitter(aes(color = DCB), width = 0.13, size = 0.8, alpha = 0.85, stroke = 0) +
  geom_text(data = lab, aes(x = 1.5, y = Inf, label = txt, fontface = ifelse(sig, "bold", "plain")),
            inherit.aes = FALSE, vjust = 1.15, size = 2.0, color = "grey15", lineheight = 0.85) +
  facet_wrap(~ celltype, scales = "free", nrow = 2) +
  scale_fill_manual(values = DCB_COL, guide = "none") +
  scale_color_manual(values = DCB_COL, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.30)), breaks = scales::breaks_pretty(3)) +
  labs(x = NULL, y = "% of myeloid cells") +
  theme_classic(base_size = 7) +
  theme(strip.text = element_text(face = "bold", size = 6.6, color = "black", margin = margin(1, 0, 1.5, 0)),
        strip.background = element_blank(),
        axis.text.x = element_text(size = 6.4, color = "black"), axis.text.y = element_text(size = 5.8, color = "grey25"),
        axis.title.y = element_text(size = 7.4, color = "black", margin = margin(r = 2)),
        axis.line = element_line(color = "grey35", linewidth = 0.3), axis.ticks = element_line(color = "grey35", linewidth = 0.3),
        panel.spacing.x = unit(0.42, "lines"), plot.margin = margin(3, 4, 2, 3))
ggsave("FigS6E_myeloid_propeller_boxplot.png", p, width = 6.2, height = 3.4, dpi = 600, bg = "white")
ggsave("FigS6E_myeloid_propeller_boxplot.pdf", p, width = 6.2, height = 3.4, bg = "white")

## ---- 6. Figure S5B-C: Pozniak et al., 2024 melanoma (author annotations) ------------------------------------------
poz <- readRDS(POZ_IMMUNE)
cp  <- readxl::read_excel(POZ_CLIN)[, 1:15]; cp <- cp[!is.na(cp$`Sample ID`), ]
cp$Library <- ifelse(grepl("^5", cp$`Library type`), "5P", "3P")

## S5C: pre-treatment (BT) lymph nodes, author low-resolution cell types (cycling cells, mast cells and doublets excluded)
md <- poz@meta.data
md <- md[md$Tissue == "Lymph node" & md$Timepoint == "BT" & md$high_resolution_clusters != "Doublets" &
           !md$low_resolution_clusters %in% c("Cycling_cells", "Mast_cells"), ]
md <- merge(md, cp[, c("Sample ID", "Library")], by.x = "sample_ID", by.y = "Sample ID")
md$celltype <- droplevels(factor(md$low_resolution_clusters))
smp <- unique(md[, c("sample_ID", "patient_ID", "Response", "Library")])
tpz <- getTransformedProps(clusters = md$celltype, sample = md$sample_ID, transform = "logit")
s2  <- smp[match(colnames(tpz$Proportions), smp$sample_ID), ]
s2$Response <- factor(s2$Response, levels = c("NR", "R"))
des <- model.matrix(~ 0 + Response + Library, data = s2)   # model: logit(proportion) ~ 0 + Response + Library; contrast R - NR
prz <- propeller.ttest(tpz, des, contrasts = c(-1, 1, 0), robust = TRUE, trend = FALSE, sort = TRUE)
prz$celltype <- rownames(prz)
write.csv(prz, "Pozniak_lowres_propeller.csv", row.names = FALSE)
prop <- unclass(tpz$Proportions); isR <- s2$Response == "R"                 # Wilcoxon on raw proportions (reference only)
wx <- data.frame(celltype = rownames(prop), mean_R = rowMeans(prop[, isR]), mean_NR = rowMeans(prop[, !isR]),
                 p = apply(prop, 1, function(x) wilcox.test(x[isR], x[!isR], exact = FALSE)$p.value))
wx$diff_pct <- 100 * (wx$mean_R - wx$mean_NR); wx$padj <- p.adjust(wx$p, "BH")
write.csv(wx[order(wx$p), ], "Pozniak_lowres_wilcox.csv", row.names = FALSE)

ac <- data.frame(Response = as.character(s2$Response), Platform = ifelse(s2$Library == "5P", "5' GEX", "3' GEX"), row.names = colnames(prop))
z  <- t(scale(t(prop)))
pp <- prz[rownames(prop), ]
dm <- matrix(100 * (pp$PropMean.ResponseR - pp$PropMean.ResponseNR), dimnames = list(rownames(prop), "R - NR"))
plab <- ifelse(pp$P.Value < 0.05, sprintf("%.2g*", pp$P.Value), sprintf("%.2g", pp$P.Value))
rd <- as.dendrogram(hclust(dist(z), method = "complete"))                      # rotated: CD8 block on top, B block at the bottom
rd <- dendextend::rotate(rd, order = c("CD8_Tcells", "CD8_Tcells/NKcells", "Tregs", "Myeloid_cells", "Plasma_cells", "pDC", "CD4_Tcells", "B_cells"))
top <- HeatmapAnnotation(df = ac, col = list(Response = RESPONSE_COL, Platform = GEX_COL),
                         annotation_name_side = "left", annotation_name_gp = gpar(fontsize = 8, fontface = "bold"), simple_anno_size = unit(3.5, "mm"))
CELL <- 6; H <- unit(CELL * nrow(z), "mm")
ht <- Heatmap(z, name = "row z-score", cluster_rows = rd, heatmap_legend_param = list(at = c(-3, 0, 3)),
              col = colorRamp2(c(-3, 0, 3), c("#2166AC", "white", "#B2182B")),
              clustering_method_columns = "complete", clustering_distance_columns = "euclidean", top_annotation = top,
              column_labels = sprintf("%s (P%s)", colnames(prop), s2$patient_ID), column_names_gp = gpar(fontsize = 7),
              row_names_side = "left", row_names_gp = gpar(fontsize = 8), width = unit(12 * ncol(z) / 2.83, "mm"), height = H,
              column_title = "Pozniak 2024 mLN, pre-treatment", column_title_gp = gpar(fontsize = 9.5, fontface = "bold"))
mx <- ceiling(max(abs(dm)) / 10) * 10
hd <- Heatmap(dm, name = "Mean diff R - NR", col = colorRamp2(c(-mx, 0, mx), c(RESPONSE_COL[["NR"]], "white", RESPONSE_COL[["R"]])),
              heatmap_legend_param = list(at = c(-mx, 0, mx), labels = c(paste0(-mx, " (NR higher)"), "0", paste0(mx, " (R higher)"))),
              cluster_rows = FALSE, cluster_columns = FALSE, show_row_names = FALSE, width = unit(CELL, "mm"), height = H,
              column_names_side = "top", column_names_rot = 90, column_names_gp = gpar(fontsize = 7.5, fontface = "bold"), rect_gp = gpar(col = "white", lwd = 0.8),
              cell_fun = function(j, i, x, y, w, h, fill) grid.text(plab[i], x, y, gp = gpar(fontsize = 4.6, fontface = ifelse(pp$P.Value[i] < 0.05, "bold", "plain"))))
for (f in c("png", "pdf")) {
  fn <- paste0("FigS5C_Pozniak_lowres_propeller_heatmap.", f)
  if (f == "png") png(fn, width = 7.6, height = 4.8, units = "in", res = 300) else pdf(fn, width = 7.6, height = 4.8)
  draw(ht + hd, merge_legends = TRUE, ht_gap = unit(1.5, "mm"))   # bottom caption of the original removed (final figure)
  dev.off()
}

## S5B: author low-resolution T/NK groups (all tissues and time points; doublets excluded), marker programs of our CD8+ subsets
ST <- c("CD8_Tcells", "CD8_Tcells/NKcells", "CD4_Tcells", "Tregs")
GS <- list(c("IL7R", "TCF7", "SELL"), c("GZMK", "CCL5", "CRTAM", "ZNF683"), c("FGFBP2", "GZMH", "GNLY", "CX3CR1", "KLRG1"),
           c("CXCL13", "PDCD1", "HAVCR2", "LAG3", "TIGIT", "TOX", "ENTPD1", "CXCR6"))
names(GS) <- c("Naive/\nmemory", "CD8+\nTem/Trm", "CD8+\nTemra", "CD8+\nT_CXCL13")
DefaultAssay(poz) <- "RNA"
o <- subset(poz, cells = colnames(poz)[poz$low_resolution_clusters %in% ST & poz$high_resolution_clusters != "Doublets"]); rm(poz); gc()
if (any(grepl("^counts[.]", Layers(o[["RNA"]])))) o[["RNA"]] <- JoinLayers(o[["RNA"]])
o <- NormalizeData(o)                                                       # the shared data layer is not log-normalized
genes <- unlist(GS, use.names = FALSE)
X  <- as.matrix(LayerData(o, assay = "RNA", layer = "data")[genes, ])
stt <- as.character(o$low_resolution_clusters)
d <- do.call(rbind, lapply(ST, function(s) data.frame(state = s, gene = genes, mean = rowMeans(X[, stt == s, drop = FALSE]),
                                                      pct = 100 * rowMeans(X[, stt == s, drop = FALSE] > 0))))
d$z <- ave(d$mean, d$gene, FUN = function(v) (v - mean(v)) / sd(v))         # mean expression z-scored across the 4 groups
d$program <- factor(rep(names(GS), lengths(GS))[match(d$gene, genes)], levels = names(GS))
write.csv(d, "Pozniak_TNK_marker_values.csv", row.names = FALSE)
d$gene  <- factor(d$gene, levels = rev(genes)); d$state <- factor(d$state, levels = ST)
g <- ggplot(d, aes(state, gene)) +
  geom_point(aes(size = pct, fill = z), shape = 21, colour = "grey25", stroke = 0.2) +
  facet_grid(rows = vars(program), scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1.5, 1.5), oob = scales::squish,
                       breaks = c(-1.5, 0, 1.5), name = "Mean exp.\n(z-score)") +
  scale_size_area(max_size = 3.2, breaks = c(25, 50, 75), name = "% expressing") +
  labs(x = NULL, y = NULL) +                                                # no title in the final figure
  theme_classic(base_size = 6.5) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, colour = "black", size = 6),
        axis.text.y = element_text(face = "italic", colour = "black", size = 6), axis.title.x = element_text(size = 6.5),
        strip.background = element_rect(fill = "grey92", colour = NA),
        strip.text.y = element_text(angle = 0, size = 5.8, face = "bold", lineheight = 0.85, margin = margin(0, 1, 0, 1)), strip.clip = "off",
        panel.spacing.y = unit(1.2, "mm"), axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25),
        legend.position = "right", legend.box = "vertical", legend.margin = margin(0, 0, 0, 0), legend.spacing.y = unit(2, "mm"),
        legend.title = element_text(size = 6), legend.text = element_text(size = 5.5), legend.key.size = unit(2.6, "mm"),
        plot.title = element_text(size = 7, face = "bold", hjust = 0.5, lineheight = 0.9, margin = margin(0, 0, 2, 0)),
        plot.title.position = "plot", plot.margin = margin(2, 2, 2, 2))
ggsave("FigS5B_Pozniak_TNK_marker_dotplot.png", g, width = 78, height = 85, units = "mm", dpi = 600, bg = "white")
ggsave("FigS5B_Pozniak_TNK_marker_dotplot.pdf", g, width = 78, height = 85, units = "mm", bg = "white")
