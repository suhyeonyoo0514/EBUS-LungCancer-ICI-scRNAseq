# =============================================================================
# 07. MP scores of malignant cells and comparison between DCB and NDB samples (Figure S3B)
#
# Input : TUMOR_RDS (02_cnv_score_and_malignant_classification.R), RES_DIR/MP_result.rds (05_metaprograms.R),
#         SAMPLE_TABLE (04_nmf.R: samples used for NMF; columns sample, Hist2, DCB = DCB / NDB)
# Steps : UCell score of the top 50 genes of each MP in each malignant cell (Core samples of the NMF)
#         -> per-sample mean
#         -> DCB vs NDB: two-sided Wilcoxon rank-sum test within each histology (NSCLC, SCLC) and with both histologies pooled
# Output: MP_scores_per_sample_UCell.csv, MP_score_DCB_tests.csv, MP_score_DCB_boxplot.png / .pdf
# Tools : UCell, Seurat 5, ggplot2
# =============================================================================
library(Seurat)
library(UCell)
library(ggplot2)
library(reshape2)
source("../00_common/color.R")

TUMOR_RDS    <- "tumor_only.rds"
RES_DIR      <- "nmf_results"
SAMPLE_TABLE <- "sample_meta_used.rds"
OUT_SCORE    <- "MP_scores_per_sample_UCell.csv"
OUT_TEST     <- "MP_score_DCB_tests.csv"
OUT_FIG      <- "MP_score_DCB_boxplot"          # .png / .pdf

set.seed(1)
MP_LAB <- c(MP_1 = "MP1 Cell cycle (G2M)", MP_2 = "MP2 AP-1 / NF-κB stress", MP_3 = "MP3 Cell junction / lncRNA", MP_4 = "MP4 OXPHOS",
            MP_5 = "MP5 Stressed hypoxia", MP_6 = "MP6 APM / ER", MP_7 = "MP7 DNA replication", MP_8 = "MP8 Neuronal")

## ---- 1. UCell scores -> per-sample mean -------------------------------------------------------------
res <- readRDS(file.path(RES_DIR, "MP_result.rds"))
mp_names <- names(res$MP_list)
meta <- readRDS(SAMPLE_TABLE)[, c("sample", "Hist2", "DCB")]

s <- readRDS(TUMOR_RDS)
DefaultAssay(s) <- "RNA"; s <- tryCatch(JoinLayers(s), error = function(e) s)
s <- subset(s, subset = Analysis_status == "Core" & orig.ident %in% meta$sample)
g_obj <- rownames(s); names(g_obj) <- toupper(g_obj)
mp_genes <- lapply(res$MP_list, function(gl) unname(g_obj[toupper(gl)]))
mp_genes <- lapply(mp_genes, function(x) x[!is.na(x)]); names(mp_genes) <- mp_names

s <- AddModuleScore_UCell(s, features = mp_genes, ncores = 1)
uc <- s@meta.data[, paste0(mp_names, "_UCell")]; colnames(uc) <- mp_names
pb <- merge(meta, aggregate(as.data.frame(uc), by = list(sample = as.character(s$orig.ident)), FUN = mean), by = "sample")
write.csv(pb, OUT_SCORE, row.names = FALSE)

## ---- 2. DCB vs NDB: Wilcoxon within each histology and pooled ----------------------------------------
long <- melt(pb[, c("sample", "Hist2", "DCB", names(MP_LAB))], id.vars = c("sample", "Hist2", "DCB"), variable.name = "MP", value.name = "score")
long$MP <- factor(MP_LAB[as.character(long$MP)], levels = MP_LAB); long$Hist2 <- factor(long$Hist2, c("NSCLC", "SCLC")); long$DCB <- factor(long$DCB, c("DCB", "NDB"))

DW <- 0.7; OFF <- DW / 4   # dodge width -> box centres at x -/+ OFF
tst <- do.call(rbind, lapply(levels(long$MP), function(mp) { d <- long[long$MP == mp, ]; rng <- diff(range(d$score)); ymx <- max(d$score)
  w  <- sapply(levels(d$Hist2), function(h) suppressWarnings(wilcox.test(score ~ DCB, data = d[d$Hist2 == h, ])$p.value))
  pp <- suppressWarnings(wilcox.test(score ~ DCB, data = d)$p.value)          # both histologies pooled
  data.frame(MP = mp, Hist2 = levels(d$Hist2), P_wilcox = unname(w), P_pooled = pp, ymax = ymx, rng = rng) }))
write.csv(tst[, c("MP", "Hist2", "P_wilcox", "P_pooled")], OUT_TEST, row.names = FALSE)

## ---- 3. Figure S3B ------------------------------------------------------------------------------------
tst$MP <- factor(tst$MP, levels = MP_LAB); tst$x <- match(tst$Hist2, c("NSCLC", "SCLC")); tst$yb <- tst$ymax + 0.08 * tst$rng; tst$tk <- 0.03 * tst$rng
tst$lab  <- ifelse(tst$P_wilcox < 0.001, "P < 0.001", sprintf("P = %.2f", tst$P_wilcox)); tst$bold <- ifelse(tst$P_wilcox < 0.05, "bold", "plain")
pool <- unique(tst[, c("MP", "P_pooled", "ymax", "rng")]); pool$lab <- sprintf("pooled P = %.2f", pool$P_pooled); pool$bold <- ifelse(pool$P_pooled < 0.05, "bold.italic", "italic")

TH <- theme_classic(base_size = 7, base_family = "Arial") + theme(axis.text = element_text(colour = "black", size = 6.5), axis.title.y = element_text(size = 7),
  strip.background = element_blank(), strip.text = element_text(size = 7, face = "bold", hjust = 0), panel.spacing.x = unit(2.5, "mm"), panel.spacing.y = unit(1.5, "mm"),
  legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(size = 6.5), legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
  axis.line = element_line(linewidth = 0.35), axis.ticks = element_line(linewidth = 0.35), plot.margin = margin(2, 3, 1, 2))
gp <- ggplot(long, aes(Hist2, score, colour = DCB)) +
  geom_boxplot(position = position_dodge(DW), width = 0.55, outlier.shape = NA, fill = NA, linewidth = 0.3) +
  geom_point(aes(group = DCB), position = position_jitterdodge(jitter.width = 0.12, dodge.width = DW, seed = 1), size = 1.1, stroke = 0.3) +
  geom_segment(data = tst, aes(x = x - OFF, xend = x + OFF, y = yb, yend = yb), inherit.aes = FALSE, linewidth = 0.3, colour = "grey30") +
  geom_segment(data = tst, aes(x = x - OFF, xend = x - OFF, y = yb, yend = yb - tk), inherit.aes = FALSE, linewidth = 0.3, colour = "grey30") +
  geom_segment(data = tst, aes(x = x + OFF, xend = x + OFF, y = yb, yend = yb - tk), inherit.aes = FALSE, linewidth = 0.3, colour = "grey30") +
  geom_text(data = tst, aes(x = x, y = yb + 0.04 * rng, label = lab, fontface = bold), inherit.aes = FALSE, size = 6 / .pt, colour = "black", vjust = 0, family = "Arial") +
  geom_text(data = pool, aes(x = 1.5, y = ymax + 0.33 * rng, label = lab, fontface = bold), inherit.aes = FALSE, size = 6 / .pt, colour = "grey30", hjust = 0.5, vjust = 1, family = "Arial") +
  facet_wrap(~ MP, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = DCB_COL) + scale_x_discrete(expand = expansion(add = 0.55)) + scale_y_continuous(expand = expansion(mult = c(0.08, 0.22))) +
  labs(x = NULL, y = "Per-sample mean MP score (UCell)") + TH
for (dev in c("png", "pdf")) ggsave(paste0(OUT_FIG, ".", dev), gp, width = 4.3, height = 7, dpi = 600, bg = "white",
                                    device = if (dev == "png") ragg::agg_png else cairo_pdf)
