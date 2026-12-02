# =============================================================================
# 04. NS-Forest cell-type scores in the NSCLC cohorts and odds ratios for DCB, unadjusted and adjusted for immune infiltration (Figure 5A)
#
# Input : log2tpm_{Kang,Patil,Ravi}.rds, sample_meta_DCBrelabel.csv, infiltration_scores.csv (01_cohorts_expression_and_response.R),
#         celltype_markers_6genes.tsv (03_NSForest_3_six_gene_markers.py), ../00_common/color.R
# Steps : GSVA (Gaussian kernel) of the 27 six-gene sets on each whole dataset (Kang; Patil = OAK + POPLAR, both arms; Ravi)
#         -> patients with a DCB label in the 4 anti-PD-(L)1 cohorts (SMC-KAIST, OAK atezolizumab, POPLAR atezolizumab, SU2C-MARK)
#            and the 2 docetaxel arms (OAK, POPLAR); every score and the infiltration score z-scored within cohort (cohort-arm)
#         -> anti-PD-(L)1 cohorts pooled: glm(DCB ~ z + cohort) and glm(DCB ~ z + z_infiltration + cohort);
#            docetaxel arms pooled: glm(DCB ~ z + cohort); OR per SD and Wald P of z
#         -> Figure 5A: unadjusted vs infiltration-adjusted OR; filled = P < 0.05 in the adjusted model
# Output: celltype_scores.csv, celltype_OR.csv, Fig5A_OR_scatter.png / .pdf
# Data  : patient-level inputs/outputs from OAK / POPLAR (EGA EGAS00001005013) and SU2C-MARK (dbGaP phs002822) are
#         controlled-access; they are not included in this repository and patient-level output tables must not be
#         redistributed (only aggregated results are reported).
# Tools : GSVA 2.0.7, ggplot2, ggrepel
# =============================================================================
suppressMessages({ library(GSVA); library(ggplot2); library(ggrepel) })
source("../00_common/color.R")

EXPR_DIR    <- "."                                   # log2tpm_<dataset>.rds
SAMPLE_META <- "sample_meta_DCBrelabel.csv"
INFIL       <- "infiltration_scores.csv"
MARKERS     <- "celltype_markers_6genes.tsv"
OUT_SCORES  <- "celltype_scores.csv"
OUT_OR      <- "celltype_OR.csv"
OUT_FIG     <- "Fig5A_OR_scatter"                    # .png / .pdf

mk <- read.delim(MARKERS, check.names = FALSE)
GS <- setNames(strsplit(mk$genes, ","), mk$celltype)
meta <- read.csv(SAMPLE_META, stringsAsFactors = FALSE, check.names = FALSE)
pim  <- read.csv(INFIL, stringsAsFactors = FALSE, check.names = FALSE)[, c("dataset", "sample", "immune_infiltration")]
IO <- c("Kang_NSCLC", "Ravi_NSCLC", "OAK_NSCLC_atezolizumab", "POPLAR_NSCLC_atezolizumab"); CH <- c("OAK_NSCLC_docetaxel", "POPLAR_NSCLC_docetaxel")

## ---- 1. GSVA scores per dataset -------------------------------------------------------------------------
sc <- list()
for (ds in c("Kang", "Patil", "Ravi")) {
  e <- readRDS(file.path(EXPR_DIR, paste0("log2tpm_", ds, ".rds")))$expr; gs <- lapply(GS, intersect, rownames(e))
  es <- gsva(gsvaParam(e, gs, kcdf = "Gaussian"), verbose = FALSE)
  sc[[ds]] <- data.frame(dataset = ds, sample = colnames(es), t(es[names(GS), ]), check.names = FALSE) }
S <- do.call(rbind, sc); write.csv(S, OUT_SCORES, row.names = FALSE)

## ---- 2. logistic models (cohort-adjusted), z within cohort -------------------------------------------
V <- names(GS)
d <- merge(merge(meta[, c("dataset", "sample", "cohort", "response")], S, by = c("dataset", "sample")), pim, by = c("dataset", "sample"))
d <- d[d$cohort %in% c(IO, CH) & !is.na(d$response), ]; d$cohort <- factor(d$cohort)
for (v in c(V, "immune_infiltration")) d[[paste0("z_", v)]] <- ave(d[[v]], d$cohort, FUN = function(x) as.numeric(scale(x)))
## logistic regression; z = cell-type score, zi = infiltration score (both per SD within cohort); OR and Wald P of z
F_UNADJ <- response ~ z + cohort          # anti-PD-(L)1 cohorts pooled; docetaxel arms pooled
F_ADJ   <- response ~ z + zi + cohort     # anti-PD-(L)1 cohorts pooled, adjusted for immune infiltration
fit <- function(dd, v, adj) { dd$z <- dd[[paste0("z_", v)]]; dd$zi <- dd$z_immune_infiltration
  cf <- summary(glm(if (adj) F_ADJ else F_UNADJ, data = dd, family = binomial))$coefficients["z", ]; c(OR = exp(cf[[1]]), p = cf[[4]]) }
R <- do.call(rbind, lapply(V, function(v) { x <- fit(d[d$cohort %in% IO, ], v, FALSE); y <- fit(d[d$cohort %in% IO, ], v, TRUE); ch <- fit(d[d$cohort %in% CH, ], v, FALSE)
  data.frame(label = v, OR_unadj = x[["OR"]], p_unadj = x[["p"]], OR_adj = y[["OR"]], p_adj = y[["p"]], OR_chemo = ch[["OR"]], p_chemo = ch[["p"]]) }))
R <- R[order(-R$OR_adj), ]; write.csv(R, OUT_OR, row.names = FALSE); print(R, digits = 3, row.names = FALSE)

## ---- 3. Figure 5A ---------------------------------------------------------------------------------------
R <- read.csv(OUT_OR)
R$grp <- ifelse(R$label == "CD8+T_CXCL13", "hl", ifelse(R$p_adj < 0.05, "sig", "ns"))
R$lab <- R$label
lim <- range(c(R$OR_unadj, R$OR_adj, 1)) + c(-0.03, 0.03)
p <- ggplot(R, aes(OR_unadj, OR_adj)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey70", linewidth = 0.25) +
  geom_hline(yintercept = 1, colour = "grey70", linewidth = 0.25) + geom_vline(xintercept = 1, colour = "grey70", linewidth = 0.25) +
  geom_point(data = R[R$grp == "ns", ], shape = 21, size = 1.6, fill = OR_SCATTER_COL[["ns"]], colour = "grey60", stroke = 0.25) +
  geom_point(data = R[R$grp == "sig", ], shape = 21, size = 2, fill = OR_SCATTER_COL[["sig"]], colour = "black", stroke = 0.3) +
  geom_point(data = R[R$grp == "hl", ], shape = 21, size = 2.8, fill = OR_SCATTER_COL[["highlight"]], colour = "black", stroke = 0.4) +
  geom_text_repel(aes(label = lab, fontface = ifelse(grp == "hl", "bold", "plain"), colour = grp == "ns"), size = 1.9, family = "Arial", show.legend = FALSE,
                  na.rm = TRUE, min.segment.length = 0, segment.size = 0.2, segment.colour = "grey50", box.padding = 0.35, max.overlaps = Inf, seed = 3) +
  scale_colour_manual(values = c(`TRUE` = "grey45", `FALSE` = "black"), guide = "none") +
  coord_equal(xlim = lim, ylim = lim) +
  labs(x = "Odds ratio per SD (unadjusted)", y = "Odds ratio per SD\n(adjusted for immune infiltration)") +
  annotate("text", x = lim[1], y = lim[2], hjust = 0, vjust = 1, size = 2, family = "Arial",
           label = "4 NSCLC ICI cohorts, cohort-adjusted logistic\nfilled = adjP < 0.05, after immune adjustment") +
  theme_classic(base_size = 7, base_family = "Arial") +
  theme(axis.text = element_text(colour = "black", size = 6), axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3))
ggsave(paste0(OUT_FIG, ".png"), p, width = 89, height = 89, units = "mm", dpi = 600); ggsave(paste0(OUT_FIG, ".pdf"), p, width = 89, height = 89, units = "mm", device = cairo_pdf)
