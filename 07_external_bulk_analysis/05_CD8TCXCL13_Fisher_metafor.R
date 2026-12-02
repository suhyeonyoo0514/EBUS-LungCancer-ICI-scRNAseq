# =============================================================================
# 05. CD8+T_CXCL13 score and DCB: median-split Fisher tests (Figure 5B, S9B) and per-cohort ORs with random-effects pooling (Figure 5C)
#
# Input : celltype_scores.csv (04_celltype_scores_OR.R), sample_meta_DCBrelabel.csv (01_cohorts_expression_and_response.R),
#         celltype_markers_6genes.tsv (03_NSForest_3_six_gene_markers.py), ../00_common/color.R
# Steps : patients with a DCB label in the 4 anti-PD-(L)1 cohorts and the 2 docetaxel arms
#         1. Fisher (Figure 5B, S9B): CD8+T_CXCL13 high / low = score >= / < median within each cohort-arm;
#            DCB rate high vs low, Fisher's exact test, pooled anti-PD-(L)1 cohorts and pooled docetaxel arms (5B) and per cohort (S9B)
#         2. meta-analysis (Figure 5C; all 27 cell types in the tables): score z-scored within cohort; per cohort glm(DCB ~ z),
#            log OR per SD and SE (Wald); pooled with metafor rma (FE and REML) over the anti-PD-(L)1 cohorts and, separately,
#            the docetaxel arms. Figure 5C shows the cohort ORs and the REML pooled estimates.
# Output: Fisher_pooled_CD8TCXCL13.csv, Fisher_byCohort_CD8TCXCL13.csv, cohort_OR.csv, metafor_pooled.csv,
#         Fig5B_Fisher_stackbar.png / .pdf, Fig5C_metafor_forest_CD8TCXCL13.png / .pdf, FigS9B_Fisher_stackbar_byCohort.png / .pdf
# Data  : patient-level inputs/outputs from OAK / POPLAR (EGA EGAS00001005013) and SU2C-MARK (dbGaP phs002822) are
#         controlled-access; they are not included in this repository and patient-level output tables must not be
#         redistributed (only aggregated results are reported).
# Tools : metafor 5.0-1, ggplot2
# =============================================================================
suppressMessages({ library(metafor); library(ggplot2) })
source("../00_common/color.R")

SCORES          <- "celltype_scores.csv"
SAMPLE_META     <- "sample_meta_DCBrelabel.csv"
MARKERS         <- "celltype_markers_6genes.tsv"
OUT_FISHER      <- "Fisher_pooled_CD8TCXCL13.csv"
OUT_FISHER_COH  <- "Fisher_byCohort_CD8TCXCL13.csv"
OUT_COHORT_OR   <- "cohort_OR.csv"
OUT_POOLED      <- "metafor_pooled.csv"
OUT_FIG_B       <- "Fig5B_Fisher_stackbar"                 # .png / .pdf
OUT_FIG_C       <- "Fig5C_metafor_forest_CD8TCXCL13"       # .png / .pdf
OUT_FIG_S9B     <- "FigS9B_Fisher_stackbar_byCohort"       # .png / .pdf

S <- read.csv(SCORES, check.names = FALSE)
meta <- read.csv(SAMPLE_META, stringsAsFactors = FALSE, check.names = FALSE)
SIGS <- read.delim(MARKERS, check.names = FALSE)$celltype; MAIN <- "CD8+T_CXCL13"
IO <- c("Kang_NSCLC", "OAK_NSCLC_atezolizumab", "POPLAR_NSCLC_atezolizumab", "Ravi_NSCLC"); CH <- c("OAK_NSCLC_docetaxel", "POPLAR_NSCLC_docetaxel")

## ---- 1a. Fisher, pooled anti-PD-(L)1 cohorts vs pooled docetaxel arms --------------------------------
d <- merge(meta[, c("dataset", "sample", "cohort", "response")], S[, c("dataset", "sample", "CD8+T_CXCL13")], by = c("dataset", "sample"))
d <- d[d$cohort %in% c(IO, CH) & !is.na(d$response), ]
d$grp <- factor(ave(d$`CD8+T_CXCL13`, d$cohort, FUN = function(x) x >= median(x)) == 1, c(TRUE, FALSE), c("High", "Low"))
d$arm <- ifelse(d$cohort %in% IO, "Anti-PD-(L)1 (pooled 4)", "Docetaxel (pooled 2)")
R <- do.call(rbind, lapply(split(d, d$arm), function(x) { t <- table(x$grp, factor(x$response, c(1, 0))); f <- fisher.test(t)
  data.frame(arm = x$arm[1], n_high = sum(t[1, ]), DCB_high = t[1, 1], n_low = sum(t[2, ]), DCB_low = t[2, 1],
             pct_high = 100 * t[1, 1] / sum(t[1, ]), pct_low = 100 * t[2, 1] / sum(t[2, ]), OR = f$estimate, lo = f$conf.int[1], hi = f$conf.int[2], p = f$p.value) }))
print(R, digits = 3, row.names = FALSE); write.csv(R, OUT_FISHER, row.names = FALSE)

## ---- 1b. Figure 5B ----------------------------------------------------------------------------------
R <- read.csv(OUT_FISHER)
R$arm <- factor(ifelse(grepl("Anti", R$arm), "Anti-PD-(L)1\n(4 cohorts)", "Docetaxel\n(OAK + POPLAR)"), c("Anti-PD-(L)1\n(4 cohorts)", "Docetaxel\n(OAK + POPLAR)"))
b <- do.call(rbind, lapply(seq_len(nrow(R)), function(i) with(R[i, ], data.frame(arm = arm, grp = rep(c("High", "Low"), each = 2),
  resp = rep(c("DCB", "NDB"), 2), n = c(DCB_high, n_high - DCB_high, DCB_low, n_low - DCB_low), N = rep(c(n_high, n_low), each = 2)))))
b$pct <- 100 * b$n / b$N; b$grp <- factor(b$grp, c("Low", "High")); b$resp <- factor(b$resp, c("NDB", "DCB"))
b$y <- ifelse(b$resp == "DCB", b$pct / 2, 100 - b$pct / 2)
fp <- function(p) ifelse(p < 0.001, sprintf("P = %.1e", p), sprintf("P = %.2f", p))
pv <- data.frame(arm = R$arm, txt = paste0("Fisher ", fp(R$p)))
p <- ggplot(b, aes(grp, pct, fill = resp)) +
  geom_col(width = 0.7, colour = "black", linewidth = 0.25) +
  geom_text(aes(y = y, label = n), colour = "white", size = 2.2, family = "Arial") +
  geom_text(data = b[b$resp == "DCB", ], aes(y = 103, label = paste0("n=", N)), size = 2, family = "Arial") +
  geom_text(data = pv, aes(x = 1.5, y = 113, label = txt), inherit.aes = FALSE, size = 2.2, family = "Arial") +
  facet_wrap(~arm) + scale_fill_manual(values = DCB_COL, name = NULL, breaks = c("DCB", "NDB")) +
  scale_y_continuous(breaks = seq(0, 100, 25), limits = c(0, 116), expand = c(0, 0)) +
  labs(x = "CD8+T_CXCL13 score", y = "Patients (%)") +
  theme_classic(base_size = 7, base_family = "Arial") +
  theme(axis.text = element_text(colour = "black"), strip.background = element_blank(), strip.text = element_text(face = "bold"),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3), legend.key.size = unit(3, "mm"))
ggsave(paste0(OUT_FIG_B, ".png"), p, width = 70, height = 60, units = "mm", dpi = 600); ggsave(paste0(OUT_FIG_B, ".pdf"), p, width = 70, height = 60, units = "mm", device = cairo_pdf)

## ---- 1c. Fisher per cohort and Figure S9B (same samples, scores and median split as 1a) ----------------
CO <- c(Kang_NSCLC = "SMC-KAIST", OAK_NSCLC_atezolizumab = "OAK", POPLAR_NSCLC_atezolizumab = "POPLAR", Ravi_NSCLC = "SU2C-MARK", OAK_NSCLC_docetaxel = "OAK", POPLAR_NSCLC_docetaxel = "POPLAR")
d <- merge(meta[, c("dataset", "sample", "cohort", "response")], S[, c("dataset", "sample", "CD8+T_CXCL13")], by = c("dataset", "sample"))
d <- d[d$cohort %in% names(CO) & !is.na(d$response), ]
d$grp <- factor(ifelse(ave(d$`CD8+T_CXCL13`, d$cohort, FUN = function(x) x >= median(x)) == 1, "High", "Low"), c("Low", "High"))
St <- do.call(rbind, lapply(names(CO), function(co) { x <- d[d$cohort == co, ]; t <- table(x$grp, factor(x$response, c(1, 0))); f <- fisher.test(t)
  data.frame(cohort = co, label = CO[co], arm = ifelse(grepl("docetaxel", co), "Docetaxel", "Anti-PD-(L)1"), n_low = sum(t["Low", ]), n_high = sum(t["High", ]),
             DCB_low = t["Low", "1"], DCB_high = t["High", "1"], OR_high_vs_low = 1 / unname(f$estimate), p = f$p.value) }))
write.csv(St, OUT_FISHER_COH, row.names = FALSE); print(St, digits = 3, row.names = FALSE)
B <- do.call(rbind, lapply(seq_len(nrow(St)), function(i) { s <- St[i, ]
  data.frame(cohort = s$cohort, grp = rep(c("Low", "High"), each = 2), resp = rep(c("DCB", "NDB"), 2),
             n = c(s$DCB_low, s$n_low - s$DCB_low, s$DCB_high, s$n_high - s$DCB_high), tot = rep(c(s$n_low, s$n_high), each = 2)) }))
B$pct <- 100 * B$n / B$tot; B$grp <- factor(B$grp, c("Low", "High")); B$resp <- factor(B$resp, c("NDB", "DCB"))
St$strip <- sprintf("%s\n%s\nFisher P = %s", St$arm, St$label, ifelse(St$p < 0.001, sprintf("%.0e", St$p), sprintf("%.3f", St$p)))
B$strip <- factor(St$strip[match(B$cohort, St$cohort)], St$strip)
p <- ggplot(B, aes(grp, pct, fill = resp)) + geom_col(width = 0.75, colour = "black", linewidth = 0.2) +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5), colour = "white", size = 2, family = "Arial") +
  geom_text(data = unique(B[, c("strip", "grp", "tot")]), aes(grp, 103, label = sprintf("n=%d", tot)), inherit.aes = FALSE, size = 1.9, family = "Arial") +
  facet_wrap(~strip, nrow = 1) + scale_fill_manual(values = DCB_COL, breaks = c("DCB", "NDB"), name = NULL) +
  scale_y_continuous(limits = c(0, 107), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = "CD8+T_CXCL13 score", y = "Patients (%)") +
  theme_classic(base_size = 7, base_family = "Arial") +
  theme(axis.text = element_text(colour = "black"), strip.background = element_blank(), strip.text = element_text(size = 6.5, face = "bold"),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3), legend.key.size = unit(3, "mm"), panel.spacing = unit(2.5, "mm"))
ggsave(paste0(OUT_FIG_S9B, ".png"), p, width = 165, height = 60, units = "mm", dpi = 600, bg = "white"); ggsave(paste0(OUT_FIG_S9B, ".pdf"), p, width = 165, height = 60, units = "mm", device = cairo_pdf, bg = "white")

## ---- 2a. per-cohort OR and metafor pooling (all 27 cell types) ------------------------------------------
dr <- merge(meta[, c("dataset", "sample", "cohort", "response")], S, by = c("dataset", "sample")); dr <- dr[dr$cohort %in% c(IO, CH) & !is.na(dr$response), ]
for (k in SIGS) dr[[paste0("z_", k)]] <- ave(dr[[k]], dr$cohort, FUN = function(x) as.numeric(scale(x)))
F_COHORT <- response ~ z     # per cohort logistic regression, z = score per SD; yi = log OR, sei = SE (Wald)
## pooling: rma(yi, sei) with method = "FE" (fixed effect) and "REML" (random effects), separately for anti-PD-(L)1 cohorts and docetaxel arms
A <- do.call(rbind, lapply(SIGS, function(k) do.call(rbind, lapply(c(IO, CH), function(c) { x <- dr[dr$cohort == c, ]; x$z <- x[[paste0("z_", k)]]
  cf <- summary(glm(F_COHORT, data = x, family = binomial))$coefficients["z", ]
  data.frame(signature = k, cohort = c, n_DCB = sum(x$response == 1), n_NDB = sum(x$response == 0), yi = cf[[1]], sei = cf[[2]], p = cf[[4]]) }))))
A$OR <- exp(A$yi); A$lo <- exp(A$yi - 1.96 * A$sei); A$hi <- exp(A$yi + 1.96 * A$sei)
PO <- do.call(rbind, lapply(SIGS, function(k) do.call(rbind, lapply(list(IO = IO, docetaxel = CH), function(cs) { x <- A[A$signature == k & A$cohort %in% cs, ]
  fe <- rma(yi, sei = sei, data = x, method = "FE"); re <- rma(yi, sei = sei, data = x, method = "REML")
  data.frame(signature = k, arms = if (identical(cs, IO)) "IO" else "docetaxel", k = nrow(x), FE_OR = exp(fe$b[1]), FE_lo = exp(fe$ci.lb), FE_hi = exp(fe$ci.ub), FE_p = fe$pval,
             RE_OR = exp(re$b[1]), RE_lo = exp(re$ci.lb), RE_hi = exp(re$ci.ub), RE_p = re$pval, I2 = re$I2) }))))
write.csv(A, OUT_COHORT_OR, row.names = FALSE); write.csv(PO, OUT_POOLED, row.names = FALSE)
pp <- PO[PO$arms == "IO", ]; pp <- pp[order(-pp$RE_OR), ]; print(pp[, c("signature", "RE_OR", "RE_lo", "RE_hi", "RE_p", "I2")], digits = 3, row.names = FALSE)

## ---- 2b. Figure 5C (cohort ORs; REML pooled estimates) -------------------------------------------------
SIG <- MAIN
co <- read.csv(OUT_COHORT_OR); co <- co[co$signature == SIG, ]
po <- read.csv(OUT_POOLED); po <- po[po$signature == SIG, ]
nm <- c(Kang_NSCLC = "SMC-KAIST", OAK_NSCLC_atezolizumab = "OAK atezolizumab", POPLAR_NSCLC_atezolizumab = "POPLAR atezolizumab",
        Ravi_NSCLC = "SU2C-MARK", OAK_NSCLC_docetaxel = "OAK docetaxel", POPLAR_NSCLC_docetaxel = "POPLAR docetaxel")
co <- co[match(names(nm), co$cohort), ]
fp <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), sprintf("%.3f", p))
ci <- function(o, l, h) sprintf("%.2f (%.2f–%.2f)", o, l, h)
io <- po[po$arms == "IO", ]; dc <- po[po$arms == "docetaxel", ]
# rows (top to bottom): header IO, 4 IO cohorts, pooled IO, header doc, 2 doc cohorts, pooled doc
rows <- data.frame(
  lab  = c("Anti-PD-(L)1", paste0("  ", nm[1:4]), sprintf("  Pooled (I² = %.0f%%)", io$I2), "Docetaxel", paste0("  ", nm[5:6]), sprintf("  Pooled (I² = %.0f%%)", dc$I2)),
  n    = c("", sprintf("%d/%d", co$n_DCB[1:4], co$n_NDB[1:4]), "", "", sprintf("%d/%d", co$n_DCB[5:6], co$n_NDB[5:6]), ""),
  OR   = c(NA, co$OR[1:4], io$RE_OR, NA, co$OR[5:6], dc$RE_OR),
  lo   = c(NA, co$lo[1:4], io$RE_lo, NA, co$lo[5:6], dc$RE_lo),
  hi   = c(NA, co$hi[1:4], io$RE_hi, NA, co$hi[5:6], dc$RE_hi),
  p    = c(NA, co$p[1:4], io$RE_p, NA, co$p[5:6], dc$RE_p),
  w    = c(NA, 1 / co$sei[1:4]^2, NA, NA, 1 / co$sei[5:6]^2, NA),
  kind = c("head", rep("study", 4), "pool", "head", rep("study", 2), "pool"))
rows$y <- rev(seq_len(nrow(rows))); rows$y[rows$kind == "head" & rows$lab == "Docetaxel"] <- rows$y[rows$lab == "Docetaxel"]
rows$col <- ifelse(seq_len(nrow(rows)) <= 6, "black", "grey55")
rows$txt <- ifelse(is.na(rows$OR), "", ci(rows$OR, rows$lo, rows$hi)); rows$ptxt <- ifelse(is.na(rows$p), "", fp(rows$p))
X0 <- 0.5; X1 <- 3.5; xl <- -2.9; xn <- -0.25; xc <- 4.05; xp <- 5.85
st <- rows[rows$kind == "study", ]; pl <- rows[rows$kind == "pool", ]
dia <- do.call(rbind, lapply(seq_len(nrow(pl)), function(i) data.frame(g = i, col = pl$col[i],
  x = c(pl$lo[i], pl$OR[i], pl$hi[i], pl$OR[i]), y = pl$y[i] + c(0, 0.28, 0, -0.28))))
top <- max(rows$y) + 1
p <- ggplot() +
  annotate("segment", x = 1, xend = 1, y = 0.4, yend = top - 0.5, linetype = 2, linewidth = 0.25, colour = "grey50") +
  geom_errorbar(data = st, aes(xmin = lo, xmax = hi, y = y), width = 0, orientation = "y", linewidth = 0.35, colour = st$col) +
  geom_point(data = st, aes(OR, y, size = w), shape = 15, colour = st$col) +
  geom_polygon(data = dia, aes(x, y, group = g), fill = dia$col[match(dia$g, dia$g)], colour = NA) +
  geom_text(data = rows, aes(xl, y, label = lab, fontface = ifelse(kind == "head", "bold", ifelse(kind == "pool", "bold", "plain"))), hjust = 0, size = 2.3, family = "Arial") +
  geom_text(data = rows, aes(xn, y, label = n), hjust = 1, size = 2.3, family = "Arial") +
  geom_text(data = rows, aes(xc, y, label = txt), hjust = 0, size = 2.3, family = "Arial") +
  geom_text(data = rows, aes(xp, y, label = ptxt), hjust = 0, size = 2.3, family = "Arial") +
  annotate("text", x = c(xl, xn, xc, xp), y = top, label = c("Cohort", "DCB/NDB", "OR (95% CI)", "P"), hjust = c(0, 1, 0, 0), fontface = "bold", size = 2.3, family = "Arial") +
  annotate("segment", x = xl, xend = 6.5, y = top - 0.5, yend = top - 0.5, linewidth = 0.3) +
  annotate("segment", x = X0, xend = X1, y = 0.4, yend = 0.4, linewidth = 0.3) +
  annotate("segment", x = seq(X0, X1, 0.5), xend = seq(X0, X1, 0.5), y = 0.4, yend = 0.25, linewidth = 0.3) +
  annotate("text", x = seq(X0, X1, 0.5), y = 0, label = seq(X0, X1, 0.5), size = 2.1, family = "Arial") +
  annotate("text", x = (X0 + X1) / 2, y = -1.5, label = "OR per SD of CD8+T_CXCL13 score (DCB vs NDB)", size = 2.3, family = "Arial") +
  annotate("text", x = c(0.95, 1.05), y = -0.6, label = c("← NDB", "DCB →"), hjust = c(1, 0), size = 2.1, family = "Arial", colour = DCB_COL[c("NDB", "DCB")]) +
  scale_size_continuous(range = c(1.3, 2.8), guide = "none") +
  coord_cartesian(xlim = c(xl, 6.5), ylim = c(-1.8, top), clip = "off") + theme_void(base_family = "Arial") +
  theme(plot.margin = margin(4, 4, 4, 4))
ggsave(paste0(OUT_FIG_C, ".png"), p, width = 140, height = 62, units = "mm", dpi = 600); ggsave(paste0(OUT_FIG_C, ".pdf"), p, width = 140, height = 62, units = "mm", device = cairo_pdf)
