# =============================================================================
# 07. OAK: CD8+T_CXCL13 score vs established biomarkers, subgroup consistency (Figure 5E) and nested multivariable Cox (Figure S9D)
#
# Input : log2tpm_Patil.rds (01_cohorts_expression_and_response.R), OAK raw counts (OAK_COUNTS), sample sheet (PATIL_SS),
#         OAK clinical table (OAK_CLIN: ACTARM, HIST, TP53_status, tTMB, PDL1_TC_22C3, OS/PFS_MONTHS, OS/PFS_CENSOR),
#         signatures.R (CD8_TCXCL13_GENES, LNS_GENES), ../00_common/color.R
# Steps : 1. LNS: OAK counts -> log2(CPM + 1) (library size = column sum; all-zero genes dropped) -> GSVA (Gaussian kernel) of LNS_GENES
#         2. CD8+T_CXCL13: GSVA (Gaussian kernel) of the six genes on the whole Patil dataset (log2 TPM; OAK + POPLAR)
#            -> OAK patients with squamous / non-squamous histology; high / low = score >= / < median within these patients (both arms)
#         3. binary variables: CD8+T_CXCL13 high, squamous histology, TP53 mutant, TMB >= 16, PD-L1 TC >= 50%, PD-L1 TC >= 1% (22C3),
#            LNS high (>= median within OAK); missing / not evaluated = NA (dropped per variable)
#            A (biomarkers): per arm, univariable Cox (variable positive vs negative) + variable x arm interaction P
#            B (subgroups, Figure 5E): CD8+T_CXCL13 high vs low HR per arm within each level of the other variables + score x arm interaction P
#         4. nested multivariable Cox per arm (complete cases at each step): CD8 high; + histology; + TMB; + PD-L1 TC >= 1%;
#            score x arm interaction with the same covariates in both arms combined (Figure S9D: PFS)
#         endpoints OS and PFS (months); Figure 5E shows PFS
# Output: OAK_LNS_GSVA.csv, OAK_interaction_A_biomarkers.csv, OAK_interaction_B_subgroups.csv, OAK_multivariable_Cox.csv,
#         OAK_nested_interaction.csv, Fig5E_OAK_subgroups_PFS.png / .pdf, FigS9D_OAK_nested_adjustment_PFS.png / .pdf
# Data  : patient-level inputs/outputs from OAK / POPLAR (EGA EGAS00001005013) and SU2C-MARK (dbGaP phs002822) are
#         controlled-access; they are not included in this repository and patient-level output tables must not be
#         redistributed (only aggregated results are reported).
# Tools : GSVA 2.0.7, survival, metafor 5.0-1 (forest drawing only), ComplexHeatmap, circlize
# =============================================================================
suppressMessages({ library(GSVA); library(survival); library(metafor); library(ComplexHeatmap); library(circlize) })
source("signatures.R")
source("../00_common/color.R")

PATIL_EXPR  <- "log2tpm_Patil.rds"
## OAK / POPLAR inputs (controlled, EGA EGAS00001005013): placeholder file names; set to the files of your EGA release
OAK_COUNTS  <- "OAK_counts.csv"
PATIL_SS    <- "OAK_POPLAR_sample_sheet.csv"
OAK_CLIN    <- "OAK_clinical.rds"
OUT_LNS     <- "OAK_LNS_GSVA.csv"
OUT_A       <- "OAK_interaction_A_biomarkers.csv"
OUT_B       <- "OAK_interaction_B_subgroups.csv"
OUT_MV      <- "OAK_multivariable_Cox.csv"
OUT_NESTED  <- "OAK_nested_interaction.csv"
OUT_FIG_E   <- "Fig5E_OAK_subgroups_PFS"                 # .png / .pdf
OUT_FIG_S9D <- "FigS9D_OAK_nested_adjustment_PFS"        # .png / .pdf

## ---- 1. LNS score (OAK, log2 CPM) ------------------------------------------------------------------------
raw <- as.matrix(read.csv(OAK_COUNTS, row.names = 1, check.names = FALSE))
lcpm <- log2(t(t(raw) / colSums(raw)) * 1e6 + 1)
lcpm <- lcpm[rowSums(raw) > 0, ]
gv <- as.data.frame(t(gsva(gsvaParam(exprData = lcpm, geneSets = list(LNS = LNS_GENES), kcdf = "Gaussian"), verbose = TRUE)))
gv$sample <- rownames(gv)
write.csv(gv[, c("sample", "LNS")], OUT_LNS, row.names = FALSE)

## ---- 2. CD8+T_CXCL13 score (Patil log2 TPM), OAK patients -----------------------------------------------------
e <- readRDS(PATIL_EXPR)$expr; gs <- lapply(list(g6 = CD8_TCXCL13_GENES), intersect, rownames(e)); print(lengths(gs))
s0 <- gsva(gsvaParam(e, gs, kcdf = "Gaussian"), verbose = FALSE)
SIG <- c(g6 = "CD8+T_CXCL13")
sc <- data.frame(sample = colnames(s0), g6 = s0["g6", ])
ss <- read.csv(PATIL_SS)
sc$key <- substr(ss$subjectId[match(sc$sample, ss$alias)], 1, 14)
cl <- readRDS(OAK_CLIN); cl$key <- substr(cl$trunc_anonymized_patient_id, 1, 14)
oak <- merge(sc, cl, by = "key"); oak <- oak[oak$HIST %in% c("NON-SQUAMOUS", "SQUAMOUS"), ]
oak$Hist <- factor(ifelse(oak$HIST == "SQUAMOUS", "Squamous", "Non-squamous"), c("Non-squamous", "Squamous"))
oak$ARM <- factor(ifelse(oak$ACTARM == "MPDL3280A", "Atezolizumab", "Docetaxel"), c("Atezolizumab", "Docetaxel"))
for (k in names(SIG)) oak[[paste0(k, "_grp")]] <- factor(ifelse(oak[[k]] >= median(oak[[k]]), "High", "Low"), c("Low", "High"))
cat("oak n =", nrow(oak), "\n")

## ---- 3. binary variables, A (biomarkers) and B (subgroups) ------------------------------------------------
oak$TMBgrp <- factor(ifelse(oak$tTMB == ">=16", "High", ifelse(oak$tTMB == "<16", "Low", NA)), c("Low", "High"))
oak$PDL50 <- factor(ifelse(is.na(oak$PDL1_TC_22C3), NA, ifelse(oak$PDL1_TC_22C3 == "[50,100]", "High", "Low")), c("Low", "High"))
oak$PDL1  <- factor(ifelse(is.na(oak$PDL1_TC_22C3), NA, ifelse(oak$PDL1_TC_22C3 == "[0,1)", "<1%", ">=1%")), c("<1%", ">=1%"))
lns <- read.csv(OUT_LNS)
oak$LNS <- lns$LNS[match(oak$sample, lns$sample)]
lv <- function(x, pos, neg) factor(ifelse(is.na(x), NA, ifelse(x, pos, neg)), c(neg, pos))
oak$V_sig  <- oak$g6_grp
oak$V_hist <- lv(oak$Hist == "Squamous", "Squamous", "Non-squamous")
oak$V_tp53 <- lv(ifelse(oak$TP53_status %in% c("MUT", "WT"), oak$TP53_status == "MUT", NA), "MUT", "WT")
oak$V_tmb  <- oak$TMBgrp
oak$V_pd50 <- oak$PDL50
oak$V_pd1  <- lv(oak$PDL1 == ">=1%", ">=1%", "<1%")
oak$V_lns  <- lv(oak$LNS >= median(oak$LNS, na.rm = TRUE), "High", "Low")
VARS <- c(V_sig = "CD8+T_CXCL13 high", V_hist = "Squamous histology", V_tp53 = "TP53 mutant", V_tmb = "TMB ≥16",
          V_pd50 = "PD-L1 TC ≥50%", V_pd1 = "PD-L1 TC ≥1%", V_lns = "LNS high")
## Cox models; left-hand side Surv(<EP>_MONTHS, <EP>_CENSOR), EP = OS or PFS (CENSOR 1 = event)
##   A (biomarkers), per arm:          Surv ~ V                   V = each variable in VARS (positive vs negative)
##   A, interaction P (both arms):     Surv ~ V * ARM
##   B (subgroups), per arm:           Surv ~ g6_grp              within each level of each subgroup variable
##   B, interaction P (both arms):     Surv ~ g6_grp * ARM
##   nested multivariable, per arm:    Surv ~ fm[[model]]         (Figure S9D)
##   nested interaction P (both arms): Surv ~ fm_int[[model]]
cox_f <- function(ep, rhs) as.formula(sprintf("Surv(%s_MONTHS, %s_CENSOR) ~ %s", ep, ep, rhs))
cx <- function(f, d) { s <- summary(coxph(f, data = d)); c(HR = s$conf.int[1, 1], lo = s$conf.int[1, 3], hi = s$conf.int[1, 4], p = s$coefficients[1, 5]) }
pint <- function(v, ep, d) { c <- summary(coxph(cox_f(ep, paste(v, "* ARM")), d))$coefficients; c[grep(":", rownames(c)), 5] }
A <- do.call(rbind, lapply(c("OS", "PFS"), function(ep) do.call(rbind, lapply(names(VARS), function(v) { d <- oak[!is.na(oak[[v]]), ]
  r <- do.call(rbind, lapply(levels(d$ARM), function(a) { x <- d[d$ARM == a, ]
    data.frame(endpoint = ep, variable = VARS[[v]], arm = a, n = nrow(x), n_pos = sum(x[[v]] == levels(x[[v]])[2]),
               t(cx(cox_f(ep, v), x))) }))
  r$P_interaction <- pint(v, ep, d); r }))))
SUB <- setdiff(names(VARS), "V_sig")
B <- do.call(rbind, lapply(c("OS", "PFS"), function(ep) do.call(rbind, lapply(SUB, function(v) do.call(rbind, lapply(levels(oak[[v]]), function(l) {
  d <- oak[!is.na(oak[[v]]) & oak[[v]] == l, ]
  r <- do.call(rbind, lapply(levels(d$ARM), function(a) { x <- d[d$ARM == a, ]
    data.frame(endpoint = ep, subgroup = sub(" high$| mutant$| histology$| ≥.*$", "", VARS[[v]]), level = l, arm = a, n = nrow(x),
               t(cx(cox_f(ep, "g6_grp"), x))) }))
  r$P_interaction <- pint("g6_grp", ep, d); r }))))))
B$subgroup[B$subgroup == "Squamous"] <- "Histology"
print(A, digits = 3, row.names = FALSE); print(B, digits = 3, row.names = FALSE)
write.csv(A, OUT_A, row.names = FALSE); write.csv(B, OUT_B, row.names = FALSE)

## ---- 4. nested multivariable Cox per arm and score x arm interaction ------------------------------------------
TERMS <- c(V_sigHigh = "CD8+T_CXCL13 high", V_histSquamous = "Squamous histology", `V_pd1>=1%` = "PD-L1 TC ≥1%", V_tmbHigh = "TMB ≥16")
fm <- list(seq1_uni           = "V_sig",                         # complete cases at each step
           seq2_hist          = "V_sig + V_hist",
           seq3_hist_TMB      = "V_sig + V_hist + V_tmb",
           seq4_hist_TMB_PDL1 = "V_sig + V_hist + V_tmb + V_pd1")
fm_int <- list(seq1_uni           = "V_sig * ARM",                 # same adjustment sets, both arms, V_sig x ARM interaction
               seq2_hist          = "V_sig * ARM + V_hist",
               seq3_hist_TMB      = "V_sig * ARM + V_hist + V_tmb",
               seq4_hist_TMB_PDL1 = "V_sig * ARM + V_hist + V_tmb + V_pd1")
R <- do.call(rbind, lapply(c("OS", "PFS"), function(ep) do.call(rbind, lapply(levels(oak$ARM), function(a) do.call(rbind, lapply(names(fm), function(mn) {
  d <- oak[oak$ARM == a, ]; f <- cox_f(ep, fm[[mn]]); s <- summary(coxph(f, data = d))
  data.frame(endpoint = ep, arm = a, model = mn, n = s$n, events = s$nevent, term = rownames(s$conf.int), label = TERMS[rownames(s$conf.int)],
             HR = s$conf.int[, 1], lo = s$conf.int[, 3], hi = s$conf.int[, 4], p = s$coefficients[, 5]) }))))))
rownames(R) <- NULL; write.csv(R, OUT_MV, row.names = FALSE)
print(R[R$term == "V_sigHigh", -c(6)], digits = 3, row.names = FALSE)
NM <- names(fm)
PI <- do.call(rbind, lapply(c("OS", "PFS"), function(ep) do.call(rbind, lapply(NM, function(mn) {
  f <- cox_f(ep, fm_int[[mn]])
  c <- summary(coxph(f, data = oak))$coefficients; data.frame(endpoint = ep, model = mn, p_int = c[grep(":", rownames(c)), 5]) }))))
write.csv(PI, OUT_NESTED, row.names = FALSE); print(PI, digits = 3, row.names = FALSE)

## ---- 5. Figure 5E: PFS subgroup forest (linear HR axis, CI truncated at 3; metafor::forest used for drawing only) ---
B <- read.csv(OUT_B, check.names = FALSE)
B$grp <- ifelse(B$subgroup == "PD-L1 TC" & B$level %in% c("Low", "High"), "PD-L1 TC (50%)", ifelse(B$subgroup == "PD-L1 TC", "PD-L1 TC (1%)", B$subgroup))
B$lv <- with(B, ifelse(grp == "PD-L1 TC (50%)", ifelse(level == "High", "≥50%", "<50%"), ifelse(grp == "PD-L1 TC (1%)", sub(">=", "≥", level),
        ifelse(grp == "TMB", ifelse(level == "High", "≥16", "<16"), ifelse(grp == "TP53", ifelse(level == "MUT", "Mutant", "Wild-type"), level)))))
G <- c("Histology", "TP53", "TMB", "PD-L1 TC (1%)", "PD-L1 TC (50%)", "LNS")
fp <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), sprintf("%.3f", p))
ARM <- OAK_ARM_COL
for (EP in "PFS") {
  d <- B[B$endpoint == EP, ]; d <- d[order(match(d$grp, G), d$lv != d$lv[1] & FALSE), ]
  rows <- c(); y <- 0; ord <- list(); heads <- c()
  for (g in rev(G)) { x <- d[d$grp == g, ]; lv <- rev(unique(x$lv))
    for (l in lv) { for (a in c("Docetaxel", "Atezolizumab")) { y <- y + 1; ord[[length(ord) + 1]] <- cbind(x[x$lv == l & x$arm == a, ], y = y) }; y <- y + 0.6 }
    y <- y + 0.2; heads <- c(heads, setNames(y, g)); y <- y + 1.2 }
  D <- do.call(rbind, ord)
  D$rowlab <- ifelse(D$arm == "Atezolizumab", paste0("   ", D$lv), "")
  D$armlab <- ifelse(D$arm == "Atezolizumab", "Atezo", "Doce")
  D$ptxt <- ifelse(D$arm == "Atezolizumab", fp(D$P_interaction), "")
  ylim <- c(-1.5, max(heads) + 2.5)
  for (dev in c("png", "pdf")) {
    if (dev == "png") png(paste0(OUT_FIG_E, ".png"), width = 150, height = 150, units = "mm", res = 600, family = "Arial") else cairo_pdf(paste0(OUT_FIG_E, ".pdf"), width = 150 / 25.4, height = 150 / 25.4, family = "Arial")
    par(mar = c(4, 1, 1, 1)); CX <- 0.62
    forest(x = D$HR, ci.lb = D$lo, ci.ub = pmin(D$hi, 3), rows = D$y, ylim = ylim, at = 0:3, alim = c(0, 3), xlim = c(-5.2, 6.4), refline = 1,
           slab = rep("", nrow(D)), header = FALSE, annotate = FALSE, ilab = cbind(D$armlab, D$n, sprintf("%.2f (%.2f–%.2f)", D$HR, D$lo, D$hi)),
           ilab.xpos = c(-2.5, -1.75, 3.25), ilab.pos = 4, col = ARM[D$arm], pch = 15, psize = 1, efac = c(0, 1), cex = CX,
           xlab = sprintf("%s HR, CD8+T_CXCL13 high vs low", EP))
    text(-5.0, D$y[D$arm == "Atezolizumab"] - 0.5, D$lv[D$arm == "Atezolizumab"], pos = 4, cex = CX)
    text(-5.2, heads, names(heads), pos = 4, font = 2, cex = CX)
    text(6.4, D$y[D$arm == "Atezolizumab"] - 0.5, D$ptxt[D$arm == "Atezolizumab"], pos = 2, font = ifelse(D$P_interaction[D$arm == "Atezolizumab"] < 0.05, 2, 1), cex = CX)
    hy <- max(heads) + 1.5
    text(c(-5.2, -2.5, -1.75, 3.25), hy, c("Subgroup", "Arm", "n", "HR (95% CI)"), pos = 4, font = 2, cex = CX); text(6.4, hy, expression(bold(P[int])), pos = 2, cex = CX)
    segments(-5.2, hy - 0.6, 6.4, hy - 0.6, lwd = 0.6)
    dev.off() } }

## ---- 6. Figure S9D: nested adjustment, PFS (fill = HR of CD8+T_CXCL13 high vs low; stars = P; lollipop = interaction P) ---
R <- read.csv(OUT_MV, check.names = FALSE); R <- R[R$term == "V_sigHigh" & grepl("^seq", R$model) & R$endpoint == "PFS", ]
I <- read.csv(OUT_NESTED); I <- I[I$endpoint == "PFS", ]
ML <- c(seq1_uni = "Univariate", seq2_hist = "+ histology", seq3_hist_TMB = "+ histology + TMB", seq4_hist_TMB_PDL1 = "+ histology + TMB + PD-L1")
st <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "")))
g <- function(col, arm) setNames(R[[col]][R$arm == arm], R$model[R$arm == arm])[names(ML)]
H <- cbind(Atezolizumab = g("HR", "Atezolizumab"), Docetaxel = g("HR", "Docetaxel")); Pm <- cbind(g("p", "Atezolizumab"), g("p", "Docetaxel"))
rownames(H) <- sprintf("%s (n = %d / %d)", ML, g("n", "Atezolizumab"), g("n", "Docetaxel"))
pint <- I$p_int[match(names(ML), I$model)]
lolli <- AnnotationFunction(fun = function(index, k, n) {
  v <- -log10(pint[index]); nr <- length(index); xm <- 4; th <- -log10(0.05)
  pushViewport(viewport(xscale = c(0, xm), yscale = c(0.5, nr + 0.5)))
  y <- rev(seq_len(nr))
  grid.lines(unit(c(th, th), "native"), unit(c(0.5, nr + 0.5), "native"), gp = gpar(lty = 2, col = "grey50", lwd = 0.6))
  grid.segments(unit(0, "native"), unit(y, "native"), unit(v, "native"), unit(y, "native"), gp = gpar(col = "grey30", lwd = 1))
  grid.points(unit(v, "native"), unit(y, "native"), pch = 16, size = unit(2.2, "mm"), gp = gpar(col = ifelse(v > th, HR_COL[["low"]], "grey60")))
  grid.xaxis(at = 0:4, gp = gpar(fontsize = 5.5)); grid.text(expression(-log[10](P[int])), y = unit(-6, "mm"), gp = gpar(fontsize = 5.5)); popViewport() },
  var_import = list(pint), width = unit(24, "mm"), which = "row")
ht <- Heatmap(H, name = "HR", col = colorRamp2(c(0.5, 1, 1.5), unname(HR_COL[c("low", "mid", "high")])), cluster_rows = FALSE, cluster_columns = FALSE,
  rect_gp = gpar(col = "white", lwd = 1.5), row_names_side = "left", row_names_gp = gpar(fontsize = 7), column_names_side = "top", column_names_rot = 0,
  column_names_centered = TRUE, column_names_gp = gpar(fontsize = 7), width = unit(34, "mm"), height = unit(28, "mm"),
  cell_fun = function(j, i, x, y, w, h, f) grid.text(st(Pm[i, j]), x, y, gp = gpar(fontsize = 9, fontface = "bold")),
  right_annotation = rowAnnotation(`P[int]` = lolli, annotation_name_side = "top", annotation_name_rot = 0, annotation_name_gp = gpar(fontsize = 7),
                                   annotation_label = expression(P[int]), gap = unit(3, "mm")),
  column_title = "OAK, PFS: CD8+T_CXCL13 high vs low", column_title_gp = gpar(fontsize = 7.5, fontface = "bold"),
  heatmap_legend_param = list(title_gp = gpar(fontsize = 6.5), labels_gp = gpar(fontsize = 6), legend_height = unit(16, "mm"), at = c(0.5, 0.75, 1, 1.25, 1.5)))
lg <- Legend(labels = c("* P < 0.05", "** P < 0.01", "*** P < 0.001"), type = "grid", legend_gp = gpar(fill = NA), title = "Cell", title_gp = gpar(fontsize = 6.5), labels_gp = gpar(fontsize = 6), grid_width = unit(0, "mm"))
for (dev in c("png", "pdf")) {
  if (dev == "png") png(paste0(OUT_FIG_S9D, ".png"), width = 135, height = 56, units = "mm", res = 600, family = "Arial") else cairo_pdf(paste0(OUT_FIG_S9D, ".pdf"), width = 135 / 25.4, height = 56 / 25.4, family = "Arial")
  draw(ht, annotation_legend_list = list(lg), merge_legend = TRUE); dev.off() }
