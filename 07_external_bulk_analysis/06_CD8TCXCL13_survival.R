# =============================================================================
# 06. CD8+T_CXCL13 score and survival: 4-group Kaplan-Meier with Cox models and treatment interaction (Figure 5D),
#     per-cohort Kaplan-Meier (Figure S9C)
#
# Input : celltype_scores.csv (04_celltype_scores_OR.R), sample_meta_DCBrelabel.csv (01_cohorts_expression_and_response.R),
#         OAK / POPLAR clinical tables (OAK_CLIN, POPLAR_CLIN: OS_MONTHS / OS_CENSOR, PFS_MONTHS / PFS_CENSOR; CENSOR 1 = event),
#         SU2C-MARK Table S1 (RAVI_CLIN: Harmonized_OS/PFS_Days, _Event), SMC-KAIST clinical table (KANG_CLIN), ../00_common/color.R
# Steps : all patients with an RNA sample in the 4 anti-PD-(L)1 cohorts and the 2 docetaxel arms (DCB label not required)
#         -> OS and PFS in months (days / 30.44); SMC-KAIST PFS event = progression before death / last follow-up (PFS < OS) or death
#         -> per endpoint, patients with that endpoint available; high / low = score >= / < median within each cohort-arm
#         -> Cox (high vs low) stratified by cohort within the pooled anti-PD-(L)1 cohorts and within the pooled docetaxel arms;
#            interaction (score group x arm) in OAK + POPLAR, stratified by trial
#         -> Figure 5D: OS and PFS, 4 groups (anti-PD-(L)1 / docetaxel x high / low)
#         -> Figure S9C: each anti-PD-(L)1 cohort, high vs low; HR from univariable Cox, P from the log-rank test
# Output: KM_{OS,PFS}_4group_patients.csv, KM_{OS,PFS}_4group_stats.csv, KM_byCohort_OS-PFS_stats.csv,
#         Fig5D_KM_OS-PFS_4group.png / .pdf, FigS9C_KM_byCohort_OS-PFS.png / .pdf
# Data  : patient-level inputs/outputs from OAK / POPLAR (EGA EGAS00001005013) and SU2C-MARK (dbGaP phs002822) are
#         controlled-access; they are not included in this repository and patient-level output tables must not be
#         redistributed (only aggregated results are reported).
# Tools : survival, survminer, ggplot2, patchwork, readxl
# =============================================================================
suppressMessages({ library(survival); library(survminer); library(ggplot2); library(patchwork) })
source("../00_common/color.R")

SCORES      <- "celltype_scores.csv"
SAMPLE_META <- "sample_meta_DCBrelabel.csv"
## OAK / POPLAR inputs (controlled, EGA EGAS00001005013): placeholder file names; set to the files of your EGA release
OAK_CLIN    <- "OAK_clinical.rds"
POPLAR_CLIN <- "POPLAR_clinical.rds"
RAVI_CLIN   <- "Table_S1_Clinical_Annotations.xlsx"
KANG_CLIN   <- "clinical_parsed.rds"
OUT_PREFIX  <- "KM_"                                   # KM_{OS,PFS}_4group_{patients,stats}.csv
OUT_COHORT  <- "KM_byCohort_OS-PFS_stats.csv"
OUT_FIG_D   <- "Fig5D_KM_OS-PFS_4group"                # .png / .pdf
OUT_FIG_S9C <- "FigS9C_KM_byCohort_OS-PFS"             # .png / .pdf
MAIN <- "CD8+T_CXCL13"

IO <- c("Kang_NSCLC", "OAK_NSCLC_atezolizumab", "POPLAR_NSCLC_atezolizumab", "Ravi_NSCLC"); CH <- c("OAK_NSCLC_docetaxel", "POPLAR_NSCLC_docetaxel")
S <- read.csv(SCORES, check.names = FALSE)
meta <- read.csv(SAMPLE_META, stringsAsFactors = FALSE, check.names = FALSE)
d <- merge(meta[, c("dataset", "sample", "cohort", "patient")], S[, c("dataset", "sample", MAIN)], by = c("dataset", "sample")); d <- d[d$cohort %in% c(IO, CH), ]

## ---- 1. survival per patient ------------------------------------------------------------------------
sv <- list()
for (tr in c("oak", "poplar")) { cl <- readRDS(c(oak = OAK_CLIN, poplar = POPLAR_CLIN)[[tr]]); k <- grepl(toupper(tr), d$cohort)
  i <- match(d$patient[k], cl$trunc_anonymized_patient_id)
  sv[[tr]] <- data.frame(d[k, c("cohort", MAIN)], pfs_m = cl$PFS_MONTHS[i], pfs_e = cl$PFS_CENSOR[i], os_m = cl$OS_MONTHS[i], os_e = cl$OS_CENSOR[i]) }
raw <- suppressMessages(as.data.frame(readxl::read_excel(RAVI_CLIN, col_names = FALSE)))
s1 <- raw[4:nrow(raw), ]; names(s1) <- make.unique(as.character(unlist(raw[3, ]))); k <- d$cohort == "Ravi_NSCLC"; i <- match(d$patient[k], s1$Harmonized_SU2C_Participant_ID_v2)
sv$ravi <- data.frame(d[k, c("cohort", MAIN)], pfs_m = as.numeric(s1$Harmonized_PFS_Days[i]) / 30.44, pfs_e = as.numeric(s1$Harmonized_PFS_Event[i]),
                      os_m = as.numeric(s1$Harmonized_OS_Days[i]) / 30.44, os_e = as.numeric(s1$Harmonized_OS_Event[i]))
kc <- readRDS(KANG_CLIN); k <- d$cohort == "Kang_NSCLC"; i <- match(d$sample[k], kc$PatientID)
pf <- kc[["Progression-free survival (days)"]][i]; os <- kc[["Overall survival (days)"]][i]; de <- kc$Death[i]
sv$kang <- data.frame(d[k, c("cohort", MAIN)], pfs_m = pf / 30.44, pfs_e = ifelse(pf < os, 1L, ifelse(de == 1, 1L, 0L)), os_m = os / 30.44, os_e = as.integer(de))
K0 <- do.call(rbind, sv); names(K0)[2] <- "score"
K0$arm <- ifelse(K0$cohort %in% CH, "docetaxel", "IO")
# high / low per endpoint: within-cohort median among patients with that endpoint available
for (ep in c("os", "pfs")) { ok <- !is.na(K0[[paste0(ep, "_m")]]) & !is.na(K0[[paste0(ep, "_e")]]); g <- rep(NA_character_, nrow(K0))
  g[ok] <- ave(K0$score[ok], K0$cohort[ok], FUN = function(v) ifelse(v >= median(v), "high", "low")); K0[[paste0("grp_", ep)]] <- factor(g, c("low", "high")) }

## ---- 2. Cox: high vs low within arm (cohort-stratified), interaction in OAK + POPLAR (trial-stratified) ---
## grp = score high vs low (median within cohort); time / event = OS or PFS
F_ARM   <- Surv(time, event) ~ grp + strata(cohort)      # within arm (anti-PD-(L)1 or docetaxel), stratified by cohort
F_INTER <- Surv(time, event) ~ grp * arm + strata(trial)  # OAK + POPLAR: score group x arm interaction, stratified by trial
KM <- list()
for (EP in c("OS", "PFS")) { ep <- tolower(EP)
  K <- K0[!is.na(K0[[paste0("grp_", ep)]]), ]; K$grp <- K[[paste0("grp_", ep)]]; K$time <- K[[paste0(ep, "_m")]]; K$event <- K[[paste0(ep, "_e")]]
  print(table(K$cohort, K$grp))
  write.csv(K[, c("cohort", "score", "arm", "grp", "time", "event")], sprintf("%s%s_4group_patients.csv", OUT_PREFIX, EP), row.names = FALSE)
  st <- do.call(rbind, lapply(c("IO", "docetaxel"), function(a) { s <- summary(coxph(F_ARM, data = K[K$arm == a, ]))
    data.frame(arm = a, HR = s$conf.int[1, 1], lo = s$conf.int[1, 3], hi = s$conf.int[1, 4], p = s$coefficients[1, 5]) }))
  oc <- K[grepl("OAK|POPLAR", K$cohort), ]; oc$trial <- sub("_.*", "", oc$cohort)
  ci <- summary(coxph(F_INTER, data = oc))$coefficients
  st <- rbind(st, data.frame(arm = "interaction (OAK+POPLAR, randomized)", HR = exp(ci[nrow(ci), 1]), lo = NA, hi = NA, p = ci[nrow(ci), 5]))
  print(st, digits = 3, row.names = FALSE); write.csv(st, sprintf("%s%s_4group_stats.csv", OUT_PREFIX, EP), row.names = FALSE) }

## ---- 3. Figure 5D: OS and PFS, 4 groups -------------------------------------------------------------
PL <- list()
for (EP in c("OS", "PFS")) {
K <- read.csv(sprintf("%s%s_4group_patients.csv", OUT_PREFIX, EP)); st <- read.csv(sprintf("%s%s_4group_stats.csv", OUT_PREFIX, EP))
LV <- c("IO high", "IO low", "Chemo high", "Chemo low")
K$g4 <- factor(paste(ifelse(K$arm == "IO", "IO", "Chemo"), K$grp), LV)
COL <- unname(KM4_COL[LV]); LT <- c(1, 1, 2, 2)
fp <- function(p) ifelse(p < 0.001, sprintf("%.1e", p), ifelse(p < 0.01, sprintf("%.3f", p), sprintf("%.2f", p)))
s <- function(a) { r <- st[st$arm == a, ]; sprintf("HR %.2f (%.2f–%.2f), P = %s", r$HR, r$lo, r$hi, fp(r$p)) }
ann <- paste0("High vs low (cohort-stratified Cox)\nIO: ", s("IO"), "\nChemo: ", s("docetaxel"),
              "\nInteraction (OAK+POPLAR): P = ", fp(st$p[grepl("interaction", st$arm)]))
fit <- survfit(Surv(time, event) ~ g4, data = K)
g <- ggsurvplot(fit, data = K, palette = COL, linetype = LT, legend.labs = LV, legend.title = "", censor.size = 1.5, size = 0.5,
  risk.table = TRUE, risk.table.fontsize = 2.1, break.time.by = 12, xlim = c(0, 60), xlab = sprintf("%s (months)", EP), ylab = if (EP == "OS") "Overall survival probability" else "Progression-free probability",
  ggtheme = theme_classic(base_size = 7, base_family = "Arial"), tables.theme = theme_cleantable(base_size = 7, base_family = "Arial"))
pl <- g$plot + annotate("text", x = 60, y = 1, hjust = 1, vjust = 1, label = ann, size = 2, family = "Arial", lineheight = 0.95) +
  theme(axis.text = element_text(colour = "black"), legend.position = c(0.82, 0.45), legend.key.height = unit(3, "mm"), legend.background = element_blank())
tb <- g$table + labs(title = "Number at risk", x = NULL) + theme(plot.title = element_text(size = 7))
PL[[EP]] <- pl / tb + plot_layout(heights = c(3.2, 1))
}
pv <- wrap_elements(PL$OS) / wrap_elements(PL$PFS)
ggsave(paste0(OUT_FIG_D, ".png"), pv, width = 100, height = 180, units = "mm", dpi = 600, bg = "white"); ggsave(paste0(OUT_FIG_D, ".pdf"), pv, width = 100, height = 180, units = "mm", device = cairo_pdf, bg = "white")

## ---- 4. Figure S9C: per anti-PD-(L)1 cohort, high vs low (same patients and groups as Figure 5D) ------
CO <- c(Kang_NSCLC = "SMC-KAIST", OAK_NSCLC_atezolizumab = "OAK (atezo)", POPLAR_NSCLC_atezolizumab = "POPLAR (atezo)", Ravi_NSCLC = "SU2C-MARK")
rd <- function(f) { d <- read.csv(f); d <- d[d$cohort %in% names(CO), ]; d$grp <- factor(d$grp, c("low", "high"), c("Low", "High")); d }
D <- list(OS = rd(sprintf("%sOS_4group_patients.csv", OUT_PREFIX)), PFS = rd(sprintf("%sPFS_4group_patients.csv", OUT_PREFIX)))
F_GRP <- Surv(time, event) ~ grp                          # per cohort: Kaplan-Meier, log-rank test and Cox HR (High vs Low)
SS <- list(); pl <- list()
for (ep in names(D)) for (co in names(CO)) {
  d <- D[[ep]][D[[ep]]$cohort == co, ]; fit <- survfit(Surv(time, event) ~ grp, data = d)   # = F_GRP, written out because ggsurvplot reads the formula from the call
  cx <- summary(coxph(F_GRP, data = d)); lr <- survdiff(F_GRP, data = d)
  pv <- pchisq(lr$chisq, 1, lower.tail = FALSE); hr <- cx$conf.int[1, c(1, 3, 4)]
  SS[[paste(ep, co)]] <- data.frame(endpoint = ep, cohort = CO[co], n = nrow(d), n_high = sum(d$grp == "High"), HR = hr[1], lo = hr[2], hi = hr[3], p_logrank = pv)
  g <- ggsurvplot(fit, data = d, palette = unname(SCORE_GROUP_COL[c("Low", "High")]), legend.labs = c("Low", "High"), legend.title = "", censor.size = 1.5, size = 0.5,
                  xlab = paste0(ep, " (months)"), ylab = if (co == names(CO)[1]) paste(ep, "probability") else "", break.time.by = 12,
                  risk.table = TRUE, risk.table.height = 0.27, risk.table.fontsize = 2, tables.y.text = FALSE, risk.table.title = "",
                  ggtheme = theme_classic(base_size = 7, base_family = "Arial"), tables.theme = theme_cleantable(base_size = 6))
  g$plot <- g$plot + labs(title = sprintf("%s (n = %d)", CO[co], nrow(d))) +
    annotate("text", x = Inf, y = 1, hjust = 1.05, vjust = 1, size = 2, family = "Arial", label = sprintf("HR %.2f (%.2f–%.2f)\nlog-rank P = %s", hr[1], hr[2], hr[3], ifelse(pv < 0.001, sprintf("%.0e", pv), sprintf("%.3f", pv)))) +
    theme(plot.title = element_text(size = 7, face = "bold", hjust = 0.5), legend.position = if (co == names(CO)[1] && ep == "OS") c(0.75, 0.55) else "none",
          legend.key.size = unit(3, "mm"), axis.text = element_text(colour = "black"))
  pl[[paste(ep, co)]] <- wrap_plots(g$plot, g$table, ncol = 1, heights = c(3, 1))
}
SS <- do.call(rbind, SS); rownames(SS) <- NULL; write.csv(SS, OUT_COHORT, row.names = FALSE); print(SS, digits = 3)
p <- wrap_plots(pl, ncol = 4, byrow = TRUE)
ggsave(paste0(OUT_FIG_S9C, ".png"), p, width = 180, height = 120, units = "mm", dpi = 600, bg = "white"); ggsave(paste0(OUT_FIG_S9C, ".pdf"), p, width = 180, height = 120, units = "mm", device = cairo_pdf, bg = "white")
