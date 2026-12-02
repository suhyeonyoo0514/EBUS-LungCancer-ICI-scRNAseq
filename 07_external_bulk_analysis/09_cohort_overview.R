# =============================================================================
# 09. Clinical and molecular annotation of the NSCLC bulk RNA-seq cohorts (Figure S9A)
#
# Input : celltype_scores.csv (04_celltype_scores_OR.R), sample_meta_DCBrelabel.csv (01_cohorts_expression_and_response.R),
#         sample sheet (PATIL_SS), OAK / POPLAR clinical tables (OAK_CLIN, POPLAR_CLIN; POPLAR carries histology only),
#         SU2C-MARK Table S1 (RAVI_CLIN) and WES ABSOLUTE purity table (RAVI_PURITY), ../00_common/color.R
# Steps : patients with a CD8+T_CXCL13 score and a DCB label (anti-PD-(L)1: n = 889; docetaxel: n = 391), one column per patient,
#         columns split by cohort (OAK, POPLAR, SMC-KAIST, SU2C-MARK; docetaxel arms within OAK / POPLAR) and ordered by arm,
#         response and histology. Histology harmonized to squamous / non-squamous (SU2C-MARK adeno / LC-NE / other -> non-squamous);
#         therapy: OAK / POPLAR / SMC-KAIST anti-PD-(L)1, SU2C-MARK Agent_PD1 (+carboplatin / gemcitabine / pemetrexed -> +Chemo,
#         CTLA4 category -> +CTLA-4, other combinations -> +Other), docetaxel arms. SU2C-MARK TMB / TP53 calls are not in these files;
#         WES availability = sample in the ABSOLUTE purity table. Missing = white. Row label = number of patients with the field.
# Output: lungIO_cohort_clinical_tile.csv, FigS9A_cohort_clinical_tile.png / .pdf
# Data  : patient-level inputs/outputs from OAK / POPLAR (EGA EGAS00001005013) and SU2C-MARK (dbGaP phs002822) are
#         controlled-access; they are not included in this repository and patient-level output tables must not be
#         redistributed (only aggregated results are reported).
# Tools : ComplexHeatmap, circlize, readxl
# =============================================================================
suppressMessages({ library(ComplexHeatmap); library(circlize); library(readxl) })
source("../00_common/color.R")

SCORES      <- "celltype_scores.csv"
SAMPLE_META <- "sample_meta_DCBrelabel.csv"
## OAK / POPLAR inputs (controlled, EGA EGAS00001005013): placeholder file names; set to the files of your EGA release
PATIL_SS    <- "OAK_POPLAR_sample_sheet.csv"
OAK_CLIN    <- "OAK_clinical.rds"
POPLAR_CLIN <- "POPLAR_clinical.rds"
RAVI_CLIN   <- "Table_S1_Clinical_Annotations.xlsx"
## SU2C-MARK inputs (controlled, dbGaP phs002822): placeholder file names; set to the files of your dbGaP release
RAVI_PURITY <- "SU2C-MARK_purity.txt"
OUT_TABLE   <- "lungIO_cohort_clinical_tile.csv"
OUT_FIG     <- "FigS9A_cohort_clinical_tile"            # .png / .pdf

S <- read.csv(SCORES, check.names = FALSE)
meta <- read.csv(SAMPLE_META)
CO <- c(OAK_NSCLC_atezolizumab = "OAK", OAK_NSCLC_docetaxel = "OAK", POPLAR_NSCLC_atezolizumab = "POPLAR", POPLAR_NSCLC_docetaxel = "POPLAR", Kang_NSCLC = "SMC-KAIST", Ravi_NSCLC = "SU2C-MARK")   # POPLAR between two wide slices so its title does not collide
d <- merge(meta[, c("dataset", "sample", "cohort", "patient", "response")], S[, c("dataset", "sample")], by = c("dataset", "sample"))
d <- d[d$cohort %in% names(CO) & !is.na(d$response), ]
ss <- read.csv(PATIL_SS); d$key <- substr(ss$subjectId[match(d$sample, ss$alias)], 1, 14)
cl <- do.call(rbind, lapply(c(OAK_CLIN, POPLAR_CLIN), function(x) { c <- readRDS(x)
  data.frame(key = substr(c$trunc_anonymized_patient_id, 1, 14), HIST = c$HIST, AGE = if (is.null(c$AGE)) NA else c$AGE, SMK = if (is.null(c$Smoking_status)) NA else c$Smoking_status,
             PDL1 = if (is.null(c$PDL1_TC_22C3)) NA else c$PDL1_TC_22C3, TMB = if (is.null(c$tTMB)) NA else c$tTMB, TP53 = if (is.null(c$TP53_status)) NA else c$TP53_status) }))
raw <- suppressMessages(as.data.frame(read_excel(RAVI_CLIN, col_names = FALSE)))
s1 <- raw[4:nrow(raw), ]; names(s1) <- make.unique(as.character(unlist(raw[3, ])))
pu <- read.delim(RAVI_PURITY)
ip <- grepl("^(OAK|POPLAR)_", d$cohort); idoc <- grepl("docetaxel", d$cohort); is <- d$cohort == "Ravi_NSCLC"
c1 <- cl[match(d$key, cl$key), ]; c2 <- s1[match(d$patient, s1$Harmonized_SU2C_Participant_ID_v2), ]
na <- function(x) { x[x %in% c("", "NOT EVALUATED", "NA")] <- NA; x }
hist <- na(ifelse(ip, c1$HIST, ifelse(is, c2$Histology_Harmonized, NA)))
d$Histology <- ifelse(is.na(hist), NA, ifelse(toupper(hist) == "SQUAMOUS", "Squamous", "Non-squamous"))
age <- suppressWarnings(as.numeric(ifelse(ip, c1$AGE, ifelse(is, c2$Patient_Age_at_Diagnosis, NA)))); d$Age <- ifelse(is.na(age), NA, ifelse(age >= 65, "≥65", "<65"))
d$Sex <- ifelse(is, c(F = "Female", M = "Male")[c2$Patient_Sex], NA)
d$Stage <- ifelse(is, c(`1` = "I", `2` = "II", `3` = "III", `4` = "IV")[c2$Initial_Stage], NA)
smk <- ifelse(ip, ifelse(c1$SMK == "Never", "Never", ifelse(c1$SMK %in% c("Current", "Previous"), "Ever", NA)), ifelse(is, c(`0` = "Never", `1` = "Ever", `2` = "Ever")[c2$Patient_Smoking_Status], NA)); d$Smoking <- smk
d$Line <- ifelse(is, ifelse(is.na(c2$Line_of_Therapy), NA, ifelse(c2$Line_of_Therapy == "1", "1st", "≥2nd")), NA)
d$`PD-L1 TC` <- ifelse(ip, c(`[0,1)` = "<1%", `[1,50)` = "1–49%", `[50,100]` = "≥50%")[c1$PDL1], NA)
d$TMB <- ifelse(ip, c(`<16` = "<16", `>=16` = "≥16")[c1$TMB], NA)
d$TP53 <- ifelse(ip, c(MUT = "Mutant", WT = "Wild-type")[na(c1$TP53)], NA)
ag <- c2$Agent_PD1
d$Therapy <- ifelse(idoc, "Chemo (docetaxel)", ifelse(ip | d$cohort == "Kang_NSCLC", "Anti-PD-(L)1", ifelse(is, ifelse(grepl("Carboplatin|Gemcitabine|Pemetrexed", ag), "+Chemo", c(`PD(L)1` = "Anti-PD-(L)1", `PD(L)1 + CTLA4` = "+CTLA-4", `PD(L)1 + Other` = "+Other")[c2$Agent_PD1_Category]), NA)))
d$WES <- ifelse(is & d$sample %in% pu$Harmonized_SU2C_WES_Tumor_Sample_ID_v2, "Available", NA)
d$Response <- ifelse(d$response == 1, "DCB", "NDB"); d$Cohort <- factor(CO[d$cohort], unique(CO))
d <- d[order(d$Cohort, idoc, d$Response, factor(d$Histology, c("Non-squamous", "Squamous")), na.last = TRUE), ]
V <- c("Response", "Histology", "Age", "Sex", "Stage", "Smoking", "Line", "Therapy", "PD-L1 TC", "TMB", "TP53", "WES")
write.csv(d[, c("cohort", "sample", "patient", V)], OUT_TABLE, row.names = FALSE)
COL <- c(list(Response = DCB_COL), CLINICAL_TILE_COL)
nav <- sapply(V, function(v) sum(!is.na(d[[v]])))
for (v in V) d[[v]] <- factor(d[[v]], names(COL[[v]]))
FS <- 4; FL <- 3.6   # pt: row label / inline legend
ha <- HeatmapAnnotation(df = d[, V, drop = FALSE], col = COL, na_col = "white", show_legend = FALSE, gap = unit(0.3, "mm"),
  annotation_label = sprintf("%s (n = %d)", V, nav), annotation_name_side = "left", annotation_name_gp = gpar(fontsize = FS),
  simple_anno_size = unit(1.45, "mm"))
cn <- table(d$Cohort)
ht <- Heatmap(matrix(nrow = 0, ncol = nrow(d)), top_annotation = ha, column_split = d$Cohort, cluster_columns = FALSE, column_gap = unit(0.8, "mm"),
  column_title = sprintf("%s\n(n = %d)", names(cn), as.integer(cn)), column_title_gp = gpar(fontsize = FL, fontface = "bold", lineheight = 0.85))
# bottom legend: flow layout (variable name + keys), wrapping across the full width
LEGH <- 14.8   # mm reserved at the bottom
mm <- function(g) convertWidth(grobWidth(g), "mm", valueOnly = TRUE)
draw_legend <- function(W) { x <- 0; y <- LEGH - 1.1; KS <- 1.3
  for (v in V) { tg <- textGrob(v, gp = gpar(fontsize = FL, fontface = "bold")); lw <- sapply(names(COL[[v]]), function(l) mm(textGrob(l, gp = gpar(fontsize = FL))))
    w <- mm(tg) + 0.8 + sum(KS + 0.4 + lw + 0.8)
    if (x > 0 && x + w > W) { x <- 0; y <- y - 2.3 }
    grid.text(v, unit(x, "mm"), unit(y, "mm"), just = "left", gp = gpar(fontsize = FL, fontface = "bold")); x <- x + mm(tg) + 0.8
    for (l in names(COL[[v]])) { grid.rect(unit(x, "mm"), unit(y, "mm"), unit(KS, "mm"), unit(KS, "mm"), just = "left", gp = gpar(fill = COL[[v]][[l]], col = NA))
      x <- x + KS + 0.4; grid.text(l, unit(x, "mm"), unit(y, "mm"), just = "left", gp = gpar(fontsize = FL)); x <- x + lw[[l]] + 0.8 }
    x <- x + 1.6 } }
for (dev in c("png", "pdf")) {
  if (dev == "png") png(paste0(OUT_FIG, ".png"), width = 60.7, height = 44.2, units = "mm", res = 600, family = "Arial") else cairo_pdf(paste0(OUT_FIG, ".pdf"), width = 60.7 / 25.4, height = 44.2 / 25.4, family = "Arial")
  draw(ht, padding = unit(c(LEGH, 0.5, 0.5, 2.6), "mm"))
  pushViewport(viewport(x = unit(1, "mm"), y = 0, width = unit(58.7, "mm"), height = unit(LEGH, "mm"), just = c("left", "bottom"))); draw_legend(58.7); popViewport()
  dev.off() }
print(nav); print(cn)
