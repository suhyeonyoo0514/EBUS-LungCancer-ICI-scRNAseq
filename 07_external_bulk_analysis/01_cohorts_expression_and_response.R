# =============================================================================
# 01. Public bulk RNA-seq cohorts: log2(TPM + 1) expression, sample table, immune infiltration score and DCB labels
#
# Input : SMC-KAIST (Kang et al., 2024; GSE218989): protein-coding TPM matrix (KANG_TPM), parsed clinical table (KANG_CLIN)
#         OAK / POPLAR (Patil et al., 2022; EGAS00001005013): raw counts (OAK_COUNTS, POPLAR_COUNTS), sample sheet (PATIL_SS),
#           clinical tables (OAK_CLIN, POPLAR_CLIN), GRCh38.110 union-exon gene lengths (GENE_LENGTH)
#         SU2C-MARK (Ravi et al., 2023; phs002822): RNA-SeQC TPM (RAVI_TPM), Table S1 clinical annotations (RAVI_CLIN)
#         Gide et al., 2019 melanoma (cBioPortal mel_iatlas_gide_2019; GIDE_DIR): expression + clinical files
#         signatures.R (INFILTRATION_GENES)
# Steps : 1. expression to log2(TPM + 1): TPM as provided (Kang, Ravi); counts / gene length (kb) rescaled to 1e6 (OAK / POPLAR);
#            Gide log2(UQ count + 1) back-transformed (2^x - 1), / gene length (kb), rescaled to 1e6; duplicated symbols summed;
#            genes with zero total expression removed. OAK and POPLAR (both arms) form one dataset (Patil).
#         2. sample table: cohort (OAK / POPLAR split by arm: atezolizumab, docetaxel), patient, time point, response as published
#         3. immune infiltration score: GSVA (Gaussian kernel) of INFILTRATION_GENES on each whole dataset
#         4. DCB labels for OAK, POPLAR (both arms) and SU2C-MARK: DCB = CR / PR, or SD with PFS >= 6 months;
#            NDB = PD, or SD with progression before 6 months; NA = SD censored before 6 months, NE, missing.
#            SMC-KAIST keeps the published responder label; Gide keeps the published responder label (used in 08).
#            response: 1 = DCB (responder), 0 = NDB (non-responder); response_orig = label before relabelling
# Output: log2tpm_<dataset>.rds (list: expr, unit, meta), sample_meta.csv, sample_meta_DCBrelabel.csv, infiltration_scores.csv
# Data  : OAK / POPLAR (EGA EGAS00001005013) and SU2C-MARK (dbGaP phs002822) are controlled-access data, available only through
#         the respective data access committees; they are not included in this repository. Expression, clinical and
#         sample-sheet files are used as obtained from those releases. Outputs of this script that contain patient-level
#         values from these cohorts (log2tpm_*.rds, sample_meta*.csv, infiltration_scores.csv) must not be redistributed;
#         only aggregated results are reported. SMC-KAIST (GEO GSE218989) and Gide et al. (cBioPortal) are public.
# Tools : GSVA 2.0.7, data.table, readxl
# =============================================================================
suppressMessages({ library(GSVA); library(data.table); library(readxl) })
source("signatures.R")

KANG_TPM      <- "GSE218989_SMC_KAIST_TPM_matrix_pc_rmdupli.txt.gz"
KANG_CLIN     <- "clinical_parsed.rds"
## OAK / POPLAR inputs (controlled, EGA EGAS00001005013): placeholder file names; set to the files of your EGA release
PATIL_SS      <- "OAK_POPLAR_sample_sheet.csv"
OAK_COUNTS    <- "OAK_counts.csv"
POPLAR_COUNTS <- "POPLAR_counts.csv"
OAK_CLIN      <- "OAK_clinical.rds"
POPLAR_CLIN   <- "POPLAR_clinical.rds"
GENE_LENGTH   <- "gene_union_exon_length_GRCh38110.rds"
## SU2C-MARK inputs (controlled, dbGaP phs002822): placeholder file names; set to the files of your dbGaP release
RAVI_TPM      <- "SU2C-MARK_rnaseq_tpm.gct"
RAVI_CLIN     <- "Table_S1_Clinical_Annotations.xlsx"
GIDE_DIR      <- "mel_iatlas_gide_2019"                  # cBioPortal study folder
OUT_DIR       <- "."                                     # log2tpm_<dataset>.rds
OUT_META      <- "sample_meta.csv"
OUT_META_DCB  <- "sample_meta_DCBrelabel.csv"
OUT_INFIL     <- "infiltration_scores.csv"

LEN <- readRDS(GENE_LENGTH)

## ---- unit helpers (input genes x samples, linear scale) ----------------------------------------------
agg     <- function(m, ids) { m <- as.matrix(m); keep <- !is.na(ids) & ids != ""; rowsum(m[keep, , drop = FALSE], ids[keep]) }
rescale <- function(m) sweep(m, 2, colSums(m), "/") * 1e6
by_len  <- function(m, len) { len <- setNames(as.numeric(len), names(len)); g <- intersect(rownames(m), names(len)[!is.na(len) & len > 0])
  rescale(m[g, , drop = FALSE] / (len[g] / 1e3)) }
l2      <- function(tpm) log2(tpm + 1)
cbp <- function(dir) {                                 # cBioPortal study: expression file + merged clinical
  rd <- function(f) read.delim(file.path(dir, f), comment.char = "#", check.names = FALSE, stringsAsFactors = FALSE)
  s <- rd("data_clinical_sample.txt"); p <- rd("data_clinical_patient.txt")
  list(clin = merge(s, p[, setdiff(names(p), intersect(names(s), names(p))[-1]), drop = FALSE], by = "PATIENT_ID", all.x = TRUE),
       ef = list.files(dir, "^data_mrna_seq_(expression|tpm|rpkm)\\.txt$", full.names = TRUE))
}
bin <- function(x, pos, neg) ifelse(x %in% pos, 1L, ifelse(x %in% neg, 0L, NA_integer_))
mk <- function(sample, cohort, patient, timepoint, raw, resp) data.frame(sample, cohort, patient, timepoint, response_raw = raw, response = resp, stringsAsFactors = FALSE)

## ---- 1-2. loaders: list(expr = log2TPM genes x samples, meta, unit) ----------------------------------
LOAD <- list(
  Kang = function() {
    x <- fread(KANG_TPM, data.table = FALSE)
    e <- agg(x[, -1], x[[1]]); cl <- readRDS(KANG_CLIN)
    r <- cl$Responder[match(colnames(e), cl$PatientID)]
    list(expr = l2(e), unit = "TPM (protein-coding)", meta = mk(colnames(e), "Kang_NSCLC", colnames(e), "post (user-provided)", r, as.integer(r)))
  },
  Patil = function() {
    ss <- read.csv(PATIL_SS, stringsAsFactors = FALSE)
    out <- lapply(c(OAK = OAK_COUNTS, POPLAR = POPLAR_COUNTS), function(f) {
      m <- as.matrix(read.csv(f, row.names = 1, check.names = FALSE)); m })
    e1 <- by_len(out$OAK, LEN); e2 <- by_len(out$POPLAR, LEN); g <- intersect(rownames(e1), rownames(e2)); e <- cbind(e1[g, ], e2[g, ])
    meta <- do.call(rbind, lapply(c("OAK", "POPLAR"), function(tr) {
      cl <- readRDS(c(OAK = OAK_CLIN, POPLAR = POPLAR_CLIN)[[tr]]); cl$key <- substr(cl$trunc_anonymized_patient_id, 1, 14)
      ea <- colnames(out[[tr]]); i <- match(substr(ss$subjectId[match(ea, ss$alias)], 1, 14), cl$key)
      arm <- ifelse(cl$ACTARM[i] == "MPDL3280A", "atezolizumab", "docetaxel")
      mk(ea, paste0(tr, "_NSCLC_", arm), cl$trunc_anonymized_patient_id[i], "pre", cl$BCOR[i], bin(cl$BCOR[i], c("CR", "PR"), c("SD", "PD"))) }))
    list(expr = l2(e), unit = "count", meta = meta[!is.na(meta$patient), ])
  },
  Ravi = function() {
    x <- fread(RAVI_TPM, skip = 2, data.table = FALSE)
    e <- agg(x[, -(1:2)], x$Description)
    s1 <- as.data.frame(read_excel(RAVI_CLIN, skip = 2))
    i <- match(colnames(e), s1$Harmonized_SU2C_RNA_Tumor_Sample_ID_v2); bor <- s1$Harmonized_Confirmed_BOR[i]
    list(expr = l2(e), unit = "TPM", meta = mk(colnames(e), "Ravi_NSCLC", s1$Harmonized_SU2C_Participant_ID_v2[i], "pre", bor, bin(bor, c("CR", "PR"), c("SD", "PD"))))
  },
  Gide = function() {                                  # cBioPortal iAtlas study
    d <- cbp(GIDE_DIR); x <- read.delim(d$ef, check.names = FALSE)
    m <- 2^as.matrix(x[, -1]) - 1; e <- by_len(agg(m, x[[1]]), LEN)
    i <- match(colnames(e), d$clin$SAMPLE_ID); cl <- d$clin[i, ]
    list(expr = l2(e), unit = "log2(UQ count+1) (iAtlas)", meta = mk(colnames(e), "Gide_SKCM", cl$PATIENT_ID, cl$SAMPLE_TREATMENT,
         cl$RESPONSE, bin(toupper(cl$RESPONDER), "TRUE", "FALSE")))
  }
)

## ---- 1-3. log2TPM per dataset, immune infiltration score (GSVA) -------------------------------------
meta_all <- list(); inf_all <- list()
for (ds in names(LOAD)) {
  d <- LOAD[[ds]](); d$expr <- d$expr[rowSums(d$expr) > 0, ]
  saveRDS(d, file.path(OUT_DIR, paste0("log2tpm_", ds, ".rds")), compress = "xz")
  gs <- list(immune_infiltration = intersect(INFILTRATION_GENES, rownames(d$expr)))
  s <- gsva(gsvaParam(d$expr, gs, kcdf = "Gaussian"), verbose = FALSE)
  inf_all[[ds]] <- data.frame(dataset = ds, sample = colnames(s), immune_infiltration = s["immune_infiltration", ])
  meta_all[[ds]] <- cbind(dataset = ds, d$meta)
  cat(sprintf("%s: %d samples, %d genes, infiltration genes %d/20\n", ds, ncol(d$expr), nrow(d$expr), length(gs$immune_infiltration)))
}
meta <- do.call(rbind, meta_all)
write.csv(meta, OUT_META, row.names = FALSE)
write.csv(do.call(rbind, inf_all), OUT_INFIL, row.names = FALSE)

## ---- 4. DCB labels: OAK / POPLAR (both arms) and SU2C-MARK; other cohorts keep the published label -----
dcb <- function(bor, pfs_m, event) ifelse(bor %in% c("CR", "PR"), 1L, ifelse(bor %in% "PD", 0L, ifelse(bor %in% "SD" & !is.na(pfs_m),
  ifelse(pfs_m >= 6, 1L, ifelse(event %in% 1, 0L, NA_integer_)), NA_integer_)))
meta <- read.csv(OUT_META, stringsAsFactors = FALSE, check.names = FALSE)
meta$response_orig <- meta$response
for (tr in c("oak", "poplar")) {
  cl <- readRDS(c(oak = OAK_CLIN, poplar = POPLAR_CLIN)[[tr]]); k <- grepl(toupper(tr), meta$cohort)
  i <- match(meta$patient[k], cl$trunc_anonymized_patient_id); cat(sprintf("%s: %d samples, matched %d\n", tr, sum(k), sum(!is.na(i)))); stopifnot(!anyNA(i))
  stopifnot(all(meta$response_raw[k] == ifelse(is.na(cl$BCOR[i]), "", cl$BCOR[i]) | is.na(cl$BCOR[i])))
  meta$response[k] <- dcb(cl$BCOR[i], cl$PFS_MONTHS[i], cl$PFS_CENSOR[i])        # PFS_CENSOR: 1 = progression
}
raw <- suppressMessages(as.data.frame(read_excel(RAVI_CLIN, col_names = FALSE)))
s1 <- raw[4:nrow(raw), ]; names(s1) <- make.unique(as.character(unlist(raw[3, ]))); s1 <- s1[!is.na(s1$Harmonized_SU2C_Participant_ID_v2), ]
k <- meta$cohort == "Ravi_NSCLC"; i <- match(meta$patient[k], s1$Harmonized_SU2C_Participant_ID_v2)
cat(sprintf("Ravi: %d samples, matched %d\n", sum(k), sum(!is.na(i)))); stopifnot(!anyNA(i))
meta$response[k] <- dcb(s1$Harmonized_Confirmed_BOR[i], as.numeric(s1$Harmonized_PFS_Days[i]) / 30.44, as.numeric(s1$Harmonized_PFS_Event[i]))   # 6 months = 182.6 days
rl <- meta$cohort %in% c(grep("OAK|POPLAR", unique(meta$cohort), value = TRUE), "Ravi_NSCLC")
cat("\nlabel change (relabelled cohorts):\n"); print(table(cohort = meta$cohort[rl], ORR = meta$response_orig[rl], DCB = meta$response[rl], useNA = "ifany"))
write.csv(meta, OUT_META_DCB, row.names = FALSE)
