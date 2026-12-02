# =============================================================================
# 09. MP5 (stressed hypoxia) GSVA score and overall survival by stage in TCGA LUAD / LUSC and George 2015 SCLC (Figure S3E)
#
# Input : MP_GENES (Meta_Programs_genes.csv, 05_metaprograms.R)
#         TCGA (harmonized data released with SU2C-MARK): log expression (TCGA_EXPR; Tumor_Sample_Barcode + <gene>_RNA columns),
#           clinical table (TCGA_CLIN)
#         George et al., 2015 SCLC: log2(TPM + 1) gene table (GEORGE_EXPR; column gene + samples),
#           cBioPortal sclc_ucologne_2015 patient clinical data (GEORGE_CLIN)
# Steps : TCGA: primary tumors (-01), one sample per patient, LUAD / LUSC, overall survival > 0, AJCC stage I-IV;
#         George: overall survival > 0, UICC stage available, no neoadjuvant chemotherapy
#         -> GSVA (Gaussian kernel) of the MP5 top 50 genes: TCGA within each histology, George across all samples; raw score
#         -> per histology x stage group (I-II, III-IV): Cox OS ~ score (HR per unit GSVA score)
#         -> per histology: Cox OS ~ score x stage (interaction P) and OS ~ score + strata(stage)
# Output: MP5_GSVA_scores.csv, MP5_GSVA_OS_cox_stage.csv, MP5_GSVA_OS_cox_interaction.csv, MP5_OS_stage_table.png / .pdf
# Tools : GSVA 2.0.7, survival, data.table, ggplot2
# =============================================================================
library(data.table)
library(GSVA)
library(survival)
library(ggplot2)

MP_GENES    <- "Meta_Programs_genes.csv"
TCGA_EXPR   <- "TCGA_RNA_Harmonized_log.txt"
TCGA_CLIN   <- "TCGA_Clinical_Harmonized.txt"
GEORGE_EXPR <- "George2015_TableS10_log2TPM1_gene.csv"
GEORGE_CLIN <- "cbioportal_sclc_ucologne_2015_patient_clinical.tsv"
OUT_SCORES  <- "MP5_GSVA_scores.csv"
OUT_STAGE   <- "MP5_GSVA_OS_cox_stage.csv"
OUT_INT     <- "MP5_GSVA_OS_cox_interaction.csv"
OUT_FIG     <- "MP5_OS_stage_table"          # .png / .pdf

mp  <- read.csv(MP_GENES, stringsAsFactors = FALSE)
gs5 <- list(MP_5 = toupper(mp$MP_5[mp$MP_5 != ""]))
SL  <- c("I–II", "III–IV"); HL <- c("LUAD", "LUSC", "SCLC")

## ---- 1. TCGA LUAD / LUSC ------------------------------------------------------------------------------
X  <- as.data.frame(fread(TCGA_EXPR))
cl <- fread(TCGA_CLIN)
cl <- data.frame(id = cl$Tumor_Sample_Barcode, type = cl$`Cancer Type Detailed`, ctype = cl$`Cancer Type`,
                 stage_raw = cl$`Neoplasm Disease Stage American Joint Committee on Cancer Code`,
                 os = suppressWarnings(as.numeric(cl$`Overall Survival (Months)`)), st = cl$`Overall Survival Status`)
X <- X[grepl("-01[A-Z]?$", X$Tumor_Sample_Barcode), ]                        # primary tumors
X <- X[!duplicated(substr(X$Tumor_Sample_Barcode, 1, 12)), ]                 # one sample per patient
t <- merge(cl, data.frame(id = X$Tumor_Sample_Barcode), by = "id")
t$hist <- ifelse(grepl("squam", t$type, ignore.case = TRUE) | grepl("squam", t$ctype, ignore.case = TRUE), "LUSC",
          ifelse(grepl("adeno", t$type, ignore.case = TRUE) | grepl("adeno", t$ctype, ignore.case = TRUE), "LUAD", NA))
t$event <- as.integer(grepl("^1|DECEASED", t$st))
t$stage <- sub("^STAGE ([IV]+).*$", "\\1", toupper(t$stage_raw)); t$stage[!t$stage %in% c("I", "II", "III", "IV")] <- NA
t <- t[!is.na(t$hist) & !is.na(t$os) & t$os > 0, ]

m <- t(as.matrix(X[match(t$id, X$Tumor_Sample_Barcode), -1])); colnames(m) <- t$id
rownames(m) <- toupper(sub("_RNA$", "", colnames(X)[-1])); rm(X); invisible(gc())
m <- m[!duplicated(rownames(m)) & apply(m, 1, function(v) all(is.finite(v)) && sd(v) > 0), ]
t$gsva <- NA
for (h in unique(t$hist)) { k <- t$hist == h; t$gsva[k] <- as.numeric(gsva(gsvaParam(m[, k], gs5, kcdf = "Gaussian"), verbose = FALSE)[1, ]) }   # within histology
rm(m); invisible(gc())

## ---- 2. George 2015 SCLC ------------------------------------------------------------------------------
e <- read.csv(GEORGE_EXPR, check.names = FALSE); rownames(e) <- toupper(e$gene); e <- as.matrix(e[, -1])
e <- e[!duplicated(rownames(e)) & apply(e, 1, sd) > 0, ]
gc <- read.delim(GEORGE_CLIN, stringsAsFactors = FALSE)
gc$sample <- sub("^sclc_ucologne_2015_", "", gc$patientId); gc$os <- as.numeric(gc$OS_MONTHS); gc$event <- as.integer(grepl("^1", gc$OS_STATUS))
gc$adv <- grepl("^(III|IV)", toupper(gc$UICC_TUMOR_STAGE))
gg <- gsva(gsvaParam(e, gs5, kcdf = "Gaussian"), verbose = FALSE)                  # all 81 samples
g  <- merge(data.frame(sample = colnames(gg), gsva = as.numeric(gg[1, ])), gc, by = "sample")
g  <- g[!is.na(g$os) & g$os > 0, ]

## ---- 3. analysis sets ------------------------------------------------------------------------------------
S <- rbind(data.frame(cohort = "TCGA", id = t$id, hist = t$hist, stage_raw = t$stage, adv = t$stage %in% c("III", "IV"), neoadj = NA,
                      os = t$os, event = t$event, MP5_GSVA = t$gsva, keep = !is.na(t$stage)),
           data.frame(cohort = "George2015", id = g$sample, hist = "SCLC", stage_raw = g$UICC_TUMOR_STAGE, adv = g$adv, neoadj = g$NEOADJ_CHEMO,
                      os = g$os, event = g$event, MP5_GSVA = g$gsva, keep = g$UICC_TUMOR_STAGE != "" & !g$NEOADJ_CHEMO %in% "Yes"))
write.csv(S, OUT_SCORES, row.names = FALSE)
d <- S[S$keep, ]
d$stage <- factor(ifelse(d$adv, SL[2], SL[1]), SL)

## ---- 4. Cox models ---------------------------------------------------------------------------------------
F_STAGE  <- Surv(os, event) ~ MP5_GSVA                    # within each histology x stage
F_INT    <- Surv(os, event) ~ MP5_GSVA * stage            # within histology: score x stage interaction
F_STRATA <- Surv(os, event) ~ MP5_GSVA + strata(stage)    # within histology: stage-stratified
H <- do.call(rbind, lapply(HL, function(h) do.call(rbind, lapply(SL, function(st) { x <- d[d$hist == h & d$stage == st, ]
  s <- summary(coxph(F_STAGE, data = x))
  data.frame(hist = h, stage = st, n = s$n, events = s$nevent, HR = s$conf.int[1, 1], lo = s$conf.int[1, 3], hi = s$conf.int[1, 4], p = s$coefficients[1, 5]) }))))
I <- do.call(rbind, lapply(HL, function(h) { x <- d[d$hist == h, ]
  cf <- summary(coxph(F_INT, data = x))$coefficients; k <- grep(":", rownames(cf))
  s  <- summary(coxph(F_STRATA, data = x))
  data.frame(hist = h, n = nrow(x), ratio_HR = exp(cf[k, 1]), p_int = cf[k, 5],
             HR_strat = s$conf.int[1, 1], lo_strat = s$conf.int[1, 3], hi_strat = s$conf.int[1, 4], p_strat = s$coefficients[1, 5]) }))
write.csv(H, OUT_STAGE, row.names = FALSE); write.csv(I, OUT_INT, row.names = FALSE)

## ---- 5. Figure S3E: table-forest, HR per unit GSVA score on a linear axis --------------------------------
H <- H[order(match(H$hist, HL), match(H$stage, SL)), ]
H$y <- rev(seq_len(nrow(H)) + rep(0:2, each = 2) * 0.6)                # small gap between histologies
H$hlab <- ifelse(H$stage == SL[1], H$hist, ""); H$stage_lab <- H$stage
H$ci <- sprintf("%.2f (%.2f–%.2f)", H$HR, H$lo, H$hi)
pi <- data.frame(hist = HL, y = tapply(H$y, H$hist, mean)[HL], p = I$p_int[match(HL, I$hist)])
pi$lab <- sprintf("%.3f", pi$p); pi$bold <- pi$p < 0.05
X <- c(hist = -1.95, stage = -1.05, n = -0.4, ci = 2.6, pint = 4.25)
u <- function(hr) 0.35 + hr * 0.24                                      # HR 0-7.5 -> plot x 0.35-2.15 (forest column)
BR <- c(1, 2, 4, 6)
top <- max(H$y) + 1
p <- ggplot(H) +
  geom_vline(xintercept = u(1), linetype = 3, linewidth = 0.3, colour = "grey30") +
  geom_linerange(aes(xmin = u(lo), xmax = u(hi), y = y, colour = stage), linewidth = 0.35) + geom_point(aes(u(HR), y, colour = stage), shape = 15, size = 1.1) +
  geom_text(aes(X["hist"], y, label = hlab), hjust = 0, size = 1.6, family = "Arial") +
  geom_text(aes(X["stage"], y, label = stage_lab), hjust = 0, size = 1.6, family = "Arial") +
  geom_text(aes(X["n"], y, label = n), hjust = 0, size = 1.6, family = "Arial") +
  geom_text(aes(X["ci"], y, label = ci), hjust = 0, size = 1.6, family = "Arial") +
  geom_text(data = pi, aes(X["pint"], y, label = lab, fontface = ifelse(bold, "bold", "plain")), hjust = 0, size = 1.6, family = "Arial") +
  annotate("text", x = X[1:4], y = top, label = c("Histology", "Stage", "n", "HR (95% CI)"), hjust = 0, size = 1.6, fontface = "bold", family = "Arial") +
  annotate("text", x = X["pint"], y = top, label = "bold(P[int])", parse = TRUE, hjust = 0, size = 1.6, family = "Arial") +
  annotate("segment", x = X["hist"], xend = X["pint"] + 0.5, y = top - 0.5, yend = top - 0.5, linewidth = 0.3) +
  scale_colour_manual(values = setNames(c("#F2A39E", "#B2182B"), SL), guide = "none") +
  scale_x_continuous(limits = c(X["hist"], X["pint"] + 0.55), breaks = u(BR), labels = BR, expand = c(0, 0)) +
  scale_y_continuous(limits = c(min(H$y) - 0.7, top + 0.4), expand = c(0, 0)) + coord_cartesian(clip = "off") +
  labs(x = "OS HR per GSVA score, MP5 stressed hypoxia", y = NULL) +
  theme_classic(base_size = 5, base_family = "Arial") +
  theme(plot.margin = margin(2, 2, 1, 1), axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank(), axis.text.x = element_text(colour = "black"),
        axis.line.x = element_line(linewidth = 0.3), axis.ticks.x = element_line(linewidth = 0.3))
ggsave(paste0(OUT_FIG, ".png"), p, width = 60.7, height = 45, units = "mm", dpi = 600, bg = "white")
ggsave(paste0(OUT_FIG, ".pdf"), p, width = 60.7, height = 45, units = "mm", device = cairo_pdf, bg = "white")
