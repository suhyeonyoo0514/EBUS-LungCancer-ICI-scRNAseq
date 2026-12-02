# =============================================================================
# 08. Tumor MP scores in the SU2C-MARK bulk RNA-seq cohort, with and without adjustment for tumor purity (Figure S3D)
#
# Input : MP_GENES (Meta_Programs_genes.csv, 05_metaprograms.R)
#         SU2C-MARK (Ravi et al., 2023): log2 TPM expression (EXPR_RDS, list element $expr, gene x sample),
#         sample table with DCB labels (SAMPLE_META: columns cohort, sample, patient, response),
#         WES ABSOLUTE purity (PURITY_TXT), clinical annotations (CLINICAL_XLSX: Table S1 of Ravi et al.)
# Steps : GSVA (Gaussian kernel) of the MP gene sets on the whole SU2C-MARK expression dataset
#         -> samples with WES purity; scores and purity z-scored within these samples
#         -> Spearman correlation of each MP score with purity
#         -> DCB: logistic regression (DCB ~ score, DCB ~ score + purity); OS and PFS: Cox regression
#            (Surv ~ score, Surv ~ score + purity); estimates per SD
#         -> Figure S3D: MP1-MP6, OS and PFS hazard ratios, unadjusted and purity-adjusted
# Output: SU2C_MP_purity_scores.csv, SU2C_MP_purity_results.csv, SU2C_MP_purity_forest.png / .pdf
# Tools : GSVA 2.0.7, survival, readxl, ggplot2
# =============================================================================
library(GSVA)
library(survival)
library(readxl)
library(ggplot2)

MP_GENES      <- "Meta_Programs_genes.csv"
EXPR_RDS      <- "log2tpm_Ravi.rds"
SAMPLE_META   <- "sample_meta_DCBrelabel.csv"
## SU2C-MARK inputs (controlled, dbGaP phs002822): placeholder file names; set to the files of your dbGaP release
PURITY_TXT    <- "SU2C-MARK_purity.txt"
CLINICAL_XLSX <- "Table_S1_Clinical_Annotations.xlsx"
OUT_SCORES    <- "SU2C_MP_purity_scores.csv"
OUT_RESULTS   <- "SU2C_MP_purity_results.csv"
OUT_FIG       <- "SU2C_MP_purity_forest"          # .png / .pdf

## ---- 1. GSVA scores, purity, outcomes -------------------------------------------------------------
mp <- read.csv(MP_GENES, stringsAsFactors = FALSE)
GS <- lapply(as.list(mp), function(g) g[g != ""])
e  <- readRDS(EXPR_RDS)$expr
es <- gsva(gsvaParam(e, lapply(GS, intersect, rownames(e)), kcdf = "Gaussian"), verbose = FALSE)

m  <- read.csv(SAMPLE_META); m <- m[m$cohort == "Ravi_NSCLC" & m$sample %in% colnames(es), ]
pu <- read.delim(PURITY_TXT)
raw <- suppressMessages(as.data.frame(read_excel(CLINICAL_XLSX, col_names = FALSE)))
s1 <- raw[4:nrow(raw), ]; names(s1) <- make.unique(as.character(unlist(raw[3, ]))); i <- match(m$patient, s1$Harmonized_SU2C_Participant_ID_v2)
d <- data.frame(sample = m$sample, patient = m$patient, DCB = m$response, purity = pu$Purity[match(m$sample, pu$Harmonized_SU2C_WES_Tumor_Sample_ID_v2)],
                os_m = as.numeric(s1$Harmonized_OS_Days[i]) / 30.44, os_e = as.numeric(s1$Harmonized_OS_Event[i]),
                pfs_m = as.numeric(s1$Harmonized_PFS_Days[i]) / 30.44, pfs_e = as.numeric(s1$Harmonized_PFS_Event[i]), histology = s1$Histology_Harmonized[i])
d <- d[!is.na(d$purity), ]; S <- names(GS)
for (k in S) d[[k]] <- es[k, d$sample]
d$purity_z <- as.numeric(scale(d$purity)); for (k in S) d[[paste0("z_", k)]] <- as.numeric(scale(d[[k]]))
write.csv(d, OUT_SCORES, row.names = FALSE)

## ---- 2. models -------------------------------------------------------------------------------------------
## z = MP score (per SD), purity_z = tumor purity (per SD); estimate reported for z
F_DCB     <- DCB ~ z                                   # logistic regression (OR)
F_DCB_ADJ <- DCB ~ z + purity_z
F_OS      <- Surv(os_m, os_e) ~ z                      # Cox regression (HR)
F_OS_ADJ  <- Surv(os_m, os_e) ~ z + purity_z
F_PFS     <- Surv(pfs_m, pfs_e) ~ z
F_PFS_ADJ <- Surv(pfs_m, pfs_e) ~ z + purity_z

lg <- function(f, dd) { c <- summary(glm(f, data = dd, family = binomial))$coefficients["z", ]; setNames(unname(c(exp(c[1]), exp(c[1] - 1.96 * c[2]), exp(c[1] + 1.96 * c[2]), c[4])), c("est", "lo", "hi", "P")) }
cx <- function(f, dd) { s <- summary(coxph(f, data = dd)); setNames(unname(c(s$conf.int["z", c(1, 3, 4)], s$coefficients["z", 5])), c("est", "lo", "hi", "P")) }
R <- do.call(rbind, lapply(S, function(k) { dd <- d; dd$z <- d[[paste0("z_", k)]]; ct <- cor.test(d[[k]], d$purity, method = "spearman", exact = FALSE); dr <- dd[!is.na(dd$DCB), ]
  rbind(data.frame(signature = k, endpoint = "DCB (OR)", adj = c("unadjusted", "purity-adjusted"), rbind(lg(F_DCB, dr), lg(F_DCB_ADJ, dr)), rho_purity = ct$estimate, p_rho = ct$p.value),
        data.frame(signature = k, endpoint = "OS (HR)",  adj = c("unadjusted", "purity-adjusted"), rbind(cx(F_OS, dd), cx(F_OS_ADJ, dd)), rho_purity = ct$estimate, p_rho = ct$p.value),
        data.frame(signature = k, endpoint = "PFS (HR)", adj = c("unadjusted", "purity-adjusted"), rbind(cx(F_PFS, dd), cx(F_PFS_ADJ, dd)), rho_purity = ct$estimate, p_rho = ct$p.value)) }))
rownames(R) <- NULL
write.csv(R, OUT_RESULTS, row.names = FALSE)

## ---- 3. Figure S3D: MP1-MP6, OS and PFS -------------------------------------------------------------
lab <- c(MP_1 = "MP1 G2M", MP_2 = "MP2 AP-1 stress", MP_3 = "MP3 lncRNA", MP_4 = "MP4 OXPHOS", MP_5 = "MP5 Stressed hypoxia", MP_6 = "MP6 APM / ER")
P <- R[R$signature %in% names(lab) & R$endpoint != "DCB (OR)", ]
P$sig <- factor(lab[P$signature], rev(lab)); P$adj <- factor(P$adj, c("unadjusted", "purity-adjusted"))
P$endpoint <- factor(P$endpoint, c("OS (HR)", "PFS (HR)"), c("OS", "PFS")); P$sigp <- P$P < 0.05
pd <- position_dodge(width = 0.6)
p <- ggplot(P, aes(est, sig, colour = adj)) +
  geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, colour = "grey40") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.3, orientation = "y", position = pd) +
  geom_point(aes(shape = sigp), size = 1, position = pd) +
  facet_wrap(~endpoint, nrow = 1, scales = "free_x") +
  scale_colour_manual(values = c(unadjusted = "grey60", `purity-adjusted` = "#D7352F"), name = NULL) +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), guide = "none") +
  labs(x = "HR per SD (95% CI)", y = NULL, title = sprintf("SU2C-MARK (n = %d)", nrow(d))) +
  theme_classic(base_size = 5, base_family = "Arial") +
  theme(axis.text = element_text(colour = "black"), strip.background = element_blank(), strip.text = element_text(face = "bold"),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3), plot.title = element_text(size = 5.5, face = "bold", hjust = 0.5),
        legend.position = "bottom", legend.key.size = unit(2, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.5, "mm"),
        plot.margin = margin(1, 4, 1, 1), panel.spacing = unit(2.5, "mm"))
ggsave(paste0(OUT_FIG, ".png"), p, width = 48.2, height = 45, units = "mm", dpi = 600, bg = "white")
ggsave(paste0(OUT_FIG, ".pdf"), p, width = 48.2, height = 45, units = "mm", device = cairo_pdf, bg = "white")
