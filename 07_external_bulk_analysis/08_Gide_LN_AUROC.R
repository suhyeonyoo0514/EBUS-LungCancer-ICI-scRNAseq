# =============================================================================
# 08. Gide et al. 2019 melanoma, pre-treatment lymph node biopsies: AUROC of CD8+T_CXCL13 and other signatures (Figure 5F)
#     and gene overlap with the published signatures (Figure S9E)
#
# Input : log2tpm_Gide.rds, sample_meta_DCBrelabel.csv (01_cohorts_expression_and_response.R),
#         Gide 2019 Table S1 / S2 (GIDE_TABLE_S1: anti-PD-1, patients PDnn; GIDE_TABLE_S2: ipilimumab + anti-PD-1, patients iPnn;
#         columns 'Site of PRE Biopsy', 'Site of EDT Biopsy'), celltype_markers_6genes.tsv (03_NSForest_3_six_gene_markers.py),
#         MP_GENES (Meta_Programs_genes.csv, 03_malignant_cells_and_metaprograms/05_metaprograms.R), signatures.R, ../00_common/color.R
# Steps : 1. biopsy site per specimen (PRE and EDT = on-treatment) from Tables S1 / S2; LN = site "LN"; "-" / empty = NA
#         2. pre-treatment samples with a responder label (cBioPortal RESPONDER), one sample per patient
#            -> GSVA (Gaussian kernel) on the whole Gide dataset: CD8+T_CXCL13, 7 published signatures, Tpex / Tte, B-lineage
#               (Bn_TCL1A, Bm_TNFRSF13B, GC_RGS13) and macrophage (Mφ_FOLR2, Mφ_CXCL10) six-gene sets, tumor MP5 and MP6
#            -> z-scored within the pre-treatment set
#         3. LN set: specimens flagged LN in step 1, matched by sample or by patient
#         4. AUROC (responder vs non-responder; pROC, direction fixed: higher score = response; DeLong 95% CI) (Figure 5F)
#         5. Figure S9E: UpSet of the genes of CD8+T_CXCL13, the 7 published signatures and Tpex / Tte (distinct mode)
# Output: Gide_biopsy_site.csv, Gide_pre_scores.csv, GideLN_AUC.csv, signature_gene-overlap_CD8TCXCL13.csv,
#         Fig5F_AUC_GideLN.png / .pdf, FigS9E_signature_gene-overlap_upset.png / .pdf
# Tools : GSVA 2.0.7, pROC 1.18.5, ggplot2, ComplexHeatmap, readxl
# =============================================================================
suppressMessages({ library(GSVA); library(pROC); library(ggplot2); library(ComplexHeatmap); library(readxl) })
source("signatures.R")
source("../00_common/color.R")

GIDE_EXPR     <- "log2tpm_Gide.rds"
SAMPLE_META   <- "sample_meta_DCBrelabel.csv"
GIDE_TABLE_S1 <- "Gide2019_TableS1_mmc2.xlsx"
GIDE_TABLE_S2 <- "Gide2019_TableS2_mmc3.xlsx"
MARKERS       <- "celltype_markers_6genes.tsv"
MP_GENES      <- "Meta_Programs_genes.csv"
OUT_SITE      <- "Gide_biopsy_site.csv"
OUT_SCORES    <- "Gide_pre_scores.csv"
OUT_AUC       <- "GideLN_AUC.csv"
OUT_OVERLAP   <- "signature_gene-overlap_CD8TCXCL13.csv"
OUT_FIG_F     <- "Fig5F_AUC_GideLN"                      # .png / .pdf
OUT_FIG_S9E   <- "FigS9E_signature_gene-overlap_upset"   # .png / .pdf

## ---- 1. biopsy site per specimen --------------------------------------------------------------------------
gd <- do.call(rbind, lapply(list(c(GIDE_TABLE_S1, "PD"), c(GIDE_TABLE_S2, "iP")), function(z) {
  x <- suppressMessages(as.data.frame(read_excel(z[1], skip = 2))); x <- x[!is.na(suppressWarnings(as.numeric(x$`Patient no.`))), ]
  id <- sprintf("%s%02d", z[2], as.integer(x$`Patient no.`))
  rbind(data.frame(sample = paste0(id, "_Pre"), patient = id, tp = "Pre", site = x$`Site of PRE Biopsy`, recist = x$`Best RECIST response`, pfs = x$`Progression Free Survival (Days)`),
        data.frame(sample = paste0(id, "_On"), patient = id, tp = "On", site = x$`Site of EDT Biopsy`, recist = x$`Best RECIST response`, pfs = x$`Progression Free Survival (Days)`)) }))
st <- data.frame(cohort = "Gide_SKCM", sample = gd$sample, patient = gd$patient, timepoint = gd$tp, site_raw = gd$site,
                 site_LN = ifelse(gd$site %in% c(NA, "", "-"), NA, gd$site == "LN"), response_raw = paste0("RECIST=", gd$recist, "; PFS_days=", gd$pfs), stringsAsFactors = FALSE)
write.csv(st, OUT_SITE, row.names = FALSE)

## ---- 2. pre-treatment scores (GSVA on the whole dataset), z within the pre-treatment set ---------------------
mk <- read.delim(MARKERS, check.names = FALSE)
CT <- c("Bn_TCL1A", "Bm_TNFRSF13B", "GC_RGS13", "Mφ_FOLR2", "Mφ_CXCL10")
mp <- read.csv(MP_GENES, stringsAsFactors = FALSE)
MAIN <- "CD8+T_CXCL13"
GS <- c(setNames(list(CD8_TCXCL13_GENES), MAIN), PUBLIC_SIGNATURES, TPEX_TTE_SIGNATURES,
        setNames(strsplit(mk$genes[match(CT, mk$celltype)], ","), CT), list(`Tumour MP5` = mp$MP_5, `Tumour MP6` = mp$MP_6))
SIGS <- names(GS)
m <- read.csv(SAMPLE_META, check.names = FALSE, stringsAsFactors = FALSE)
PRE <- c("pre", "Pre", "pre anti-PD-1", "SCREENING", "Pre-Treated")
x <- m[m$cohort == "Gide_SKCM" & m$timepoint %in% PRE & !is.na(m$response), ]; x <- x[!duplicated(paste(x$cohort, x$patient)), ]
e <- readRDS(GIDE_EXPR)$expr; s <- intersect(x$sample, colnames(e)); gs <- lapply(GS, intersect, rownames(e))
print(lengths(gs))
es <- gsva(gsvaParam(e, gs, kcdf = "Gaussian"), verbose = TRUE)[, s, drop = FALSE]      # GSVA on the whole dataset, then pre-treatment samples
y <- data.frame(dataset = "Gide", sample = colnames(es)); for (k in SIGS) y[[k]] <- es[k, ]
d <- merge(x[, c("dataset", "sample", "cohort", "patient", "response")], y, by = c("dataset", "sample"))
for (k in SIGS) d[[paste0("z_", k)]] <- ave(d[[k]], d$cohort, FUN = function(v) as.numeric(scale(v)))
write.csv(d, OUT_SCORES, row.names = FALSE)

## ---- 3-4. LN set, AUROC with 95% CI ------------------------------------------------------------------------------
sl <- st[st$site_LN %in% TRUE, ]
d$LN <- paste(d$cohort, d$sample) %in% paste(sl$cohort, sl$sample) | paste(d$cohort, d$patient) %in% paste(sl$cohort, sl$patient)
L <- d[d$LN, ]; cat("Gide LN:", nrow(L), "R", sum(L$response), "\n")
A <- do.call(rbind, lapply(SIGS, function(k) { r <- roc(L$response, L[[paste0("z_", k)]], levels = c(0, 1), direction = "<", ci = TRUE, quiet = TRUE); a <- as.numeric(r$ci)
  data.frame(set = "Gide LN", n = nrow(L), n_R = sum(L$response), signature = k, AUC = a[2], lo = a[1], hi = a[3]) }))
write.csv(A, OUT_AUC, row.names = FALSE); print(A[order(-A$AUC), -(1:3)], digits = 2, row.names = FALSE)

## ---- 5. Figure 5F -------------------------------------------------------------------------------------------------
A <- read.csv(OUT_AUC, check.names = FALSE)
A$type <- ifelse(A$signature == MAIN, "CD8+T_CXCL13", ifelse(grepl("^(Bn|Bm|GC)_", A$signature), "B-lineage", ifelse(grepl("^Mφ", A$signature), "Macrophage",
          ifelse(grepl("^Tumour", A$signature), "Tumour program", ifelse(grepl("^Tpex|^Tte", A$signature), "Tpex / Tte", "Public")))))
A$signature <- sub("Tumour MP5", "Tumour MP5 (hypoxia)", A$signature); A$signature <- sub("Tumour MP6", "Tumour MP6 (antigen presentation)", A$signature)
A$signature <- factor(A$signature, A$signature[order(A$AUC)])
A$t <- sprintf("%.2f", A$AUC); A$bold <- A$signature == "CD8+T_CXCL13"
p <- ggplot(A, aes(signature, AUC, fill = type)) +
  geom_col(width = 0.72, colour = "black", linewidth = 0.2) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.3, linewidth = 0.3) +
  geom_hline(yintercept = 0.5, linetype = 2, linewidth = 0.3, colour = "grey30") +
  geom_text(aes(y = 1.03, label = t, fontface = ifelse(bold, "bold", "plain")), hjust = 0, size = 1.9, family = "Arial") +
  annotate("text", x = nrow(A) + 0.9, y = 1.03, label = "AUROC", hjust = 0, size = 1.9, fontface = "bold", family = "Arial") +
  coord_flip(clip = "off") +
  scale_fill_manual(values = AUC_TYPE_COL, name = NULL, breaks = c("CD8+T_CXCL13", "Public", "Tpex / Tte", "Macrophage", "B-lineage", "Tumour program")) +
  scale_y_continuous(limits = c(0, 1.17), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  scale_x_discrete(expand = expansion(add = c(0.6, 1.3))) +
  labs(x = NULL, y = "AUROC, R vs NR (95% CI)", title = sprintf("Gide melanoma, LN biopsies (pre-treatment)\nn = %d (R = %d)", A$n[1], A$n_R[1])) +
  theme_classic(base_size = 7, base_family = "Arial") +
  theme(axis.text = element_text(colour = "black"), plot.title = element_text(size = 7, face = "bold", hjust = 0.5), plot.title.position = "plot", legend.justification = "center",
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        legend.position = "bottom", legend.box.just = "center", legend.key.size = unit(3, "mm"), legend.text = element_text(size = 6), plot.caption = element_text(size = 5.5, hjust = 0), plot.caption.position = "plot", plot.margin = margin(4, 14, 4, 4)) +
  guides(fill = guide_legend(nrow = 3))
ggsave(paste0(OUT_FIG_F, ".png"), p, width = 82, height = 100, units = "mm", dpi = 600, bg = "white"); ggsave(paste0(OUT_FIG_F, ".pdf"), p, width = 82, height = 100, units = "mm", device = cairo_pdf, bg = "white")

## ---- 6. Figure S9E: gene overlap (UpSet) ------------------------------------------------------------------------
K <- c(MAIN, "Interferon Gamma", "Expanded Immune Gene Signature", "T Cell Reactivity", "Hot-tumor Signature", "Tumor Inflammation Signature", "INCITE-12", "IMPRES",
       "Tpex (Zhang 2021)", "Tte (Zhang 2021)")
G <- GS[K]
m <- make_comb_mat(list_to_matrix(G), mode = "distinct")
ov <- do.call(rbind, lapply(names(G)[-1], function(s) data.frame(signature = s, size = length(G[[s]]), shared = length(intersect(G[[1]], G[[s]])),
                                                                   genes = paste(intersect(G[[1]], G[[s]]), collapse = ", "))))
write.csv(ov, OUT_OVERLAP, row.names = FALSE); print(ov, row.names = FALSE)
cs <- comb_size(m); sc <- ifelse(substr(comb_name(m), 1, 1) == "1", AUC_TYPE_COL[["CD8+T_CXCL13"]], "grey30")   # intersections that include CD8+T_CXCL13
ht <- UpSet(m, set_order = names(G), comb_order = order(-cs), comb_col = sc, pt_size = unit(1.8, "mm"), lwd = 1.2,
            row_names_gp = gpar(fontsize = 6.5, col = ifelse(names(G) == names(G)[1], AUC_TYPE_COL[["CD8+T_CXCL13"]], "black")),
            top_annotation = upset_top_annotation(m, add_numbers = TRUE, numbers_gp = gpar(fontsize = 5), axis_param = list(gp = gpar(fontsize = 5.5)),
                                                  annotation_name_gp = gpar(fontsize = 6.5), height = unit(22, "mm"), gp = gpar(fill = sc, col = NA)),
            left_annotation = upset_left_annotation(m, add_numbers = TRUE, numbers_gp = gpar(fontsize = 5), axis_param = list(gp = gpar(fontsize = 5.5)),
                                                    annotation_name_gp = gpar(fontsize = 6.5), width = unit(16, "mm"), gp = gpar(fill = "grey60", col = NA)),
            column_title = "Gene overlap: CD8+T_CXCL13 vs public signatures", column_title_gp = gpar(fontsize = 7.5, fontface = "bold"))
for (dev in c("png", "pdf")) {
  if (dev == "png") png(paste0(OUT_FIG_S9E, ".png"), width = 170, height = 75, units = "mm", res = 600, family = "Arial") else cairo_pdf(paste0(OUT_FIG_S9E, ".pdf"), width = 170 / 25.4, height = 75 / 25.4, family = "Arial")
  draw(ht); dev.off() }
