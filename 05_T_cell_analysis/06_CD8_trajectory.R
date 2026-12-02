# =============================================================================
# 06. CD8 T cell trajectory in lymph nodes: diffusion map, slingshot lineages (Figure 3E) and signature scores along pseudotime (Figure 3F)
#
# Input : TNK_RDS (NK_T_subclusters.rds, 04_total_immune_analysis/02_immune_clustering_lv2.R; Harmony reduction)
#         SAMPLE_TABLE (one row per sample: orig.ident, Tissue_origin, Treatment_status, Platform)
# Steps : 1. cells: CD8+Tn_LEF1, CD8+Tem_GZMK, CD8+Trm_ZNF683, CD8+Temra_GZMH, CD8+T_CXCL13 from samples whose Tissue_origin contains "LN"
#            (Metastatic LN, Normal LN) and whose Treatment_status is not "post" (10,491 cells, 39 samples)
#         2. destiny DiffusionMap on Harmony PCs 1-35 (n_pcs = NA, set.seed(42))
#         3. slingshot on diffusion components 1-8, clusters = the 5 CD8 subtypes, start cluster Tn (set.seed(42))
#            -> lineage 1 Tn > Trm > Tem > CD8+T_CXCL13, lineage 2 Tn > Trm > Tem > Temra
#         4. Figure 3E: DC1 / DC2 coloured by subtype, slingshot principal curves (DC1 / DC2 coordinates of the 8-D curves)
#         5. Figure 3F: AddModuleScore (ctrl 50, seed 42) on these cells of the neoantigen-specific (Oliveira et al., 2021),
#            influenza-specific and EBV-specific (Caushi et al., 2021) signatures; cells with lineage weight > 0.5;
#            score vs slingshot pseudotime smoothed per lineage (geom_smooth, method gam, y ~ s(x, bs = "cs"))
# Output: CD8_trajectory_LN.rds (diffusion map, cell table, SlingshotDataSet; used by 07_CD8_tradeSeq.R),
#         CD8_signature_along_lineage_scores.csv, Fig3E_CD8_diffusion_map.png / .pdf, Fig3F_CD8_signature_along_lineage.png / .pdf
# Tools : Seurat 5.2.1, destiny 3.20.0, slingshot 2.14.0, ggplot2 (mgcv for the smoother), ragg
# =============================================================================
library(Seurat)
library(destiny)
library(slingshot)
library(ggplot2)
source("../00_common/color.R")

TNK_RDS      <- "NK_T_subclusters.rds"
SAMPLE_TABLE <- "sample_table.csv"

## subtype -> trajectory cluster label. "CD8+Tex" is the cluster label of CD8+T_CXCL13 used in the original run; it is kept
## because slingshot numbers the lineages by the cluster labels (lineage 1 ends in "CD8+Tex", lineage 2 in "CD8+Temra")
CD8GRP <- c(`CD8+Tn_LEF1` = "CD8+Tn", `CD8+Tem_GZMK` = "CD8+Tem", `CD8+Trm_ZNF683` = "CD8+Trm",
            `CD8+Temra_GZMH` = "CD8+Temra", `CD8+T_CXCL13` = "CD8+Tex")
GRP_LV <- c("CD8+Tn","CD8+Tem","CD8+Trm","CD8+Temra","CD8+Tex")

## signature gene lists (copied unchanged from the project script that defined them)
sig_Neoantigen_Oliveira2021 <- c("KRT86","RDH10","TYMS","HMOX1","GNG4","CXCL13","AFAP1L2","ACP5","MYO1E","LAYN","TNS3","TNFSF4","AKAP5","HAVCR2","ENTPD1","SLC2A8","ZBED2","MCM5","CAV1","GOLIM4","VCAM1","PON2","MTSS1","CD38","MS4A6A","TOX2","CSF1","GALNT2","FXYD2","PLPP1","LMCD1","LAG3","HLA-DRA","IGFLR1","CCDC50","CD27","KIAA1324","CDKN2A","CD70","ABHD6","CTLA4","PDCD1","GEM","NUSAP1","TOX","CXCR6","NMB","HOPX","CLIC3","INPP5F","SNAP47","TSHZ2","HLA-DMA","SIT1","HLA-DRB1","TUBB","PYCARD","ADGRG1","HLA-DQA1","PRF1","HLA-DPA1","PTMS","CKS1B","HIPK2","CHST12","LSP1","FAM3C","SLC1A4","NUDT1","DNPH1")
sig_Flu_Caushi2021 <- c("IL7R","GPR183","GPR15","PTGER2","KLRC1","ARL4A","NUDT11","CCND3","RARA","CLDND1","FCMR","KLF3","DYNLT3","SMIM3","LYAR","CCR7","SYPL1","PBXIP1","CD28","ARL4C","SORL1","P2RY8","PHF1","YPEL5","PLAC8","SPART","MYBL1","ODF2L","PTGER4","FTH1","GABARAPL1","IFNGR1","ZBTB16","AHNAK","ANK3","BACH2","RGCC","RASA3","SRSF5","IDS","KCNA3","PIK3R1","ZNF831","TTC39C","AUTS2","XCL1","PABPC1","HNRNPA0","ALG13","ATP2B1","RASGRP2","CDK17","RASGEF1B","FXYD5","MCUB","NLRP6","FAM118A","TSC22D3","DSE","CCR6","CD44","SORBS3","BEX2","SLC2A3","PER1","C16orf54","THEM4","PRNP","RBMS1","GFPT2","SPINT2","SLC39A8","SSBP2","TCF7","SESN1","KCTD20","FOXP1","HOXB2","SPRY1","USP36","DHCR7","CYTH1","PPP1CB","CAMK4","ANTXR2","EIF4B","EPB41","LEPROTL1","ICAM2","PBX4","CDKN1B","STAT4","BCL2","SYTL3","PARP8","ABLIM1","TENT5C","WHRN","FLT3LG","FXYD7","NR1H2","SYTL2","ATP1A1","AQP3","CYTH3","EGLN2","SATB1","DHRS3","CAST","P2RY10","HEXIM1","YBX3","TTC3","LDLRAP1","RNF125","SF3A1","IVNS1ABP","TECR","ARID5A","BCLAF1","NR1D2","CFH","SLC10A3","PTGDR","KLRB1","ODC1","MARCKSL1","IGFBP3","RELA","RNF168","GLIPR1","MXI1","EMD","PDCD4","PLP2","ATP1B1","MPZL3","USP53","GPR132","PNPLA2","FAM177A1","SH2D2A","LY9","G3BP2","GRK6","CRTAP","MAP4K2","THBS1","CCR4","NDFIP1","CDC14A","BEX4","FXYD2","ZNF331","KLRK1","HIVEP2","MALT1","EML4","RBL2","RCAN3","TMEM123","CYSTM1","ARHGAP5","PLXND1","PASK","ZBTB10","ERN1","ZSCAN18","SARAF","TGFB1","LDLRAD4","BTG1","GPR35","SEMA4D","DUSP6","PXN","ITGA6","RNF130","GATA3","PDE4D","EVI2A","TC2N","TGFBR3","IFITM3","IFITM2","FOSL2","AOAH","PRKAR1A")
sig_EBV_Caushi2021 <- c("GZMK","ENC1","LITAF","CMC1","AUTS2","ITM2C","APMAP","CST7","BIK","GZMH","OASL","TERF1","PIK3R1","RUNX3","NKG7","LGALS1","KLRG1","JPT1","PPP1R16B","STMN1","SH2D1A","CEMIP2","VCAM1","EOMES","DUSP4","DKK3","ITGB2","HLA-DQA1","HLA-DPB1","RNF125","KLRC1","SMAD7","CNN2","CCL4","IGFBP3","LMNB1","AOAH","SLA2","TNFRSF1B","CD8B","ZNF331","CTSW","APOBEC3H","ABCG1","SNAI1","GZMM","AIF1","ETV3","ISG20","IQGAP2","NDRG1","LBH","TGFB1","CCND2","TGFBR3","PDGFD","EMB","ABLIM1","BCL11B","C1orf21","GYPC","ITM2A","SLC38A1","GCLM","GFPT2","PLEK","TLE4","CCL3","CD81","SRGN","PLCG2","SLFN11","SLC16A3","ST3GAL1","CHKA")

## ---- 1. cells ----------------------------------------------------------------------------------------------------
obj <- readRDS(TNK_RDS)
cl <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE, check.names = FALSE)
for (v in c("Tissue_origin", "Treatment_status", "Platform")) obj[[v]] <- cl[[v]][match(obj$orig.ident, cl$orig.ident)]
DefaultAssay(obj) <- "RNA"
obj <- tryCatch(JoinLayers(obj), error = function(e) obj)
grp <- unname(CD8GRP[as.character(obj$imm_anno_lv2)])          # NA for the other subtypes
obj$cd8grp <- grp
isLN <- grepl("LN", obj$Tissue_origin, ignore.case = TRUE)
keep <- !is.na(grp) & isLN & !(obj$Treatment_status %in% "post")
sub <- subset(obj, cells = colnames(obj)[keep]); sub$cd8grp <- factor(sub$cd8grp, levels = GRP_LV)
rm(obj); gc()
sub$Tissue2 <- ifelse(grepl("meta", sub$Tissue_origin, ignore.case = TRUE), "mLN", "nLN")

## ---- 2. diffusion map on the Harmony embedding ---------------------------------------------------------------------
harm <- grep("harmony", Reductions(sub), ignore.case = TRUE, value = TRUE)[1]
emb <- Embeddings(sub, reduction = harm); nd <- min(35, ncol(emb)); emb <- emb[, 1:nd]
set.seed(42); dm <- DiffusionMap(emb, verbose = TRUE, n_pcs = NA)
ev <- as.data.frame(dm@eigenvectors); bc <- rownames(ev); if (is.null(bc)) bc <- colnames(sub)
g <- as.character(sub$cd8grp)[match(bc, colnames(sub))]
df <- data.frame(DC1 = ev$DC1, DC2 = ev$DC2, DC3 = ev$DC3,
                 cd8grp = factor(g, levels = GRP_LV),
                 Tissue2 = as.character(sub$Tissue2)[match(bc, colnames(sub))],
                 Platform = as.character(sub$Platform)[match(bc, colnames(sub))],
                 orig.ident = as.character(sub$orig.ident)[match(bc, colnames(sub))])

## ---- 3. slingshot on DC1-8 --------------------------------------------------------------------------------------------
evm <- dm@eigenvectors; cl8 <- as.character(df$cd8grp)
set.seed(42); sds <- slingshot(evm[, 1:8], clusterLabels = cl8, start.clus = "CD8+Tn")
saveRDS(list(dm = dm, df = df, sds = sds), "CD8_trajectory_LN.rds")

## ---- 4. Figure 3E: diffusion map coloured by subtype with the two lineages ------------------------------------------
k <- 1.0
LV_PLOT <- c("CD8+Tn","CD8+Tem","CD8+Trm","CD8+Temra","CD8+T_CXCL13")
CD8_COL <- setNames(TNK_SUBTYPE_COL[c("CD8+Tn_LEF1","CD8+Tem_GZMK","CD8+Trm_ZNF683","CD8+Temra_GZMH","CD8+T_CXCL13")], LV_PLOT)
## legend labels as in the final figure (Illustrator wording: "CD8+" prefix dropped under the "CD8 subtype" title)
CD8_LAB <- c("CD8+Tn"="Tn_LEF1","CD8+Tem"="Tem_GZMK","CD8+Trm"="Trm_ZNF683",
             "CD8+Temra"="Temra_GZMH","CD8+T_CXCL13"="T_CXCL13")
cv <- SummarizedExperiment::metadata(sds)$curves                 # principal curves -> DC1 / DC2 path per lineage
cr <- do.call(rbind, lapply(names(cv), function(l) data.frame(lineage = l, step = seq_along(cv[[l]]$ord),
                                                            DC1 = cv[[l]]$s[cv[[l]]$ord, 1], DC2 = cv[[l]]$s[cv[[l]]$ord, 2])))
crv_layer <- geom_path(data = cr, aes(DC1, DC2, group = lineage), inherit.aes = FALSE, linewidth = 0.7 * k, colour = "black",
                       lineend = "round", arrow = arrow(type = "closed", angle = 22, length = unit(2.6 * k, "mm")))
## lineage-end labels at the arrow tips as in the final figure ("Tex", "Temra" = end cluster without "CD8+")
ce <- do.call(rbind, lapply(split(cr, cr$lineage), function(x) x[nrow(x), ]))
ce$lab <- sub("CD8+", "", sapply(slingLineages(sds), tail, 1)[ce$lineage], fixed = TRUE)
crv_lab <- geom_text(data = ce, aes(DC1, DC2, label = lab), inherit.aes = FALSE, size = 4 * k,
                     vjust = ifelse(ce$DC2 > 0, -0.6, 1.6))
d <- df[, c("DC1","DC2","cd8grp")]
d$cd8grp <- factor(sub("CD8+Tex", "CD8+T_CXCL13", as.character(d$cd8grp), fixed = TRUE), levels = LV_PLOT)
base <- function(title) list(
  labs(title = title, x = "DC1", y = "DC2"),
  theme_classic(base_size = 14 * k),
  theme(plot.title   = element_text(face = "bold", size = 15 * k, hjust = 0,
                                    margin = margin(b = 5)),
        axis.title   = element_text(size = 13.5 * k, color = "black"),
        axis.text    = element_text(size = 11.5 * k, color = "black"),
        axis.line    = element_line(color = "grey30", linewidth = 0.5 * k),
        axis.ticks   = element_line(color = "grey30", linewidth = 0.5 * k),
        legend.title = element_text(size = 13 * k, face = "bold"),
        legend.text  = element_text(size = 12 * k),
        legend.key.size = unit(0.55 * k, "cm"),
        plot.margin  = margin(6, 8, 6, 6) * k))
PT <- 0.55 * k
set.seed(1)
shuf <- sample(nrow(d))
p1 <- ggplot(d[shuf, ], aes(DC1, DC2, color = cd8grp)) +
  geom_point(size = PT, alpha = 0.85, shape = 16, stroke = 0) +
  crv_layer + crv_lab +
  scale_color_manual(values = CD8_COL, labels = CD8_LAB, name = "CD8 subtype") +
  guides(color = guide_legend(override.aes = list(size = 3.2, alpha = 1))) +
  base("CD8 subtype") + theme(legend.position = "right")
ggsave("Fig3E_CD8_diffusion_map.png", p1, width = 6.2, height = 4.6, dpi = 600, bg = "white", device = ragg::agg_png)
ggsave("Fig3E_CD8_diffusion_map.pdf", p1, width = 6.2, height = 4.6, bg = "white", device = cairo_pdf)

## ---- 5. Figure 3F: signature scores along the two lineages -------------------------------------------------------
sigs <- list("Neoantigen CD8 (Oliveira 2021)" = sig_Neoantigen_Oliveira2021,
             "Flu-specific (Caushi 2021)" = sig_Flu_Caushi2021, "EBV-specific (Caushi 2021)" = sig_EBV_Caushi2021)
sin <- lapply(sigs, function(g) intersect(unique(g), rownames(sub)))
sub <- AddModuleScore(sub, features = sin, name = "sg", seed = 42, ctrl = 50)
sc <- sub@meta.data[bc, paste0("sg", seq_along(sigs))]; names(sc) <- names(sigs)
write.csv(cbind(barcode = bc, sc), "CD8_signature_along_lineage_scores.csv", row.names = FALSE)

pt <- slingPseudotime(sds, na = FALSE); cw <- slingCurveWeights(sds); end <- sapply(slingLineages(sds), tail, 1)
LIN <- c(Tex = grep("Tex", end), Temra = grep("Temra", end)); LAB <- c(Tex = "→ CXCL13+Tex", Temra = "→ Temra")   # legend text as in the final figure
long <- do.call(rbind, lapply(names(LIN), function(l) { k <- cw[, LIN[[l]]] > 0.5
  do.call(rbind, lapply(names(sigs), function(s) data.frame(lineage = LAB[[l]], sig = s, pt = pt[k, LIN[[l]]], score = sc[k, s]))) }))
long$sig <- factor(long$sig, names(sigs)); long$lineage <- factor(long$lineage, unname(LAB))
## panel titles as in the final figure (Illustrator wording)
LAB_FIG3F <- c("Neoantigen CD8 (Oliveira 2021)" = "Neoantigen", "Flu-specific (Caushi 2021)" = "Flu-specific",
               "EBV-specific (Caushi 2021)" = "EBV-specific")
long$sig_s <- factor(LAB_FIG3F[as.character(long$sig)], unname(LAB_FIG3F))
ps <- ggplot(long, aes(pt, score, colour = lineage, fill = lineage)) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), se = TRUE, linewidth = 0.4, alpha = 0.2) +
  facet_wrap(~ sig_s, nrow = 1, scales = "free_y") +
  scale_x_continuous(breaks = c(0, 0.1, 0.2), labels = c("0", "0.1", "0.2")) +
  scale_colour_manual(values = unname(LINEAGE_COL), name = NULL) + scale_fill_manual(values = unname(LINEAGE_COL), name = NULL) +
  labs(x = "Pseudotime", y = "Score") +
  theme_classic(base_size = 5) +
  theme(text = element_text(colour = "black", size = 5), axis.text = element_text(colour = "black", size = 4.5),
        axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25), axis.ticks.length = unit(0.6, "mm"),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 5, margin = margin(0, 0, 1, 0)),
        legend.position = "top", legend.key.size = unit(2, "mm"), legend.text = element_text(size = 4.5),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.5, "mm"),
        panel.spacing = unit(1.2, "mm"), plot.margin = margin(1, 4, 1, 1))
ggsave("Fig3F_CD8_signature_along_lineage.png", ps, width = 4.79, height = 2.49, units = "cm", dpi = 1200, bg = "white", device = ragg::agg_png)
ggsave("Fig3F_CD8_signature_along_lineage.pdf", ps, width = 4.79, height = 2.49, units = "cm", bg = "white", device = cairo_pdf)
