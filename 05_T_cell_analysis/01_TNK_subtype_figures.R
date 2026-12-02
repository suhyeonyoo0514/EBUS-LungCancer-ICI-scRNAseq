# =============================================================================
# 01. T/NK subtype figures: subtype UMAP (Figure 3A), cluster marker dot plot (Figure S7A), cluster UMAP (Figure S7B),
#     lineage marker expression and T cell reactivity signature scores on the UMAP (Figure S7C)
#
# Input : TNK_RDS (NK_T_subclusters.rds, 04_total_immune_analysis/02_immune_clustering_lv2.R; 58,303 T/NK cells,
#         imm_anno_lv2, seurat_clusters = resolution 0.9 clusters, integrated.umap)
# Steps : 1. Figure 3A: UMAP (integrated.umap) coloured by imm_anno_lv2 (14 subtypes + MT_high / AMB / Unassigned)
#         2. Figure S7A: dot plot of 3 curated marker genes per cluster, all 21 clusters including contaminating clusters
#            (SeuratExtend DotPlot2: dot size = % expressing cells, colour = z-score of mean expression across clusters)
#         3. Figure S7B: UMAP coloured by cluster (Seurat default colours)
#         4. Figure S7C: log-normalised expression of CD3D, CD4, CD8A, FCGR3A and AddModuleScore (ctrl 50, seed 42) of published
#            signatures: neoantigen-specific CD8 T cells (Oliveira et al., 2021), MANA-reactive, EBV-specific and influenza-specific
#            CD8 T cells (Caushi et al., 2021)
# Output: Fig3A_TNK_subtype_UMAP.png / .pdf, FigS7A_TNK_marker_dotplot.png / .pdf, FigS7B_TNK_cluster_UMAP.png / .pdf,
#         FigS7C_TNK_featureplot.png / .pdf
# Tools : Seurat 5.2.1, SeuratExtend 1.1.6 (DotPlot2), ggplot2, ggrepel, patchwork, ggrastr, ragg
# =============================================================================
library(Seurat)
library(SeuratExtend)
library(ggplot2)
library(grid)
library(patchwork)
library(ggrastr)
source("../00_common/color.R")

TNK_RDS <- "NK_T_subclusters.rds"

## ---- signature gene lists (copied unchanged from the project script that defined them) ------------------------
sig_Neoantigen_Oliveira2021 <- c("KRT86","RDH10","TYMS","HMOX1","GNG4","CXCL13","AFAP1L2","ACP5","MYO1E","LAYN","TNS3","TNFSF4","AKAP5","HAVCR2","ENTPD1","SLC2A8","ZBED2","MCM5","CAV1","GOLIM4","VCAM1","PON2","MTSS1","CD38","MS4A6A","TOX2","CSF1","GALNT2","FXYD2","PLPP1","LMCD1","LAG3","HLA-DRA","IGFLR1","CCDC50","CD27","KIAA1324","CDKN2A","CD70","ABHD6","CTLA4","PDCD1","GEM","NUSAP1","TOX","CXCR6","NMB","HOPX","CLIC3","INPP5F","SNAP47","TSHZ2","HLA-DMA","SIT1","HLA-DRB1","TUBB","PYCARD","ADGRG1","HLA-DQA1","PRF1","HLA-DPA1","PTMS","CKS1B","HIPK2","CHST12","LSP1","FAM3C","SLC1A4","NUDT1","DNPH1")
sig_MANA_Caushi2021 <- c("CXCL13","GNLY","GEM","ENTPD1","TNS3","GNA15","BATF","RBPJ","GBP5","ITGAE","GPR25","CKLF","CHN1","SOX4","MIR155HG","GBP1","ADAM19","TSC22D1","CTLA4","DNPH1","STAT1","ACP5","ZNRF1","GADD45G","CD38","PLSCR1","HLA-DRA","MYO7A","GBP2","MAST4","ZNF683","FASLG","ETV7","HLA-DRB1","LCP2","CD70","HAVCR2","FABP5","TNFRSF9","NDFIP2","CGAS","FAM3C","CSF2","TOX2","GZMB","TMIGD2","CARD16","TNFRSF18","CXCR6","TNFSF10","SH3BP1","TIGIT","GZMA","SIRPG","IL26","IFNG","PRDM1","TOX","PDCD1","LAG3","LAYN","TRAC","CD2","AIM2","CRTAM","NELL2","IL18RAP","MKI67")
sig_NeoTCR8_Lowery2022 <- c("ATP10D","GZMB","ENTPD1","KIR2DL4","LAYN","HTRA1","CD70","CXCR6","HMOX1","ADGRG1","LRRN3","ACP5","CTSW","GALNT2","LAG3","TOX","CD8A","SLC1A4","CD8B","CCL4","NKG7","CLIC3","NDFIP2","PLPP1","CXCL13","PDCD1","PRF1","HLA-DMA","GPR25","CD9","TIGIT","HLA-DRB5","GATA3","ITGAE","CD27","GZMA","MAST4","CAPG","IGFLR1","MIR155HG","CARD16","CD82","DUSP4","GNLY","CST7","CCL5","KLRB1","ISG15","ITGA1","RBPJ","HOPX")
sig_Flu_Caushi2021 <- c("IL7R","GPR183","GPR15","PTGER2","KLRC1","ARL4A","NUDT11","CCND3","RARA","CLDND1","FCMR","KLF3","DYNLT3","SMIM3","LYAR","CCR7","SYPL1","PBXIP1","CD28","ARL4C","SORL1","P2RY8","PHF1","YPEL5","PLAC8","SPART","MYBL1","ODF2L","PTGER4","FTH1","GABARAPL1","IFNGR1","ZBTB16","AHNAK","ANK3","BACH2","RGCC","RASA3","SRSF5","IDS","KCNA3","PIK3R1","ZNF831","TTC39C","AUTS2","XCL1","PABPC1","HNRNPA0","ALG13","ATP2B1","RASGRP2","CDK17","RASGEF1B","FXYD5","MCUB","NLRP6","FAM118A","TSC22D3","DSE","CCR6","CD44","SORBS3","BEX2","SLC2A3","PER1","C16orf54","THEM4","PRNP","RBMS1","GFPT2","SPINT2","SLC39A8","SSBP2","TCF7","SESN1","KCTD20","FOXP1","HOXB2","SPRY1","USP36","DHCR7","CYTH1","PPP1CB","CAMK4","ANTXR2","EIF4B","EPB41","LEPROTL1","ICAM2","PBX4","CDKN1B","STAT4","BCL2","SYTL3","PARP8","ABLIM1","TENT5C","WHRN","FLT3LG","FXYD7","NR1H2","SYTL2","ATP1A1","AQP3","CYTH3","EGLN2","SATB1","DHRS3","CAST","P2RY10","HEXIM1","YBX3","TTC3","LDLRAP1","RNF125","SF3A1","IVNS1ABP","TECR","ARID5A","BCLAF1","NR1D2","CFH","SLC10A3","PTGDR","KLRB1","ODC1","MARCKSL1","IGFBP3","RELA","RNF168","GLIPR1","MXI1","EMD","PDCD4","PLP2","ATP1B1","MPZL3","USP53","GPR132","PNPLA2","FAM177A1","SH2D2A","LY9","G3BP2","GRK6","CRTAP","MAP4K2","THBS1","CCR4","NDFIP1","CDC14A","BEX4","FXYD2","ZNF331","KLRK1","HIVEP2","MALT1","EML4","RBL2","RCAN3","TMEM123","CYSTM1","ARHGAP5","PLXND1","PASK","ZBTB10","ERN1","ZSCAN18","SARAF","TGFB1","LDLRAD4","BTG1","GPR35","SEMA4D","DUSP6","PXN","ITGA6","RNF130","GATA3","PDE4D","EVI2A","TC2N","TGFBR3","IFITM3","IFITM2","FOSL2","AOAH","PRKAR1A")
sig_EBV_Caushi2021 <- c("GZMK","ENC1","LITAF","CMC1","AUTS2","ITM2C","APMAP","CST7","BIK","GZMH","OASL","TERF1","PIK3R1","RUNX3","NKG7","LGALS1","KLRG1","JPT1","PPP1R16B","STMN1","SH2D1A","CEMIP2","VCAM1","EOMES","DUSP4","DKK3","ITGB2","HLA-DQA1","HLA-DPB1","RNF125","KLRC1","SMAD7","CNN2","CCL4","IGFBP3","LMNB1","AOAH","SLA2","TNFRSF1B","CD8B","ZNF331","CTSW","APOBEC3H","ABCG1","SNAI1","GZMM","AIF1","ETV3","ISG20","IQGAP2","NDRG1","LBH","TGFB1","CCND2","TGFBR3","PDGFD","EMB","ABLIM1","BCL11B","C1orf21","GYPC","ITM2A","SLC38A1","GCLM","GFPT2","PLEK","TLE4","CCL3","CD81","SRGN","PLCG2","SLFN11","SLC16A3","ST3GAL1","CHKA")

## ---- UMAP from a cell table: DimPlot2_txt (00_common) -----------------------------------------------------
source("../00_common/plot_umap_from_table.R")

obj <- readRDS(TNK_RDS)
DefaultAssay(obj) <- "RNA"
obj[["RNA"]] <- tryCatch(JoinLayers(obj[["RNA"]]), error = function(e) obj[["RNA"]])
um <- Embeddings(obj, reduction = "integrated.umap")[, 1:2]; colnames(um) <- c("integrated.umap1", "integrated.umap2")

## ---- 1. Figure 3A: T/NK subtype UMAP ---------------------------------------------------------------------
k <- 1.0
pal <- c(TNK_SUBTYPE_COL, TNK_OTHER_COL)
d <- data.frame(cell = colnames(obj), imm_anno_lv2 = as.character(obj$imm_anno_lv2), um, check.names = FALSE)
d$imm_anno_lv2 <- factor(d$imm_anno_lv2, levels = names(pal))
d$label <- d$imm_anno_lv2
pal_lab <- pal
p <- DimPlot2_txt(d, group.by = "label", dims = c("integrated.umap1","integrated.umap2"),
                  cols = pal_lab, label = TRUE, repel = TRUE,
                  label.size = 4.2 * k, label.box.padding = 0.7, label.force = 12,
                  pt.size = 1.5, alpha = 0.9,
                  axis_labels = c("UMAP_1","UMAP_2"), arrows = TRUE,
                  text_size = 12.5 * k, legend.text.size = 12 * k,
                  key.size = 0.6 * k, legend.point.size = 4.2,
                  legend = "none",                                   # no legend in the final figure (labels on the data)
                  title = sprintf("%s T/NK cells", format(nrow(d), big.mark = ","))) +
  theme(plot.title   = element_text(face = "bold", size = 16 * k, hjust = 0))
W <- 8.4 * k; H <- 6.2 * k
ggsave("Fig3A_TNK_subtype_UMAP.png", p, width = W, height = H, dpi = 600, bg = "white", device = ragg::agg_png)
ggsave("Fig3A_TNK_subtype_UMAP.pdf", p, width = W, height = H, bg = "white", device = cairo_pdf)

## ---- 2. Figure S7A: marker dot plot of the 21 clusters ---------------------------------------------------------
## display order: CD8 (Tn, Tem, Temra, Trm, CXCL13, MAIT), CD4 (Tn, Tm, Tfh, Treg x 2), Tprof, ISG, NK (CD16, NCAM1 x 2),
## then the excluded clusters (4 Unassigned, 12 MT_high, 18 / 19 / 20 AMB)
cl_order <- c("10","3","8","11","2","14",
              "1","0","7","6","17",
              "15","16",
              "5","9","13",
              "4","12","18","19","20")
## curated representative markers per cluster (cluster DEGs, top 15, filtered and chosen by hand; genes unique across clusters
## because DotPlot2 drops duplicated features); the first 3 per cluster are shown
feat_list <- list(
  "10"=c("LEF1","NT5E","TRABD2A","PECAM1","CD8B"),      # CD8+Tn_LEF1
  "3" =c("GZMK","CCL4","CCL5","CRTAM","KLRG1"),         # CD8+Tem_GZMK
  "8" =c("GZMH","FGFBP2","CX3CR1","S1PR5","FCRL6"),     # CD8+Temra_GZMH
  "11"=c("ZNF683","ITGA1","XCL1","CAPG","PTGER2"),      # CD8+Trm_ZNF683
  "2" =c("CXCL13","PDCD1","HAVCR2","LAG3","TNFRSF9"),   # CD8+T_CXCL13
  "14"=c("SLC4A10","KLRB1","ZBTB16","NCR3","IL18RAP"),  # CD8+MAIT_SLC4A10
  "1" =c("CCR7","SELL","TCF7","FHIT","AK5"),            # CD4+Tn_TCF7
  "0" =c("IL7R","CD40LG","GPR183","ANXA1","LTB"),       # CD4+Tm_IL7R
  "7" =c("TOX2","MAF","ADAM19","ST8SIA1","SLC9A9"),     # CD4+Tfh_PDCD1
  "6" =c("FOXP3","IL2RA","CTLA4","CCR8","TNFRSF4"),     # CD4+Treg_FOXP3
  "17"=c("IKZF2","RTKN2","IL12RB2","TBC1D4","GK"),      # CD4+Treg_FOXP3 (second cluster)
  "15"=c("MKI67","RRM2","CCNA2","TYMS","UBE2C"),        # Tprof_MKI67
  "16"=c("ISG15","IFIT1","IFIT3","MX1","IFI6"),         # T_ISG15
  "5" =c("FCGR3A","SPON2","KLRF1","KIR2DL3","SH2D1B"),  # NK_CD16
  "9" =c("NCAM1","XCL2","KLRC1","KIR2DL4","CD160"),     # NK_NCAM1
  "13"=c("GPR141","ZEB2","TGFBR3","PDGFD","AOAH"),      # NK_NCAM1 (second cluster)
  "4" =c("TSHZ2","PRKCA","ANK3","INPP4B","SIK3"),       # Unassigned
  "12"=c("MT-CO1","MT-CO2","MT-ATP6","MT-ND4","MT-CYB"),# MT_high
  "18"=c("HBB","HBA1","HBA2","ALAS2","SLC25A37"),       # AMB (erythrocyte genes)
  "19"=c("CD19","CD22","PAX5","TCL1A","EBF1"),          # AMB (B cell genes)
  "20"=c("RAB3C","NCKAP5","GRM7","CREB5","NCAM2")       # AMB (other)
)
feat_list <- feat_list[cl_order]
feat_list <- lapply(feat_list, head, 3)
stopifnot(!any(duplicated(unlist(feat_list))))
obj$seurat_clusters <- factor(as.character(obj$seurat_clusters), levels = cl_order)
p <- DotPlot2(obj, group.by = "seurat_clusters", features = feat_list,
              color_scheme = "BuRd", border = TRUE, border.width = 0.2, show_grid = FALSE,
              flip = FALSE)   # genes = rows, clusters = columns
p$layers[[1]]$aes_params$colour <- "grey60"   # thin grey dot outline instead of the black default
p$layers[[1]]$aes_params$stroke <- 0.14
p <- p +
  scale_size_continuous(range = c(0.08, 1.55), name = "Percent\nexpressed") +
  theme(
  panel.border    = element_rect(colour = "grey85", fill = NA, linewidth = 0.18),
  panel.spacing   = unit(0.5, "pt"),
  strip.background = element_blank(),
  strip.text      = element_text(size = 4.2, colour = "grey20", margin = margin(0, 0.6, 0, 0.6)),
  axis.text.x     = element_text(size = 4.6, colour = "black", angle = 90, hjust = 1, vjust = 0.5, margin = margin(t = 0.5)),
  axis.text.y     = element_text(size = 3.9, colour = "black", face = "italic", margin = margin(r = 0.5)),
  axis.ticks      = element_line(colour = "grey80", linewidth = 0.15),
  axis.ticks.length = unit(0.6, "pt"),
  legend.title    = element_text(size = 4.4, face = "bold", colour = "black"),
  legend.text     = element_text(size = 4.0, colour = "black"),
  legend.key.size = unit(0.16, "cm"),
  legend.key      = element_blank(),
  legend.box.spacing = unit(1, "pt"), legend.spacing.y = unit(5, "pt"), legend.margin = margin(0, 0, 0, 0),
  plot.margin     = margin(1, 1, 1, 1))
ggsave("FigS7A_TNK_marker_dotplot.png", p, width = 50.8, height = 89.7, units = "mm", dpi = 600, bg = "white")
ggsave("FigS7A_TNK_marker_dotplot.pdf", p, width = 50.8, height = 89.7, units = "mm", bg = "white")

## ---- 3. Figure S7B: cluster UMAP (Seurat default colours, labels on the data, no legend) ----------------------
d <- data.frame(cell = colnames(obj), seurat_clusters = as.character(obj$seurat_clusters), um, check.names = FALSE)
d <- d[order(d$cell), ]                                            # row order as in the original (cell tables merged by barcode)
lv <- as.character(sort(as.integer(unique(d$seurat_clusters))))    # 0, 1, 2, ...
CL_COL <- setNames(scales::hue_pal()(length(lv)), lv)
p_um <- DimPlot2_txt(d, group.by = "seurat_clusters", dims = c("integrated.umap1","integrated.umap2"), cols = CL_COL,
                     label = TRUE, repel = FALSE, label.size = 4.2 * k,
                     pt.size = 1.0, alpha = 0.9,
                     axis_labels = c("UMAP_1","UMAP_2"), arrows = TRUE, arrow.space = 0.10,
                     text_size = 11 * k, title = NULL) +
  theme(legend.position = "none")
ggsave("FigS7B_TNK_cluster_UMAP.png", p_um, width = 5.6 * k, height = 5.2 * k, dpi = 600, bg = "white")
ggsave("FigS7B_TNK_cluster_UMAP.pdf", p_um, width = 5.6 * k, height = 5.2 * k, bg = "white")

## ---- 4. Figure S7C: marker expression and signature scores ------------------------------------------------------
## all five signatures are scored in one call in this order (control genes are drawn in sequence); NeoTCR8 is not shown
GENES <- c("CD3D","CD4","CD8A","FCGR3A")
sigs <- list(NeoTCR8 = sig_NeoTCR8_Lowery2022, MANA = sig_MANA_Caushi2021,
             EBV = sig_EBV_Caushi2021, Flu = sig_Flu_Caushi2021,
             Neoantigen = sig_Neoantigen_Oliveira2021)
sigs_in <- lapply(sigs, function(g) intersect(unique(g), rownames(obj)))
set.seed(42)
obj <- AddModuleScore(obj, features = sigs_in, name = "sg", ctrl = 50, seed = 42)
scol <- paste0("sg", seq_along(sigs_in))
for (i in seq_along(sigs_in)) obj[[names(sigs_in)[i]]] <- obj[[scol[i]]]
ex <- round(as.matrix(GetAssayData(obj, assay = "RNA", layer = "data")[GENES, ]), 3)   # expression rounded to 3 decimals
d <- data.frame(cell = colnames(obj), obj@meta.data[, names(sigs_in)], um, t(ex), check.names = FALSE)

ROW1 <- c("CD3D","CD4","CD8A","FCGR3A")
ROW2 <- c("Neoantigen","MANA","EBV","Flu")
TITLE <- c(Neoantigen = "Neoantigen (Oliveira 2021)", MANA = "MANA-reactive (Caushi 2021)",
           EBV = "EBV-specific (Caushi 2021)", Flu = "Flu-specific (Caushi 2021)")
names(d)[match(c("integrated.umap1","integrated.umap2"), names(d))] <- c("UMAP1","UMAP2")
set.seed(1); d <- d[sample(nrow(d)), ]     # random drawing order
pan <- function(f, ttl = f) {
  ggplot(d, aes(UMAP1, UMAP2, colour = .data[[f]])) +
    rasterise(geom_point(size = 0.35 * k, alpha = 0.9, shape = 16, stroke = 0), dpi = 1200) +
    scale_colour_gradientn(colours = FEATURE_COL, name = NULL) +
    coord_fixed() + labs(title = ttl, x = NULL, y = NULL) +
    theme_void(base_size = 11 * k) +
    theme(plot.title = element_text(size = 11 * k, face = "bold", hjust = 0.5,
                                    margin = margin(b = 2)),
          legend.key.width  = unit(0.28 * k, "cm"),
          legend.key.height = unit(0.75 * k, "cm"),
          legend.text = element_text(size = 8 * k),
          plot.margin = margin(2, 4, 2, 2))
}
ps <- c(lapply(ROW1, function(f) pan(f)),
        lapply(ROW2, function(f) pan(f, TITLE[[f]])))
p <- wrap_plots(ps, nrow = 2)
ggsave("FigS7C_TNK_featureplot.png", p, width = 12.0 * k, height = 6.2 * k, dpi = 600, bg = "white")
ggsave("FigS7C_TNK_featureplot.pdf", p, width = 12.0 * k, height = 6.2 * k, bg = "white", device = cairo_pdf)
