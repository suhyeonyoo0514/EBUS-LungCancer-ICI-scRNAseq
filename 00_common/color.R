# =============================================================================
# Colors used in the figures (sourced by the scripts of each chapter)
# =============================================================================

## clinical benefit: durable clinical benefit (DCB) / no durable benefit (NDB)
DCB_COL <- c(DCB = "#1E6FD0", NDB = "#E23A3A")

## histology
HIST2_COL     <- c(NSCLC = "#0048BA", SCLC = "#FFDB00")                                   # 2 groups
HISTOLOGY_COL <- c(LUAD = "#0048BA", LUSC = "#40E0D0", SCLC = "#FFDB00", NUT = "#008080")

## samples (NMF figures: NSCLC samples warm colors, SCLC samples cool colors, assigned in sample-name order)
SAMPLE_PAL_NSCLC <- c("#67000D","#F03B20","#FEB24C","#7F2704","#FD8D3C","#C51B7D","#FFD92F","#A63603",
                      "#E7298A","#FCBBA1","#8C2D04","#F768A1","#E6550D","#FEE391","#B30000","#FDAE6B")
SAMPLE_PAL_SCLC  <- c("#08306B","#41AB5D","#6BAED6","#00441B","#807DBA","#A1D99B","#2171B5","#3F007D","#C7E9C0","#9ECAE1")

## 03 malignant cells: inferCNV heatmap
INFERCNV_COL       <- c(low = "#2166AC", mid = "white", high = "#B2182B")                  # inferCNV values around 1
INFERCNV_REF_COL   <- c(AT2 = "#8C510A", AT1 = "#DFC27D", Ciliated = "#01665E")             # reference cell types
MALIGNANT_CALL_COL <- c(tumor = "#B2182B", normal = "#2166AC", AMB = "#BDBDBD", reference = "#F0F0F0")

## 03 metaprograms (MP1-MP8, in MP order)
MP_COL          <- c(MP_1 = "#E64B35", MP_2 = "#4DBBD5", MP_3 = "#00A087", MP_4 = "#3C5488",
                     MP_5 = "#F39B7F", MP_6 = "#8491B4", MP_7 = "#91D1C2", MP_8 = "#7E6148")
SHARED_GENES_COL <- c("#FFFFFF", "#FFEDA0", "#FEB24C", "#FC4E2A", "#4B0082")             # 0, 6, 12, 18, 25 shared genes

## 04 immune composition
REGIMEN_COL    <- c(Pooled = "#A63603", IO = "#FEE08B", `IO + Chemo` = "#F46D43")         # Figure 2C row annotation
SCLC_GROUP_COL <- c(`SCLC-A_DCB` = "#1E6FD0", `SCLC-A_NDB` = "#E23A3A", `SCLC-AN_DCB` = "#E66101", `SCLC-N_DCB` = "#FDB863")   # Figure 2E
RESPONSE_COL   <- c(R = "#1E6FD0", NR = "#E23A3A")                                        # Pozniak et al. responders / non-responders
GEX_COL        <- c(`3' GEX` = "#A6761D", `5' GEX` = "#66A61E")                           # library chemistry

## 05 T/NK
TNK_SUBTYPE_COL <- c(`CD8+T_CXCL13` = "#B2182B", `CD8+Tem_GZMK` = "#D6604D", `CD8+Temra_GZMH` = "#F4A582",   # 14 T/NK subtypes (Figure 3A order)
                     `CD8+Trm_ZNF683` = "#E08214", `CD8+Tn_LEF1` = "#FDDBC7", `CD8+MAIT_SLC4A10` = "#B58900",
                     `CD4+Tm_IL7R` = "#4393C3", `CD4+Tn_TCF7` = "#92C5DE", `CD4+Tfh_PDCD1` = "#2166AC",
                     `CD4+Treg_FOXP3` = "#5E4FA2", NK_CD16 = "#1B7837", NK_NCAM1 = "#A6DBA0",
                     Tprof_MKI67 = "#B15928", T_ISG15 = "#E7298A")
TNK_OTHER_COL   <- c(MT_high = "#BDBDBD", AMB = "#9E9E9E", Unassigned = "#DCDCDC")         # excluded T/NK clusters (Figure 3A)
FEATURE_COL     <- c("#EFEFEF", "#FDD49E", "#FC8D59", "#D7301F", "#7F0000")                # feature plots (Figure S7C)
ZSCORE_COL      <- c("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B")                # z-score heatmap, -2 to 2 (Figure 3B)
ZSCORE_ROW_COL  <- c("#2166AC", "#4393C3", "#F7F7F7", "#F4A582", "#B2182B")                # per-cell row z-score, -2 to 2 (Figure 3G)
LN_TISSUE_COL   <- c(mLN = "#983333", nLN = "#B0F4FA")                                     # Figure 3G column annotation
LINEAGE_COL     <- c(`CD8+T_CXCL13` = "#B2182B", Temra = "grey30")                         # CD8 lineages (Figure 3F)

## 06 repertoire
CLONE_SIZE_COL  <- c(`Hyperexpanded (20 < X <= Inf)` = "#B71C1C", `Large (10 < X <= 20)` = "#FF8A65",          # scRepertoire clone-size bins
                     `Medium (5 < X <= 10)` = "#FFF176", `Small (1 < X <= 5)` = "#4DB6AC", `Single (0 < X <= 1)` = "#00695C")
CLONE_NA_COL    <- c(`NA(3P)` = "#EDEDED", not.detected = "#BDBDBD")                       # Figure 4B: 3' cells / 5' cells without a paired clonotype
DCB_NA_COL      <- c(`NA` = "#E8E8E8")                                                     # Figure 4A: response not available
TISSUE_COL      <- c(`Metastatic LN` = "#983333", `Tumor Lung` = "#d1702f", Bronchus = "#8197c5", `Malignant PE` = "#77973d",
                     `Metastatic Liver` = "#377EB8", `Normal LN` = "#B0F4FA", `Normal Lung` = "#A75529", `Normal Brain` = "#8B0069")   # Figure 4A
RECEPTOR_COL    <- c(`T cells` = "#4472C4", `B cells` = "#ED7D31")                         # Figure 4A clonotype-detected cell counts
B_SUBTYPE_COL   <- c(Bn_TCL1A = "#BCBDDC", Bm_TNFRSF13B = "#9E9AC8", GC_RGS13 = "#756BB1", Plasma_MZB1 = "#54278F", AMB = "#BDBDBD")   # Figure 4B
BUBBLE_CD8_COL  <- c(`CD8+T_CXCL13` = "#B2182B", `CD8+Temra_GZMH` = "#8C6BB1", Tprof_MKI67 = "#5C6BC0", `CD8+Tem_GZMK` = "#D6604D",   # Figure 4C, S8D
                     `CD8+Trm_ZNF683` = "#E08214", T_ISG15 = "#1DE9B6", `CD8+Tn_LEF1` = "#92C5DE", `CD8+MAIT_SLC4A10` = "#B58900")
BUBBLE_CD4_COL  <- c(`CD4+Treg_FOXP3` = "#5E4FA2", `CD4+Tm_IL7R` = "#4393C3", `CD4+Tfh_PDCD1` = "#2166AC", `CD4+Tn_TCF7` = "#92C5DE")
DCB_REGIMEN_COL <- c(`DCB-chemoIO` = "#284e60", `DCB-IOonly` = "#6b9ab0", `NDB-chemoIO` = "#ff6868", `NDB-IOonly` = "#ffb3b3")   # Figure 4C, S8D strips
STARTRAC_GROUP_COL <- c(NSCLC_DCB = "#2166AC", NSCLC_NDB = "#B2182B", SCLC = "#1B7837")   # Figure 4D
IGH_ISOTYPE_COL <- c(IGHM = "#4575B4", IGHD = "#91BFDB", IGHG1 = "#B2182B", IGHG2 = "#D6604D", IGHG3 = "#F4A582", IGHG4 = "#FDDBC7",
                     IGHA1 = "#1B7837", IGHA2 = "#A6DBA0")                                 # Figure S8B

## 04 immune figures
IMM_LV1_COL <- setNames(c("#74C476", "#A1D99B", "#41AB5D", "#6BAED6", "#9ECAE1", "#3182BD", "#08519C", "#3FC7D4", "#0E7F8C",
                          "#BCBDDC", "#9E9AC8", "#756BB1", "#54278F", "#FDAE6B", "#FD8D3C", "#E6550D", "#A63603",
                          "#CFCFCF", "#9E9E9E", "#6E6E6E"),
                        c("CD4+Tm", "Tn", "Treg", "CD8+Tem/Trm", "CD8+Temra", "CD8+T_CXCL13", "Tprof", "NK_CD16", "NK_NCAM1",
                          "Bn", "Bm", "GC", "Plasma", "monocyte", paste0("M", intToUtf8(966)), "RTM", "DC",
                          "MT_high", "lowQ_T", "AMB"))                                      # lv1 subsets, Figure 2A order (Figure 2A, 2B, S4C)
LV1_FAMILY_COL  <- c(`T/NK` = "#3182BD", B = "#756BB1", Myeloid = "#E6550D")              # Figure 2B dendrogram branches
CORE_STATUS_COL <- c(Core = "#c00000", Add = "#002a6d")                                    # Figure S4C
CLUSTER_DEG_COL <- c("#2A7B78", "#F7F4EC", "#D9772F")                                      # Figure S4B scaled expression, -2.5 / 0 / 2.5
MYELOID_SUBTYPE_COL <- setNames(c("#FDD0A2", "#FDAE6B", "#C7A02C", "#99000D", "#E6550D", "#7F2704", "#4A1D0A",
                                  "#9ECAE1", "#6BAED6", "#3182BD", "#BDBDBD", "#6E6E6E"),
                                c("Monocyte", paste0("M", intToUtf8(966), "_", c("trans", "FOLR2", "SPP1", "CXCL10")),
                                  "Alveolar_FABP4", "Macprof_MKI67", "cDC1", "cDC2", "DC_LAMP3", "lowQ_Mac", "AMB"))   # Figure S6A, S6B
MYELOID_FAMILY_COL <- c(`Mono/Mac` = "#E6550D", DC = "#3182BD", Other = "grey50")         # Figure S6B dendrogram branches

## 07 bulk validation
OR_SCATTER_COL  <- c(highlight = "#E23A3A", sig = "#6BAED6", ns = "grey85")                 # Figure 5A (CD8+T_CXCL13 / adjusted P < 0.05 / n.s.)
KM4_COL         <- c(`IO high` = "#1F5FB4", `IO low` = "#D7352F", `Chemo high` = "grey30", `Chemo low` = "grey65")   # Figure 5D
SCORE_GROUP_COL <- c(Low = "#E23A3A", High = "#1E6FD0")                                     # score high / low (Figure S9C)
OAK_ARM_COL     <- c(Atezolizumab = "#1F5FB4", Docetaxel = "grey50")                        # Figure 5E
HR_COL          <- c(low = "#1E6FD0", mid = "white", high = "#E23A3A")                      # HR 0.5 / 1 / 1.5 (Figure S9D)
AUC_TYPE_COL    <- c(`CD8+T_CXCL13` = "#D7352F", Public = "grey70", `B-lineage` = "#E69F00", Macrophage = "#009E73",
                     `Tumour program` = "#7B3294", `Tpex / Tte` = "#56B4E9")                  # Figure 5F, S9E
CLINICAL_TILE_COL <- list(Histology = c(`Non-squamous` = "#DFC27D", Squamous = "#8C510A"),     # Figure S9A (Response: DCB_COL)
  Age = setNames(c("#C7E9C0", "#31A354"), c("<65", "\u226565")), Sex = c(Female = "#F4CAE4", Male = "#AE017E"), Stage = c(I = "#EFEDF5", II = "#BCBDDC", III = "#807DBA", IV = "#4A1486"),
  Smoking = c(Never = "#BDBDBD", Ever = "#252525"), Line = setNames(c("#FDD0A2", "#E6550D"), c("1st", "\u22652nd")),
  Therapy = c(`Anti-PD-(L)1` = "#D9D9D9", `+CTLA-4` = "#6A3D9A", `+Chemo` = "#E7298A", `+Other` = "#66A61E", `Chemo (docetaxel)` = "#1B9E77"),
  `PD-L1 TC` = setNames(c("#FFF7BC", "#FEC44F", "#B07A00"), c("<1%", "1\u201349%", "\u226550%")), TMB = setNames(c("#C7EAE5", "#01665E"), c("<16", "\u226516")),
  TP53 = c(`Wild-type` = "#C6DBEF", Mutant = "#08306B"), WES = c(Available = "#8DA0CB"))

## 02 lineage figures
CELL_LINEAGE_COL <- c(`NK/T` = "#313695", `B/plasma` = "#74ADD1", Myeloid = "#762A83", Mast = "#F46D43", Epithelial = "#D73027",
                      Stromal = "#1A9850", Oligodendrocyte = "#01665E", RBC = "#525252", AMB = "#C7C7C7")   # Figure S1D-E (order = lineage order of S1D)
CELL_LINEAGE_CALL_COL <- c(Tumor = "#D73027", `Normal epithelial` = "#F4A582", `Epithelial (unassigned)` = "#BDBDBD",
                           `NK/T` = "#313695", Myeloid = "#762A83", `B/plasma` = "#74ADD1", Stromal = "#1A9850", Mast = "#F46D43",
                           Oligodendrocyte = "#BF812D", RBC = "#525252", AMB = "#C7C7C7")   # Figure 1B-C (epithelium split by malignant call)
NECK_LN_COL          <- c(`Neck LN` = "#C98B8B")                                              # Figure 1C tissue (with TISSUE_COL)
PLATFORM_COL         <- c(`3P` = "#C9B7DB", `5P` = "#7B5AA6")                                 # Figure 1C
TREATMENT_STATUS_COL <- c(pre = "#B8B0A6", post = "#5B4B3A")                                  # Figure 1C
STAGE_COL            <- c(IB = "#E2E6BD", IIB = "#F5D579", IIIA = "#EEAB65", IV = "#CB6D53", ED = "#000000")   # Figure 1C
IO_TYPE_COL          <- c(`Adjuvant IO` = "#1B5E20", `IO + chemo` = "#5A9367", IO = "#C7E3C1")  # Figure 1C
ANNO_NA_COL          <- "#EDEDED"                                                             # Figure 1C missing annotation
RESPONSE_UNKNOWN_COL <- c(Unknown = "#A6A6A6")                                                # Figure 1D (response not available)
HIST2_BOX_COL        <- c(NSCLC = "#0048BA", SCLC = "#E0B800")                                # Figure 1D box outlines

## 03 epithelial figures
EPI_CALL_COL <- c(tumor = "#E64B35", normal = "#3C5488", AMB = "grey70")   # Figure S2A call track, S2B call UMAP, S2C violin fill
