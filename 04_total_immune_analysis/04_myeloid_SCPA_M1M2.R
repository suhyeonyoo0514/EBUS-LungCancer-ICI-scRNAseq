# =============================================================================
# 04. Macrophage pathway comparison between DCB and NDB samples (SCPA) and M1 / M2 scores (Figure S6C-D)
#
# Input : MYELOID_RDS (myeloid_subclusters.rds, 02_immune_clustering_lv2.R),
#         SAMPLE_TABLE (one row per sample: orig.ident, Analysis_status, DCB = DCB / NDB)
# Steps : macrophages = Alveolar_FABP4, Mφ_CXCL10, Mφ_FOLR2, Mφ_SPP1 in Core samples with DCB / NDB
#         -> SCPA compare_pathways, DCB vs NDB cells, MSigDB C5 GO:BP, downsample = 500
#         -> Figure S6C: top 5 pathways per direction (adjusted P < 0.05)
#         -> TAM signatures (Cheng et al., 2021: M1, M2, angiogenesis, phagocytosis): AddModuleScore (100 control genes)
#         -> Figure S6D: M1 and M2 scores per macrophage subtype (split violin)
# Output: SCPA_DCB_GOBP_macrophage.csv, macrophage_TAM_scores.csv, FigS6C_SCPA_GOBP_top5_bar.png / .pdf,
#         FigS6D_M1M2_splitviolin.png / .pdf
# Tools : SCPA 1.6.2, msigdbr, Seurat 5.2.1, ggplot2, shadowtext, introdataviz (geom_split_violin; GitHub jbengler/introdataviz)
# =============================================================================
library(Seurat)
library(SCPA)
library(msigdbr)
library(dplyr)
library(stringr)
library(ggplot2)
library(introdataviz)
source("../00_common/color.R")

MYELOID_RDS  <- "myeloid_subclusters.rds"
SAMPLE_TABLE <- "sample_table.csv"
set.seed(1)

M <- function(x) paste0("M", intToUtf8(966), "_", x)   # "Mφ_<x>"
MACS <- c("Alveolar_FABP4", M("CXCL10"), M("FOLR2"), M("SPP1"))

## ---- 1. macrophages of Core samples with DCB / NDB -------------------------------------------------
obj <- readRDS(MYELOID_RDS); DefaultAssay(obj) <- "RNA"
obj <- tryCatch(JoinLayers(obj), error = function(e) obj)
cl  <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE)
obj$Analysis_status <- cl$Analysis_status[match(obj$orig.ident, cl$orig.ident)]
obj$DCB             <- cl$DCB[match(obj$orig.ident, cl$orig.ident)]
sel <- obj$imm_anno_lv2 %in% MACS & obj$Analysis_status == "Core" & obj$DCB %in% c("DCB", "NDB")
mac <- obj[, sel]; rm(obj); gc()
mac$DCB <- factor(mac$DCB, levels = c("DCB", "NDB"))
mac$final <- as.character(mac$imm_anno_lv2)
print(table(mac$final, mac$DCB))

## ---- 2. SCPA: DCB vs NDB, GO:BP --------------------------------------------------------------------
dat <- GetAssayData(mac, assay = "RNA", layer = "data")
m1 <- as.matrix(dat[, mac$DCB == "DCB", drop = FALSE])
m2 <- as.matrix(dat[, mac$DCB == "NDB", drop = FALSE])
gs <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP")
PW <- format_pathways(gs[, c("gs_name", "gene_symbol")])
res <- compare_pathways(samples = list(m1, m2), pathways = PW, parallel = FALSE, downsample = 500)
res$n_DCB <- ncol(m1); res$n_NDB <- ncol(m2)
write.csv(res, "SCPA_DCB_GOBP_macrophage.csv", row.names = FALSE)

## ---- 3. Figure S6C: top 5 pathways per direction ------------------------------------------------------
tidy_lab <- function(x) {
  l <- str_to_sentence(gsub("_", " ", gsub("^GOBP_", "", x)))
  ACR <- c(gtpase = "GTPase", mhc = "MHC", mapk = "MAPK", nfkb = "NF-kB", dna = "DNA", rna = "RNA", atp = "ATP", nik = "NIK")
  for (k in names(ACR)) l <- gsub(paste0("\\b", k, "\\b"), ACR[[k]], l, ignore.case = TRUE)
  l
}
r <- res; r$sig <- r$adjPval < 0.05
r <- r[!r$Pathway %in% c("GOBP_FIBROBLAST_PROLIFERATION"), ]
top <- bind_rows(r %>% filter(sig, FC > 0) %>% slice_max(FC, n = 5, with_ties = FALSE),
                 r %>% filter(sig, FC < 0) %>% slice_min(FC, n = 5, with_ties = FALSE)) %>%
  mutate(lb = tidy_lab(Pathway), dir = factor(ifelse(FC > 0, "Up in DCB", "Up in NDB"), levels = c("Up in DCB", "Up in NDB"))) %>%
  arrange(-FC) %>% mutate(row = factor(seq_len(n())))
LAB_FIGS6C <- c(title = "SCPA analysis", x = "DCB ←      → NDB")   # title and x-axis title of the final figure
top$xval <- -top$FC                                                # NDB on the right: x = -FC, axis title (NDB vs DCB)
top$tx <- ifelse(top$xval > 0, 0.3, -0.3)
top$hj <- ifelse(top$xval > 0, 0, 1)
p <- ggplot(top, aes(xval, row, fill = dir)) +
  geom_col(width = 0.7, alpha = 0.95) +
  geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey30") +
  geom_text(aes(x = tx, label = ifelse(nchar(lb) > 35, str_wrap(lb, 25), lb), hjust = hj),
            size = 1.3, colour = "black", fontface = "bold", lineheight = 0.85, vjust = 0.5) +
  scale_fill_manual(values = c(`Up in DCB` = DCB_COL[["DCB"]], `Up in NDB` = DCB_COL[["NDB"]]), name = NULL) +
  scale_x_continuous(limits = c(-22, 12), expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_discrete(expand = expansion(add = 0.5)) +
  labs(x = LAB_FIGS6C[["x"]], y = NULL, title = LAB_FIGS6C[["title"]]) +
  theme_classic(base_size = 4) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        axis.text.x = element_text(colour = "black", size = 3), axis.title.x = element_text(size = 3.5),
        axis.line.x = element_line(linewidth = 0.15), axis.ticks.x = element_line(linewidth = 0.15), axis.ticks.length = unit(0.3, "mm"),
        plot.title = element_text(size = 4, face = "bold", hjust = 0.5),
        legend.position = "none",                                  # up/down legend removed in the final figure
        legend.direction = "horizontal", legend.text = element_text(size = 3),
        legend.key.height = unit(1.5, "mm"), legend.key.width = unit(1.5, "mm"), legend.spacing.x = unit(0.5, "mm"),
        legend.box.margin = margin(-3, 0, 0, 0), legend.margin = margin(0, 0, 0, 0), plot.margin = margin(2, 2, 1, 2))
ggsave("FigS6C_SCPA_GOBP_top5_bar.png", p, width = 5.8 / 2.54, height = 5.5 / 2.54, dpi = 600, bg = "white")
ggsave("FigS6C_SCPA_GOBP_top5_bar.pdf", p, width = 5.8 / 2.54, height = 5.5 / 2.54, bg = "white")

## ---- 4. TAM signatures (Cheng et al., 2021) ---------------------------------------------------------------
tam <- list(
  M1 = c("IL23", "TNF", "CXCL9", "CXCL10", "CXCL11", "CD86", "IL1A", "IL1B", "IL6", "CCL5",
         "IRF5", "IRF1", "CD40", "IDO1", "KYNU", "CCR7"),
  M2 = c("IL4R", "CCL4", "CCL13", "CCL20", "CCL17", "CCL18", "CCL22", "CCL24", "LYVE1", "VEGFA",
         "VEGFB", "VEGFC", "VEGFD", "EGF", "CTSA", "CTSB", "CTSC", "CTSD", "TGFB1", "TGFB2",
         "TGFB3", "MMP14", "MMP19", "MMP9", "CLEC7A", "WNT7B", "FASL", "TNFSF12", "TNFSF8",
         "CD276", "VTCN1", "MSR1", "FN1", "IRF4"),
  Angiogenesis = c("CCND2", "CCNE1", "CD44", "CXCR4", "E2F3", "EDN1", "EZH2", "FGF18", "FGFR1", "FYN",
                   "HEY1", "ITGAV", "JAG1", "JAG2", "MMP9", "NOTCH1", "PDGFA", "PTK2", "SPP1", "STC1",
                   "TNFAIP6", "TYMP", "VAV2", "VCAN", "VEGFA"),
  Phagocytosis = c("MRC1", "CD163", "MERTK", "C1QB"))
mac <- AddModuleScore(mac, features = lapply(tam, function(g) intersect(g, rownames(mac))), name = "TAM", ctrl = 100, seed = 42)
sc <- paste0("TAM", seq_along(tam)); names(sc) <- names(tam)
md <- mac@meta.data
long <- do.call(rbind, lapply(names(tam), function(n)
  data.frame(cell = rownames(md), score = md[[sc[n]]], module = n, DCB = md$DCB, final = md$final, sample = md$orig.ident)))
write.csv(long, "macrophage_TAM_scores.csv", row.names = FALSE)

## ---- 5. Figure S6D: M1 vs M2 per macrophage subtype --------------------------------------------------------
TAM_COL <- c(M1 = "#1A9988", M2 = "#D4880F")
d <- long %>% filter(module %in% c("M1", "M2")) %>%
  mutate(final = factor(final, levels = rev(c("Alveolar_FABP4", M("SPP1"), M("FOLR2"), M("CXCL10")))),
         module = factor(module, levels = c("M2", "M1")))
p <- ggplot(d, aes(final, score, fill = module)) +
  geom_split_violin(alpha = .85, trim = TRUE, linewidth = .2, colour = "grey25") +
  geom_boxplot(width = .18, alpha = .95, outlier.shape = NA, linewidth = .15, position = position_dodge(width = .22), show.legend = FALSE) +
  scale_fill_manual(values = TAM_COL, breaks = c("M1", "M2"), name = "TAM module") +
  scale_y_continuous(expand = expansion(mult = c(.03, .05)), breaks = seq(-0.5, 1.0, 0.5), limits = c(-0.8, 1.0)) +
  coord_flip() +
  labs(x = NULL, y = "Module score") +
  theme_classic(base_size = 6, base_family = "Arial") +
  theme(panel.background = element_rect(fill = "transparent", colour = NA), plot.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent", colour = NA), legend.key = element_rect(fill = "transparent", colour = NA),
        axis.text = element_text(colour = "black", size = 6), axis.title.x = element_text(colour = "black", size = 6),
        axis.line = element_line(colour = "grey25", linewidth = 0.1764), axis.ticks = element_line(colour = "grey25", linewidth = 0.1764),
        axis.ticks.length = unit(0.8, "mm"), legend.position = "bottom", legend.direction = "horizontal",
        legend.title = element_text(face = "bold", size = 6), legend.text = element_text(size = 6, margin = margin(l = 1, r = 3)),
        legend.key.size = unit(2.5, "mm"), legend.spacing.x = unit(1, "mm"), legend.box.margin = margin(2, 0, 0, 0),
        legend.margin = margin(0, 0, 0, 0), plot.margin = margin(2, 6, 2, 2))
ggsave("FigS6D_M1M2_splitviolin.png", p, width = 47 / 25.4, height = 72 / 25.4, dpi = 600, bg = "transparent", device = ragg::agg_png)
ggsave("FigS6D_M1M2_splitviolin.pdf", p, width = 47 / 25.4, height = 72 / 25.4, bg = "transparent", device = cairo_pdf)
