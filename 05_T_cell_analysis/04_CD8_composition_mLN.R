# =============================================================================
# 04. CD8 T cell subtype composition in metastatic lymph nodes, DCB vs NDB (propeller; Figure 3D)
#
# Input : CELLS (total_immune_cells_lv1_lv2.txt.gz, 04_total_immune_analysis/02_immune_clustering_lv2.R; barcode, orig.ident, imm_anno_lv2)
#         SAMPLE_TABLE (one row per sample: orig.ident, Analysis_status, Tissue_origin, Treatment_status, DCB = DCB / NDB,
#           Platform = 3P / 5P, Histology)
# Steps : 1. cells: Core, Metastatic LN, pretreatment, DCB / NDB known, 6 CD8 subtypes (denominator = CD8 T cells);
#            all histologies; samples with >= 50 CD8 T cells
#         2. propeller: speckle::getTransformedProps (logit) -> limma ~ Platform + DCB (reference NDB; ~ DCB if one platform),
#            robust eBayes
#         3. Figure 3D: per-sample % of CD8 T cells, 2 x 3 panels, P from propeller
# Output: CD8_mLN_propeller.csv, Fig3D_CD8_mLN_propeller_box.png / .pdf
# Tools : speckle 1.6.0 (getTransformedProps), limma 3.62.2, dplyr, ggplot2, ragg
# =============================================================================
library(dplyr)
library(speckle)
library(limma)
library(ggplot2)
source("../00_common/color.R")

CELLS        <- "total_immune_cells_lv1_lv2.txt.gz"
SAMPLE_TABLE <- "sample_table.csv"

MINC <- 50
CD8 <- c("CD8+Tn_LEF1", "CD8+Tem_GZMK", "CD8+Trm_ZNF683", "CD8+Temra_GZMH", "CD8+T_CXCL13", "CD8+MAIT_SLC4A10")

md <- read.delim(CELLS, check.names = FALSE, stringsAsFactors = FALSE)[, c("barcode", "orig.ident", "imm_anno_lv2")]
names(md)[3] <- "lv2"
cl <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE, check.names = FALSE)
md <- cbind(md, cl[match(md$orig.ident, cl$orig.ident), c("Analysis_status", "Tissue_origin", "Treatment_status", "DCB", "Platform", "Histology")])
d0 <- md %>% filter(Analysis_status == "Core", Tissue_origin == "Metastatic LN", Treatment_status == "pre", DCB %in% c("DCB", "NDB"), lv2 %in% CD8)

## ---- propeller ----------------------------------------------------------------------------------------------------
run <- function(d, tag) {
  n <- table(d$orig.ident); d <- d[d$orig.ident %in% names(n)[n >= MINC], ]
  pr <- getTransformedProps(clusters = factor(d$lv2, CD8), sample = d$orig.ident, transform = "logit")
  info <- unique(d[, c("orig.ident", "DCB", "Platform", "Histology")]); rownames(info) <- info$orig.ident; info <- info[colnames(pr$TransformedProps), ]
  info$DCB <- relevel(factor(info$DCB), ref = "NDB"); info$Platform <- factor(info$Platform)
  hp <- nlevels(droplevels(info$Platform)) > 1
  ## model (limma on logit proportions, robust eBayes; reference NDB): logit(proportion) ~ Platform + DCB, or ~ DCB if a single platform
  des <- if (hp) model.matrix(~ Platform + DCB, info) else model.matrix(~ DCB, info)
  fit <- eBayes(lmFit(pr$TransformedProps, des), robust = TRUE)
  r <- topTable(fit, coef = "DCBDCB", number = Inf, sort.by = "none"); r$subtype <- rownames(r)
  r$med_DCB <- apply(pr$Proportions[, info$DCB == "DCB", drop = FALSE], 1, median); r$med_NDB <- apply(pr$Proportions[, info$DCB == "NDB", drop = FALSE], 1, median)
  r$set <- tag; r$design <- if (hp) "~Platform+DCB" else "~DCB"; r$n_DCB <- sum(info$DCB == "DCB"); r$n_NDB <- sum(info$DCB == "NDB")
  long <- data.frame(subtype = rep(rownames(pr$Proportions), ncol(pr$Proportions)), sample = rep(colnames(pr$Proportions), each = nrow(pr$Proportions)),
                     prop = as.vector(pr$Proportions)); long$DCB <- as.character(info[long$sample, "DCB"]); long$set <- tag
  list(res = r, long = long) }
A <- run(d0, "mLN, all histology")
write.csv(A$res, "CD8_mLN_propeller.csv", row.names = FALSE)

## ---- Figure 3D: 2 x 3 panels ------------------------------------------------------------------------------------
L <- A$long; L$subtype <- factor(L$subtype, CD8); L$DCB <- factor(L$DCB, c("DCB", "NDB"))
lab <- A$res; lab$subtype <- factor(lab$subtype, CD8)
SH <- c("CD8+Tn_LEF1" = "Tn_LEF1", "CD8+Tem_GZMK" = "Tem_GZMK", "CD8+Trm_ZNF683" = "Trm_ZNF683",
        "CD8+Temra_GZMH" = "Temra_GZMH", "CD8+T_CXCL13" = "T_CXCL13", "CD8+MAIT_SLC4A10" = "MAIT_SLC4A10")
L2 <- L; L2$subtype <- factor(SH[as.character(L2$subtype)], SH)
lb2 <- lab; lb2$subtype <- factor(SH[as.character(lb2$subtype)], SH)
lb2$t <- sprintf("P = %s", formatC(lb2$P.Value, format = "g", digits = 2))
pc <- ggplot(L2, aes(DCB, prop * 100, fill = DCB)) +
  geom_boxplot(aes(colour = DCB), width = 0.6, outlier.shape = NA, alpha = 0.18, linewidth = 0.35, fatten = 1.6) +
  geom_jitter(aes(colour = DCB), width = 0.12, size = 0.7, stroke = 0) +
  facet_wrap(~ subtype, nrow = 3, scales = "free_y") +
  geom_text(data = lb2, aes(x = 1.5, y = Inf, label = t), inherit.aes = FALSE, vjust = 1.3, size = 5 / .pt) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.25))) +
  scale_fill_manual(values = DCB_COL, guide = "none") +
  scale_colour_manual(values = DCB_COL, guide = "none") +
  labs(x = NULL, y = "% of CD8 T cells (mLN)") +
  theme_classic(base_size = 6, base_family = "Arial") +
  theme(text = element_text(colour = "black"), axis.text = element_text(colour = "black", size = 5.5),
        axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25), axis.ticks.length = unit(0.7, "mm"),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 5.5, margin = margin(0, 0, 1, 0)),
        panel.spacing = unit(1.5, "mm"), plot.margin = margin(1, 1, 1, 1))
ggsave("Fig3D_CD8_mLN_propeller_box.png", pc, width = 45.6, height = 66.8, units = "mm", dpi = 600, bg = "white", device = ragg::agg_png)
ggsave("Fig3D_CD8_mLN_propeller_box.pdf", pc, width = 45.6, height = 66.8, units = "mm", bg = "white", device = cairo_pdf)
