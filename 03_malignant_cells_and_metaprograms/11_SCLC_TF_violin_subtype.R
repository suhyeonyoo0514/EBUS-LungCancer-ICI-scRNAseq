# =============================================================================
# 11. SCLC lineage transcription factors in malignant cells: Figure S3C, SCLC subtype of each sample
#
# Input : TUMOR_RDS (tumor_only.rds, 02_cnv_score_and_malignant_classification.R: malignant epithelial cells)
#         SAMPLE_TABLE (one row per sample: orig.ident, Analysis_status = Core / Add, Histology, DCB = DCB / NDB)
# Steps : 1. malignant cells of the Core SCLC samples (11 samples) -> LogNormalize (scale factor 10,000), as in the source
#            script that built the Core SCLC object
#         2. Figure S3C: per-sample violins of ASCL1, NEUROD1, POU2F3 and YAP1 (DCB samples, then NDB samples),
#            coloured by clinical response; point = median
#         3. SCLC subtype of each sample (SCLC-A / SCLC-AN / SCLC-N), assigned by inspection of the ASCL1 and NEUROD1
#            violins of Figure S3C (not computed) -> SCLC_subtype column of SAMPLE_TABLE, used for Figure 2E
#            (04_total_immune_analysis/03_immune_composition_propeller.R)
# Output: FigS3C_SCLC_TF_violin.png / .pdf, SCLC_subtype_by_inspection.csv
# Tools : Seurat 5.2.1, ggplot2, tidyr, ragg
# =============================================================================
library(Seurat)
library(ggplot2)
library(tidyr)
source("../00_common/color.R")

TUMOR_RDS    <- "tumor_only.rds"
SAMPLE_TABLE <- "sample_table.csv"

NE <- c("ASCL1", "NEUROD1", "POU2F3", "YAP1")   # transcription factors defining SCLC-A / -N / -P / -Y

## ---- 1. Core SCLC malignant cells --------------------------------------------------------------------------------------
cl <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE, check.names = FALSE)
sclc <- cl[cl$Analysis_status %in% "Core" & cl$Histology %in% "SCLC", c("orig.ident", "DCB")]
stopifnot(nrow(sclc) == 11, all(sclc$DCB %in% c("DCB", "NDB")))
sclc <- sclc[order(factor(sclc$DCB, c("DCB", "NDB")), sclc$orig.ident), ]   # DCB samples, then NDB samples, by name
ord_samp <- sclc$orig.ident

obj <- readRDS(TUMOR_RDS)
s <- subset(obj, cells = colnames(obj)[obj$orig.ident %in% ord_samp])
rm(obj); invisible(gc())
DefaultAssay(s) <- "RNA"
s <- tryCatch(JoinLayers(s), error = function(e) s)
s <- NormalizeData(s)
print(table(s$orig.ident))

E <- as.matrix(GetAssayData(s, assay = "RNA", layer = "data")[NE, , drop = FALSE])
d <- data.frame(cell = colnames(s), sample = as.character(s$orig.ident), round(t(E), 3), check.names = FALSE)
rm(s, E); invisible(gc())
d$sample   <- factor(d$sample, levels = ord_samp)
d$Response <- factor(sclc$DCB[match(as.character(d$sample), sclc$orig.ident)], levels = c("DCB", "NDB"))
print(table(d$sample))
print(round(sapply(NE, function(g) mean(d[[g]] > 0)), 3))   # fraction of cells expressing each gene

## ---- 2. Figure S3C: violins by sample ------------------------------------------------------------------------------------
lg <- pivot_longer(d, all_of(NE), names_to = "gene", values_to = "expr")
lg$gene <- factor(lg$gene, levels = NE)
p <- ggplot(lg, aes(sample, expr, fill = Response)) +
  geom_violin(scale = "width", width = 0.85, colour = NA, alpha = 0.65, trim = TRUE) +
  stat_summary(fun = median, geom = "point", size = 1.4, colour = "grey15") +
  facet_wrap(~ gene, ncol = 1, scales = "free_y", strip.position = "left") +
  scale_fill_manual(values = DCB_COL, guide = "none") +        # no legend: DCB (blue) left, NDB (red) right
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 13) +
  theme(strip.background = element_blank(), strip.placement = "outside",
        strip.text.y.left = element_text(face = "bold.italic", size = 12.5, colour = "black", angle = 90),
        axis.text.x  = element_text(angle = 45, hjust = 1, size = 11, colour = "black"),
        axis.text.y  = element_text(size = 10, colour = "black"),
        axis.line    = element_line(colour = "grey30", linewidth = 0.5),
        axis.ticks   = element_line(colour = "grey30", linewidth = 0.5),
        panel.spacing.y = unit(0.5, "lines"),
        plot.margin = margin(4, 8, 4, 6))
ggsave("FigS3C_SCLC_TF_violin.png", p, width = 6.6, height = 6.1, dpi = 600, bg = "white", device = ragg::agg_png)
ggsave("FigS3C_SCLC_TF_violin.pdf", p, width = 6.6, height = 6.1, bg = "white", device = cairo_pdf)

## ---- 3. SCLC subtype by inspection of the ASCL1 / NEUROD1 violins (Figure S3C) ----------------------------------------
# Assigned by eye, not by a threshold (A = ASCL1, N = NEUROD1, AN = ASCL1 and NEUROD1); all other Core SCLC samples are SCLC-A.
SCLC_SUBTYPE <- c(EBUS_16 = "SCLC-AN", EBUS_IO_03 = "SCLC-AN", LM_16 = "SCLC-N")
subtype <- data.frame(orig.ident = ord_samp, DCB = sclc$DCB,
                      SCLC_subtype = ifelse(ord_samp %in% names(SCLC_SUBTYPE), SCLC_SUBTYPE[ord_samp], "SCLC-A"))
print(table(subtype$DCB, subtype$SCLC_subtype))
write.csv(subtype, "SCLC_subtype_by_inspection.csv", row.names = FALSE)
