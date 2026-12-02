# =============================================================================
# 05. Tissue distribution of T/NK subtypes: ratio of observed to expected cell numbers (Ro/e; Figure S7D)
#
# Input : CELLS (total_immune_cells_lv1_lv2.txt.gz, 04_total_immune_analysis/02_immune_clustering_lv2.R; cell_lineage, orig.ident, imm_anno_lv2)
#         SAMPLE_TABLE (one row per sample: orig.ident, Analysis_status, Tissue_origin, Histology, DCB, Platform, Treatment_status)
# Steps : 1. tissue groups: mLN = Metastatic LN, Core, LUAD / LUSC (n = 17);
#            Other tumor site = Tumor Lung, Bronchus, Metastatic Liver, pretreatment, non-SCLC (n = 7; malignant pleural effusion not included);
#            nLN = Normal LN (n = 3)
#         2. NK/T cells, 14 subtypes (MT_high, AMB, Unassigned excluded), no minimum cell number
#         3. Ro/e = observed / expected, expected = row total x column total / grand total of the subtype x sample table
#            (Zhang et al., 2018); per sample, then median per tissue group
#         4. two-sided Wilcoxon rank-sum test of per-sample Ro/e between tissue groups (per subtype; BH over all tests)
#         5. Figure S7D: median Ro/e heatmap (colour log2 Ro/e capped at 0.25-4; symbols +++ > 3, ++ 1-3, + 0.5-1, +- < 0.5, - = 0)
# Output: TNK_RoE_per_sample.csv, TNK_RoE_samples.csv, TNK_RoE_per_sample_wilcox.csv, TNK_RoE_sample_median.csv,
#         FigS7D_TNK_RoE_heatmap.png / .pdf
# Tools : dplyr, ggplot2, ragg
# =============================================================================
library(dplyr)
library(ggplot2)
source("../00_common/color.R")

CELLS        <- "total_immune_cells_lv1_lv2.txt.gz"
SAMPLE_TABLE <- "sample_table.csv"

## ---- 1. cells and tissue groups --------------------------------------------------------------------------------
md <- read.delim(CELLS, check.names = FALSE, stringsAsFactors = FALSE)
md <- md[md$cell_lineage == "NK/T", ]
cl <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE, check.names = FALSE)
CLIN <- c("Analysis_status", "Tissue_origin", "Histology", "DCB", "Platform", "Treatment_status")
md[, CLIN] <- cl[match(md$orig.ident, cl$orig.ident), CLIN]
CP <- c("AMB","MT_high","Unassigned")

OTHER <- c("Tumor Lung","Metastatic Liver","Bronchus")   # malignant pleural effusion not included
s <- distinct(md[, c("orig.ident","Tissue_origin","Analysis_status","Histology","DCB","Platform","Treatment_status")])
s$grp <- NA_character_
s$grp[s$Tissue_origin == "Metastatic LN" & s$Analysis_status == "Core" &
      s$Histology %in% c("LUAD","LUSC")]                                            <- "mLN"
s$grp[s$Tissue_origin %in% OTHER & s$Treatment_status == "pre" & s$Histology != "SCLC"] <- "Other tumor site"
s$grp[s$Tissue_origin == "Normal LN"]                                              <- "nLN"
use <- s %>% filter(!is.na(grp))
LEV <- c("mLN","Other tumor site","nLN")
ST <- names(TNK_SUBTYPE_COL)

d <- md %>% filter(orig.ident %in% use$orig.ident, !(imm_anno_lv2 %in% CP))
stopifnot(setequal(unique(d$imm_anno_lv2), ST))
d$subtype <- factor(d$imm_anno_lv2, levels = ST)
d$grp <- factor(use$grp[match(d$orig.ident, use$orig.ident)], levels = LEV)

roe <- function(tab) { E <- outer(rowSums(tab), colSums(tab)) / sum(tab); list(O = tab, E = E, R = tab / E) }
melt3 <- function(r, col) {
  data.frame(subtype = rep(rownames(r$O), ncol(r$O)), col = rep(colnames(r$O), each = nrow(r$O)),
             observed = as.vector(r$O), expected = as.vector(r$E), Roe = as.vector(r$R)) %>%
    rename(!!col := col)
}

## ---- 2. per-sample Ro/e ---------------------------------------------------------------------------------------
rs <- roe(unclass(table(d$subtype, d$orig.ident)))
ps <- melt3(rs, "orig.ident") %>%
  left_join(use[, c("orig.ident","grp","Tissue_origin","Histology")], by = "orig.ident") %>%
  left_join(count(d, orig.ident, name = "n_cells_sample"), by = "orig.ident") %>%
  mutate(subtype = factor(subtype, levels = ST), grp = factor(grp, levels = LEV)) %>%
  arrange(subtype, grp, orig.ident)
write.csv(ps, "TNK_RoE_per_sample.csv", row.names = FALSE)
smp <- use %>% left_join(count(d, orig.ident, name = "n_TNK_cells"), by = "orig.ident") %>%
  mutate(grp = factor(grp, levels = LEV)) %>% arrange(grp, Tissue_origin, Histology, orig.ident)
write.csv(smp, "TNK_RoE_samples.csv", row.names = FALSE)

## ---- 3. Wilcoxon rank-sum between tissue groups (per-sample Ro/e) ---------------------------------------------------
PAIRS <- list(c("mLN","Other tumor site"), c("Other tumor site","nLN"), c("mLN","nLN"))
st <- do.call(rbind, lapply(ST, function(ct) do.call(rbind, lapply(seq_along(PAIRS), function(j) {
  a <- ps$Roe[ps$subtype == ct & ps$grp == PAIRS[[j]][1]]
  b <- ps$Roe[ps$subtype == ct & ps$grp == PAIRS[[j]][2]]
  data.frame(subtype = ct, group1 = PAIRS[[j]][1], group2 = PAIRS[[j]][2], level = j,
             n1 = length(a), n2 = length(b), median1 = median(a), median2 = median(b),
             P = suppressWarnings(wilcox.test(a, b)$p.value))
}))))
st$FDR_BH_all <- p.adjust(st$P, method = "BH")
st$subtype <- factor(st$subtype, levels = ST)
write.csv(st, "TNK_RoE_per_sample_wilcox.csv", row.names = FALSE)

## ---- 4. median per tissue group -------------------------------------------------------------------------------
med <- ps %>% group_by(subtype, grp) %>% summarise(Roe = median(Roe), n_samples = n(), .groups = "drop")
write.csv(med, "TNK_RoE_sample_median.csv", row.names = FALSE)

## ---- 5. Figure S7D: heatmap of median Ro/e (subtypes = columns, tissues = rows, mLN on top) ---------------------
LIN <- setNames(c(rep("CD8 T", 6), rep("CD4 T", 4), rep("NK", 2), rep("Cycling / ISG", 2)), ST)
sym <- function(r) ifelse(r == 0, "−", ifelse(r < 0.5, "±", ifelse(r <= 1, "+", ifelse(r <= 3, "++", "+++"))))
n <- distinct(med, grp, n_samples)
ylab <- setNames(sprintf("%s (n = %d)", LEV, n$n_samples[match(LEV, n$grp)]), LEV)
h <- med %>% mutate(subtype = factor(subtype, levels = ST), lineage = factor(LIN[as.character(subtype)], levels = unique(LIN)),
                    tis = factor(grp, levels = rev(LEV)), l2 = pmin(pmax(log2(Roe), -2), 2), sym = sym(Roe), dark = abs(l2) >= 1.3)
g <- ggplot(h, aes(subtype, tis)) +
  geom_tile(aes(fill = l2), colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sym, colour = dark), size = 1.9, fontface = "bold", family = "Arial") +
  facet_grid(. ~ lineage, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = ZSCORE_COL[1], mid = ZSCORE_COL[3], high = ZSCORE_COL[5], midpoint = 0, limits = c(-2, 2),
                       breaks = log2(c(0.25, 1, 4)), labels = c("≤0.25", "1", "≥4"), name = "Ro/e",
                       guide = guide_colourbar(theme = theme(legend.key.width = unit(1.6, "mm"), legend.key.height = unit(9, "mm")))) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey10"), guide = "none") +
  scale_y_discrete(labels = ylab, expand = c(0, 0)) + scale_x_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL, caption = "+++ >3   ++ 1–3   + 0.5–1   ± <0.5") +
  theme_minimal(base_size = 5, base_family = "Arial") +
  theme(panel.grid = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(size = 4.6, colour = "black", angle = 90, hjust = 1, vjust = 0.5, margin = margin(t = 1)),
        axis.text.y = element_text(size = 4.8, colour = "black", margin = margin(r = 1)),
        strip.text = element_blank(), panel.spacing.x = unit(0.8, "mm"),
        legend.position = "right", legend.title = element_text(size = 4.8), legend.text = element_text(size = 4.4),
        legend.margin = margin(0, 0, 0, 1), legend.box.spacing = unit(1, "mm"),
        plot.caption.position = "plot", plot.caption = element_text(size = 4.4, colour = "grey25", hjust = 0.5, margin = margin(t = 1)),
        plot.margin = margin(1, 1, 1, 1))
ggsave("FigS7D_TNK_RoE_heatmap.pdf", g, width = 67.7, height = 42.3, units = "mm", device = cairo_pdf, bg = "white")
ggsave("FigS7D_TNK_RoE_heatmap.png", g, width = 67.7, height = 42.3, units = "mm", dpi = 600, device = ragg::agg_png, bg = "white")
