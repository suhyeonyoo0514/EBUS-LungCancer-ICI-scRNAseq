# =============================================================================
# 07. Clones and IGH isotypes of memory B cells (Bm_TNFRSF13B) by response (Figure S8B, S8C)
#
# Input : BC (bcr_cells_meta.txt.gz, 06_clonality_TCR_BCR.R; BCR clonotype columns + imm_anno_lv2 per B/plasma cell)
#         SAMPLE_TABLE (one row per sample: orig.ident, Analysis_status, Histology, DCB = DCB / NDB)
# Steps : 1. Bm_TNFRSF13B cells with a paired BCR clonotype (CTaa), NSCLC (LUAD / LUSC) Core samples with DCB / NDB,
#            samples with >= MIN such cells; IGH constant gene = 4th field of the heavy-chain CTgene (IGHM ... IGHA2)
#            Figure S8B: response strip; clones per sample stacked by clone size (clone = unique CTaa within the sample,
#            size from the Bm cells only); IGH isotype composition (% of Bm cells with an IGH constant gene)
#            isotype class (IgM / IgD / IgG / IgA) % per sample: DCB vs NDB, two-sided Wilcoxon rank-sum (nominal P)
#         2. Figure S8C: IgM / IgG / IgA % per sample, DCB vs NDB box plots with Wilcoxon P
# Output: bm_tnfrsf13b_isotype_bySample.csv, bm_tnfrsf13b_isotype_stats.csv,
#         Fig4_bm_tnfrsf13b_clone_isotype_bySample.png / .pdf (S8B), Fig4_bm_tnfrsf13b_isotype_class_box.png / .pdf (S8C)
# Tools : ggplot2, patchwork, ragg
# =============================================================================
suppressMessages({ library(ggplot2); library(patchwork) })
source("../00_common/color.R")

BC           <- "bcr_cells_meta.txt.gz"
SAMPLE_TABLE <- "sample_table.csv"
CT  <- "Bm_TNFRSF13B"; TAG <- tolower(CT); SHORT <- sub("_.*$", "", CT)   # lv2 subtype; file tag; axis label ("Bm")
MIN <- 3
LV  <- c("Single (0 < X <= 1)", "Small (1 < X <= 5)", "Medium (5 < X <= 10)", "Large (10 < X <= 20)", "Hyperexpanded (20 < X <= Inf)")
PAL <- CLONE_SIZE_COL[LV]
## display labels of the final figure (Illustrator wording; Figure S8B), clone-size bins unchanged
LAB_CLONE <- c("Hyperexpanded (20 < X <= Inf)" = "Hyperexp. (>20)", "Large (10 < X <= 20)" = "Large (11–20)",
               "Medium (5 < X <= 10)" = "Medium (6–10)", "Small (1 < X <= 5)" = "Small (2–5)",
               "Single (0 < X <= 1)" = "Single (1)")
ISO <- c("IGHM", "IGHD", "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2")
IPAL <- IGH_ISOTYPE_COL
cls <- c(IGHM = "IgM", IGHD = "IgD", IGHG1 = "IgG", IGHG2 = "IgG", IGHG3 = "IgG", IGHG4 = "IgG", IGHA1 = "IgA", IGHA2 = "IgA")
sample_table <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE)

## =============================================================================================
## 1. Figure S8B: clones and IGH isotypes per sample; isotype class statistics
## =============================================================================================
b <- read.delim(BC, check.names = FALSE)
b <- b[b$imm_anno_lv2 == CT & !is.na(b$CTaa) & b$CTaa != "", ]
b$iso <- sapply(strsplit(sub("_.*$", "", b$CTgene), ".", fixed = TRUE), function(z) if (length(z) >= 4) z[4] else NA); b$iso[!b$iso %in% ISO] <- NA
cl <- sample_table[sample_table$orig.ident %in% unique(b$orig.ident), ]
cl <- cl[cl$Analysis_status == "Core" & cl$Histology %in% c("LUAD", "LUSC") & cl$DCB %in% c("DCB", "NDB"), ]
b <- b[b$orig.ident %in% cl$orig.ident, ]
nc <- table(b$orig.ident); cl <- cl[cl$orig.ident %in% names(nc)[nc >= MIN], ]; b <- b[b$orig.ident %in% cl$orig.ident, ]
cat(CT, "| samples:", nrow(cl), "| DCB", sum(cl$DCB == "DCB"), "NDB", sum(cl$DCB == "NDB"), "| BCR+ cells:", nrow(b), "\n")

# clone counts (clone = unique CTaa within sample)
cs <- aggregate(cell ~ orig.ident + CTaa, b, length); names(cs)[3] <- "n"
cs$size <- cut(cs$n, c(0, 1, 5, 10, 20, Inf), labels = LV)
C <- as.data.frame(table(orig.ident = cs$orig.ident, size = cs$size)); C$size <- factor(C$size, LV)
# isotype %
bi <- b[!is.na(b$iso), ]
I <- as.data.frame(prop.table(table(orig.ident = bi$orig.ident, iso = bi$iso), 1) * 100); I$iso <- factor(I$iso, ISO)
write.csv(I, sprintf("%s_isotype_bySample.csv", TAG), row.names = FALSE)

# sample order: DCB first, then by total clone count
tot <- tapply(C$Freq, C$orig.ident, sum)
cl$tot <- tot[cl$orig.ident]; cl$ncell <- as.integer(nc[cl$orig.ident]); cl <- cl[order(cl$DCB, -cl$tot), ]
ORD <- cl$orig.ident; cl$DCB <- factor(cl$DCB, c("DCB", "NDB"))
C$orig.ident <- factor(C$orig.ident, ORD); I$orig.ident <- factor(I$orig.ident, ORD); cl$orig.ident <- factor(cl$orig.ident, ORD)

# isotype class % by response
bi$cls <- cls[bi$iso]
pr <- prop.table(table(bi$cls, bi$orig.ident), 2) * 100; pr <- pr[c("IgM", "IgD", "IgG", "IgA")[c("IgM", "IgD", "IgG", "IgA") %in% rownames(pr)], , drop = FALSE]
info <- cl[match(colnames(pr), as.character(cl$orig.ident)), ]
S <- data.frame(class = rownames(pr), nD = sum(info$DCB == "DCB"), nN = sum(info$DCB == "NDB"),
                mean_DCB = rowMeans(pr[, info$DCB == "DCB", drop = FALSE]), mean_NDB = rowMeans(pr[, info$DCB == "NDB", drop = FALSE]),
                P_wilcox = sapply(rownames(pr), function(k) suppressWarnings(wilcox.test(pr[k, ] ~ info$DCB)$p.value)))
write.csv(S, sprintf("%s_isotype_stats.csv", TAG), row.names = FALSE)
print(transform(S, mean_DCB = round(mean_DCB, 1), mean_NDB = round(mean_NDB, 1), P_wilcox = signif(P_wilcox, 2)), row.names = FALSE)

th <- theme_classic(base_size = 7, base_family = "Arial") + theme(axis.text = element_text(colour = "black"), legend.key.size = unit(3, "mm"), legend.text = element_text(size = 6))
pa <- ggplot(cl, aes(orig.ident, 1, fill = DCB)) + geom_tile() + scale_fill_manual(values = DCB_COL, name = NULL) +
  scale_y_continuous(expand = c(0, 0)) + scale_x_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) + th +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank())
p1 <- ggplot(C, aes(orig.ident, Freq, fill = size)) + geom_col(width = 0.8) + scale_fill_manual(values = PAL, labels = function(x) LAB_CLONE[x], name = "Clone size") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) + labs(x = NULL, y = sprintf("%s clones (n)", SHORT)) + th +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
p2 <- ggplot(I, aes(orig.ident, Freq, fill = iso)) + geom_col(width = 0.8) + scale_fill_manual(values = IPAL, name = "IGH isotype") +
  scale_y_continuous(expand = c(0, 0)) + labs(x = NULL, y = sprintf("Isotype (%% of %s cells)", SHORT)) + th +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5.5))
p <- pa / p1 / p2 + plot_layout(heights = c(0.08, 1, 1), guides = "collect")
ggsave(sprintf("Fig4_%s_clone_isotype_bySample.png", TAG), p, width = 120 / 25.4, height = 90 / 25.4, dpi = 600, bg = "white", device = ragg::agg_png)
ggsave(sprintf("Fig4_%s_clone_isotype_bySample.pdf", TAG), p, width = 120 / 25.4, height = 90 / 25.4, bg = "white", device = cairo_pdf)

## =============================================================================================
## 2. Figure S8C: IgM / IgG / IgA % of Bm cells, DCB vs NDB
## =============================================================================================
I <- read.csv(sprintf("%s_isotype_bySample.csv", TAG))
I$cls <- factor(cls[I$iso], c("IgM", "IgG", "IgA"))
L <- aggregate(Freq ~ orig.ident + cls, I[!is.na(I$cls), ], sum)
L$DCB <- factor(sample_table$DCB[match(L$orig.ident, sample_table$orig.ident)], c("DCB", "NDB"))
S <- do.call(rbind, lapply(split(L, L$cls), function(z) data.frame(cls = z$cls[1], t = sprintf("P = %.2g", wilcox.test(Freq ~ DCB, z)$p.value))))
p <- ggplot(L, aes(DCB, Freq, fill = DCB)) + geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.25, alpha = 0.85) +
  geom_jitter(width = 0.12, size = 0.9, colour = "grey20", stroke = 0) +
  geom_text(data = S, aes(x = 1.5, y = Inf, label = t), inherit.aes = FALSE, vjust = 1.3, size = 6 / .pt, family = "Arial") +
  facet_wrap(~ cls) + scale_fill_manual(values = DCB_COL, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) + labs(x = NULL, y = sprintf("%% of %s cells (BCR+)", sub("_.*$", "", CT))) +
  theme_classic(base_size = 7, base_family = "Arial") + theme(axis.text = element_text(colour = "black"),
  strip.background = element_rect(fill = "grey92", colour = "grey30", linewidth = 0.3), strip.text = element_text(face = "bold"))
ggsave(sprintf("Fig4_%s_isotype_class_box.png", TAG), p, width = 75 / 25.4, height = 45 / 25.4, dpi = 600, bg = "white", device = ragg::agg_png)
ggsave(sprintf("Fig4_%s_isotype_class_box.pdf", TAG), p, width = 75 / 25.4, height = 45 / 25.4, bg = "white", device = cairo_pdf)
print(S, row.names = FALSE)
