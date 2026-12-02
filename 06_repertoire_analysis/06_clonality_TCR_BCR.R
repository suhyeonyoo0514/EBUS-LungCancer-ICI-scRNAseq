# =============================================================================
# 06. Per-sample TCR and BCR clonality (Figure S8A)
#
# Input : REP_RDS (TCR_BCR_seuratlist_cloneCallby_CTaa_processed.rds, 01_scRepertoire_clonotypes.R)
#         SAMPLE_TABLE (one row per sample: orig.ident, Analysis_status, Histology, DCB = DCB / NDB)
# Steps : 1. cell tables of the TCR ($tcr) and BCR ($bcr) objects (clonotype columns + imm_anno_lv2); also used by 07
#         2. cells with a paired clonotype (CTaa), AMB, MT_high, Unassigned, NK_CD16 and NK_NCAM1 excluded; samples with
#            >= MIN such cells per chain; clonality = 1 - normalized Shannon entropy of clonotype frequencies
#            (1 + sum(p log p) / log(number of clonotypes))
#         3. Core samples with DCB / NDB and both chains: Spearman correlation of TCR vs BCR clonality (nominal P)
# Output: tcr_cells_meta.txt.gz, bcr_cells_meta.txt.gz, TCR_BCR_clonality_corr.csv, FigS_TCR_BCR_clonality_corr.png / .pdf
# Tools : Seurat 5.2.1, ggplot2, ragg
# =============================================================================
suppressMessages({ library(Seurat); library(ggplot2) })
source("../00_common/color.R")

REP_RDS      <- "TCR_BCR_seuratlist_cloneCallby_CTaa_processed.rds"
SAMPLE_TABLE <- "sample_table.csv"
TC  <- "tcr_cells_meta.txt.gz"
BC  <- "bcr_cells_meta.txt.gz"
MIN <- 20                                   # samples with >= MIN clonotype-detected cells per chain

## =============================================================================================
## 1. Cell tables
## =============================================================================================
rep <- readRDS(REP_RDS)
for (x in list(c("tcr", TC), c("bcr", BC))) {
  md <- rep[[x[1]]]@meta.data
  d <- cbind(cell = rownames(md), md[, intersect(c("orig.ident", "CTaa", "CTgene", "CTstrict", "cloneSize2", "clonalFrequency", "imm_anno_lv2"), colnames(md))])
  con <- gzfile(x[2], "w"); write.table(d, con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)
}
rm(rep); gc()

## =============================================================================================
## 2-3. Clonality and TCR-BCR correlation
## =============================================================================================
clon <- function(x) { p <- as.numeric(table(x)); p <- p / sum(p); if (length(p) <= 1) return(NA_real_); 1 + sum(p * log(p)) / log(length(p)) }
# same exclusions as the STARTRAC analysis (T: T cell subtypes only; B: AMB excluded)
EXCL <- c("AMB", "MT_high", "Unassigned", "NK_CD16", "NK_NCAM1")
per <- function(f, chain) {
  x <- read.delim(f, check.names = FALSE); x <- x[!is.na(x$CTaa) & x$CTaa != "" & !x$imm_anno_lv2 %in% EXCL, ]
  s <- split(x$CTaa, x$orig.ident); s <- s[lengths(s) >= MIN]
  data.frame(orig.ident = names(s), chain = chain, n_cells = lengths(s), n_clones = sapply(s, function(z) length(unique(z))), clonality = sapply(s, clon))
}
d <- rbind(per(TC, "TCR"), per(BC, "BCR"))
cl <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE)
cl <- cl[cl$orig.ident %in% unique(d$orig.ident), ]; cl <- cl[cl$Analysis_status == "Core" & cl$DCB %in% c("DCB", "NDB"), ]
w <- merge(d[d$chain == "TCR", c("orig.ident", "clonality")], d[d$chain == "BCR", c("orig.ident", "clonality")], by = "orig.ident", suffixes = c("_TCR", "_BCR"))
w <- merge(w, cl[, c("orig.ident", "DCB", "Histology")]); w$DCB <- factor(w$DCB, c("DCB", "NDB"))
ct <- suppressWarnings(cor.test(w$clonality_TCR, w$clonality_BCR, method = "spearman"))
write.csv(w, "TCR_BCR_clonality_corr.csv", row.names = FALSE)
cat("n =", nrow(w), "| DCB", sum(w$DCB == "DCB"), "NDB", sum(w$DCB == "NDB"), "| rho =", round(ct$estimate, 2), "P =", signif(ct$p.value, 2), "\n")

lab <- sprintf("Spearman ρ = %.2f\nP = %.2g\nn = %d", ct$estimate, ct$p.value, nrow(w))
p <- ggplot(w, aes(clonality_TCR, clonality_BCR)) +
  geom_point(aes(colour = DCB), size = 1.3, alpha = 0.9, stroke = 0) +
  annotate("text", x = Inf, y = Inf, label = lab, hjust = 1.05, vjust = 1.2, size = 6 / .pt, family = "Arial", lineheight = 0.9) +
  scale_colour_manual(values = DCB_COL, name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.05))) +
  labs(x = "TCR clonality", y = "BCR clonality") +   # no caption (removed in the final figure; definition in the header)
  theme_classic(base_size = 7, base_family = "Arial") +
  theme(axis.text = element_text(colour = "black"), legend.position = c(0.85, 0.55), legend.key.size = unit(3, "mm"))
ggsave("FigS_TCR_BCR_clonality_corr.png", p, width = 55 / 25.4, height = 50 / 25.4, dpi = 600, bg = "white", device = ragg::agg_png)
ggsave("FigS_TCR_BCR_clonality_corr.pdf", p, width = 55 / 25.4, height = 50 / 25.4, bg = "white", device = cairo_pdf)
