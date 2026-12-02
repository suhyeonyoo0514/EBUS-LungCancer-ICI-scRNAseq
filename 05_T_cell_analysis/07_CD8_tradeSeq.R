# =============================================================================
# 07. Branch-dependent gene expression along the CD8 T cell lineages (tradeSeq patternTest; Figure 3G)
#
# Input : TNK_RDS (NK_T_subclusters.rds, 04_total_immune_analysis/02_immune_clustering_lv2.R; RNA counts and data)
#         TRAJ_RDS (CD8_trajectory_LN.rds, 06_CD8_trajectory.R; diffusion map, cell table, slingshot on DC1-8)
#         SAMPLE_TABLE (one row per sample: orig.ident, DCB = DCB / NDB)
# Steps : 1. 10,491 trajectory cells; 1,500 HVGs (vst) of these cells; raw counts
#         2. tradeSeq fitGAM (slingshot pseudotime and curve weights, nknots 6, set.seed(42); serial) -> patternTest,
#            BH-adjusted P (836 / 1,500 genes FDR < 0.05 in the original run)
#         3. Figure 3G: per-cell heatmap of 26 curated patternTest genes (FDR < 0.05); cells assigned to the lineage with the larger
#            curve weight (ties at random, set.seed(1)), ordered Temra end <- Tn -> CD8+T_CXCL13 end; log-normalised expression,
#            row z-score, moving average over 75 cells within each lineage, capped at +-2.5; top annotation: subtype density along
#            pseudotime, pseudotime, tissue, response (mLN only)
# Output: CD8_tradeSeq_gam.rds, CD8_patternTest.csv, CD8_patternTest_heatmap_genes.csv, Fig3G_CD8_patternTest_heatmap.png / .pdf
# Tools : Seurat 5.2.1, slingshot 2.14.0, tradeSeq 1.20.0, SingleCellExperiment, ComplexHeatmap 2.22.0, circlize
# =============================================================================
library(Seurat)
library(slingshot)
library(tradeSeq)
library(SingleCellExperiment)
library(ComplexHeatmap)
library(circlize)
source("../00_common/color.R")

TNK_RDS      <- "NK_T_subclusters.rds"
TRAJ_RDS     <- "CD8_trajectory_LN.rds"
SAMPLE_TABLE <- "sample_table.csv"

cc  <- readRDS(TRAJ_RDS); bc <- rownames(cc$dm@eigenvectors); df <- cc$df; sds <- cc$sds
pt  <- slingPseudotime(sds, na = FALSE); cw <- slingCurveWeights(sds)
stopifnot(identical(rownames(pt), bc))

## ---- 1. HVGs and counts ---------------------------------------------------------------------------------------------
obj <- readRDS(TNK_RDS); DefaultAssay(obj) <- "RNA"; obj <- tryCatch(JoinLayers(obj), error = function(e) obj)
sub <- subset(obj, cells = bc)
sub <- FindVariableFeatures(sub, selection.method = "vst", nfeatures = 1500, verbose = FALSE)
hvg <- VariableFeatures(sub)
cnts <- as.matrix(GetAssayData(sub, assay = "RNA", layer = "counts")[hvg, bc])
ex <- round(as.matrix(GetAssayData(sub, assay = "RNA", layer = "data")[hvg, bc]), 3)   # for the heatmap (rounded to 3 decimals)
rm(obj, sub); gc()

## ---- 2. tradeSeq ------------------------------------------------------------------------------------------------------
set.seed(42)
gam <- fitGAM(counts = cnts, pseudotime = pt, cellWeights = cw, nknots = 6, verbose = TRUE)   # serial
saveRDS(gam, "CD8_tradeSeq_gam.rds")
pat <- patternTest(gam)
pat$gene <- rownames(pat); pat$padj <- p.adjust(pat$pvalue, "BH"); pat <- pat[order(-pat$waldStat), ]
write.csv(pat[, c("gene","waldStat","df","pvalue","padj","fcMedian")], "CD8_patternTest.csv", row.names = FALSE)

## ---- 3. Figure 3G: per-cell heatmap ------------------------------------------------------------------------------------
FDR_CUT <- 0.05
CD8_COL <- setNames(TNK_SUBTYPE_COL[c("CD8+Tn_LEF1","CD8+Tem_GZMK","CD8+Trm_ZNF683","CD8+Temra_GZMH","CD8+T_CXCL13")],
                    c("CD8+Tn","CD8+Tem","CD8+Trm","CD8+Temra","CD8+Tex"))   # trajectory cluster labels (06_CD8_trajectory.R)
expr <- ex[, bc, drop = FALSE]; rm(ex)
end <- sapply(slingLineages(sds), tail, 1); iT <- grep("Temra", end); iX <- grep("Tex", end)   # Temra / CD8+T_CXCL13 lineage
stopifnot(length(iT) == 1, length(iX) == 1)

pat0 <- read.csv("CD8_patternTest.csv")
sig  <- pat0$gene[is.finite(pat0$waldStat) & !is.na(pat0$padj) & pat0$padj < FDR_CUT]
expr <- expr[rownames(expr) %in% sig, , drop = FALSE]

## cells: lineage with the larger curve weight; Temra lineage reversed, CD8+T_CXCL13 lineage forward
set.seed(1); L <- max.col(cw)   # ties (shared trunk, equal weights) split at random
oT <- which(L == iT); oT <- oT[order(pt[oT, iT], decreasing = TRUE)]
oX <- which(L == iX); oX <- oX[order(pt[oX, iX])]
ord <- c(oT, oX); nT <- length(oT)
ptcell <- pt[cbind(seq_len(nrow(pt)), L)][ord]

ez <- t(scale(t(expr[, ord]))); ez[is.na(ez)] <- 0
rollmat <- function(M, k) { n <- ncol(M); h <- k %/% 2
  a <- pmax(1, (1:n) - h); b <- pmin(n, (1:n) + h)
  cs <- cbind(0, t(apply(M, 1, cumsum)))
  sweep(cs[, b + 1, drop = FALSE] - cs[, a, drop = FALSE], 2, b - a + 1, "/") }
ez <- cbind(rollmat(ez[, 1:nT, drop = FALSE], 75),
            rollmat(ez[, (nT + 1):ncol(ez), drop = FALSE], 75))
ez[ez >  2.5] <-  2.5; ez[ez < -2.5] <- -2.5
rownames(ez) <- rownames(expr)

## gene blocks (cutree k = 3 of all FDR < 0.05 genes), named by the segment with the highest mean z (written to the gene table)
hc <- hclust(as.dist(1 - cor(t(ez), use = "pairwise.complete.obs")), method = "ward.D2")
cl <- cutree(hc, k = 3)
seg <- list(TemraEnd = 1:round(ncol(ez) * 0.06),
            TnMid    = round(nT - ncol(ez) * 0.03):round(nT + ncol(ez) * 0.03),
            TexEnd   = (ncol(ez) - round(ncol(ez) * 0.06)):ncol(ez))
prof <- t(sapply(sort(unique(cl)), function(g)
  sapply(seg, function(i) mean(ez[cl == g, i, drop = FALSE]))))
rownames(prof) <- sort(unique(cl))
lab  <- c(TemraEnd = "Temra-end", TnMid = "Tn / mid", TexEnd = "Tex-end")
peak <- colnames(prof)[max.col(prof)]
nm   <- lab[peak]
if (anyDuplicated(nm)) nm <- paste0(nm, " (", ave(seq_along(nm), nm, FUN = seq_along), ")")
names(nm) <- rownames(prof)
lev <- nm[order(match(peak, c("TemraEnd","TnMid","TexEnd")))]
gblock <- factor(unname(nm[as.character(cl)]), levels = unname(lev))
names(gblock) <- rownames(ez)

## 26 curated markers shown (all patternTest FDR < 0.05)
pick <- c("TCF7","LEF1","SELL","IL7R", "KLRG1","CX3CR1","TBX21","TGFBR3","KLF2", "FCGR3A","FCRL6","SPON2","S1PR5","NKG7","PRSS23", "ITGAE","ZNF683","RGS1",
          "PDCD1","HAVCR2","TIGIT","CTLA4","LAG3","TOX","ENTPD1", "MKI67")
stopifnot(all(pick %in% rownames(ez)))
ez <- ez[pick, , drop = FALSE]; expr <- expr[pick, , drop = FALSE]
gblock <- droplevels(gblock[pick])

w <- setNames(pat0$waldStat, pat0$gene)

## column annotations: subtype density, pseudotime, tissue, response (DCB shown for mLN cells only)
ctv  <- as.character(df$cd8grp)[ord]
tisv <- as.character(df$Tissue2)[ord]
smp  <- as.character(df$orig.ident)[ord]
cl_s <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE, check.names = FALSE)
dcbv <- cl_s$DCB[match(smp, cl_s$orig.ident)]
dcbv[is.na(dcbv) | dcbv == ""] <- "NA"
dcbv[tisv == "nLN"] <- "NA"
pt_col <- colorRamp2(seq(min(ptcell), max(ptcell), length.out = 5),
                     viridisLite::viridis(5, option = "C"))
## cells per unit pseudotime of each subtype within each lineage half (density x n cells), at each column's pseudotime;
## smoothed by a 301-column moving average within each half
Ydens <- matrix(0, length(CD8_COL), ncol(ez), dimnames = list(names(CD8_COL), NULL))
for (h in list(1:nT, (nT + 1):ncol(ez))) for (g in names(CD8_COL)) {
  x <- ptcell[h][ctv[h] == g]; if (length(x) < 2) next
  de <- density(x, from = 0, to = max(ptcell))
  Ydens[g, h] <- approx(de$x, de$y * length(x), xout = ptcell[h], rule = 2)$y }
Ydens <- cbind(rollmat(Ydens[, 1:nT, drop = FALSE], 301), rollmat(Ydens[, (nT + 1):ncol(ez), drop = FALSE], 301))
rownames(Ydens) <- names(CD8_COL)
YMAX <- max(Ydens)
dens_fun <- AnnotationFunction(fun = function(index, k, n) {
    pushViewport(viewport(xscale = c(0.5, length(index) + 0.5), yscale = c(0, YMAX * 1.05)))
    xs <- seq_along(index)
    for (g in names(CD8_COL)) { y <- Ydens[g, index]; if (all(y == 0)) next
      grid.polygon(c(xs[1], xs, xs[length(xs)]), c(0, y, 0), default.units = "native",
                   gp = gpar(fill = adjustcolor(CD8_COL[[g]], 0.6), col = "black", lwd = 0.4)) }
    grid.rect(gp = gpar(fill = NA, col = "black", lwd = 0.5))
    if (k == 1) { at <- seq(0, YMAX * 1.05, by = 1e5)    # ticks 0 / 100k / 200k as in the final figure
                  grid.yaxis(at = at, label = ifelse(at == 0, "0", paste0(at / 1000, "k")), gp = gpar(fontsize = 5)) }
    popViewport() },
  var_import = list(Ydens, YMAX, CD8_COL), subsettable = TRUE, which = "column", height = unit(14, "mm"), n = ncol(ez))
## the subtype colours of the density track are not given a legend (the final figure has none; same colours as Figure 3E)
## annotation names and legend titles as in the final figure (Illustrator wording)
LAB_FIG3G <- c(celltype = "cells / pseudotime", pseudotime = "pseudotime", Tissue_origin = "Tissue", DCB = "DCB")
LGD_FIG3G <- c(pseudotime = "Pseudotime", Tissue_origin = "Tissue", DCB = "DCB")
lgd_par <- list(title_gp = gpar(fontsize = 7, fontface = "bold"), labels_gp = gpar(fontsize = 6),
                grid_height = unit(3, "mm"), grid_width = unit(3, "mm"))
top_ann <- HeatmapAnnotation(
  celltype = dens_fun,
  pseudotime = ptcell, Tissue_origin = tisv, DCB = dcbv,
  col = list(pseudotime = pt_col,
             Tissue_origin = LN_TISSUE_COL,
             DCB = c(DCB_COL, `NA` = "#E8E8E8")),
  annotation_label = unname(LAB_FIG3G),
  annotation_name_gp = gpar(fontsize = 6), simple_anno_size = unit(2.2, "mm"),
  annotation_legend_param = lapply(LGD_FIG3G, function(t) c(lgd_par, title = t)))
col_split <- factor(c(rep("Temra axis", nT), rep("Tex axis", ncol(ez) - nT)),
                    levels = c("Temra axis", "Tex axis"))
ht <- Heatmap(ez, name = "row z",
  col = colorRamp2(c(-2,-1,0,1,2), ZSCORE_ROW_COL),
  cluster_columns = FALSE, column_split = col_split, cluster_column_slices = FALSE,
  column_gap = unit(2, "mm"),
  row_split = NULL,
  cluster_rows = TRUE,
  clustering_distance_rows = "pearson", clustering_method_rows = "ward.D2",
  show_row_dend = TRUE, row_dend_width = unit(6, "mm"),
  row_title_gp = gpar(fontsize = 8, fontface = "bold"), row_gap = unit(1.5, "mm"),
  show_row_names = TRUE, row_names_gp = gpar(fontsize = 6.5, fontface = "italic"),
  show_column_names = FALSE, top_annotation = top_ann,
  column_title_gp = gpar(fontsize = 8, fontface = "bold"),
  heatmap_legend_param = list(title_gp = gpar(fontsize = 7, fontface = "bold"),
                              labels_gp = gpar(fontsize = 6),
                              grid_width = unit(3, "mm"), legend_height = unit(1.6, "cm")),
  use_raster = TRUE, raster_quality = 3)
ttl <- sprintf("PatternTest (FDR < %.2f)", FDR_CUT)    # title as in the final figure
png("Fig3G_CD8_patternTest_heatmap.png", width = 5, height = 5.6, units = "in", res = 600, bg = "white")
draw(ht, merge_legend = TRUE, column_title = ttl,
     column_title_gp = gpar(fontsize = 8, fontface = "bold"),
     padding = unit(c(1, 1, 1, 1), "mm")); invisible(dev.off())
pdf("Fig3G_CD8_patternTest_heatmap.pdf", width = 5, height = 5.6, bg = "white")
draw(ht, merge_legend = TRUE, column_title = ttl,
     column_title_gp = gpar(fontsize = 8, fontface = "bold"),
     padding = unit(c(1, 1, 1, 1), "mm")); invisible(dev.off())
write.csv(data.frame(gene = names(gblock), block = as.character(gblock),
                     waldStat = unname(w[names(gblock)])),
          "CD8_patternTest_heatmap_genes.csv", row.names = FALSE)
