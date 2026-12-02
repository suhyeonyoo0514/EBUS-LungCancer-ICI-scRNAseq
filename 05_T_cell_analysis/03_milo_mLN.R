# =============================================================================
# 03. Differential abundance of T/NK neighbourhoods between DCB and NDB metastatic lymph nodes (Milo; Figure 3C, Figure S7E)
#
# Input : TNK_RDS (NK_T_subclusters.rds, 04_total_immune_analysis/02_immune_clustering_lv2.R; Harmony and integrated.umap reductions)
#         SAMPLE_TABLE (one row per sample: orig.ident, Analysis_status, Histology, Tissue_origin, Treatment_status, DCB = DCB / NDB,
#           Platform = 3P / 5P)
# Steps : 1. cells: Core, LUAD / LUSC, Metastatic LN, pretreatment, DCB / NDB known, Unassigned / MT_high / AMB excluded;
#            samples with > 50 such cells
#         2. Milo: kNN graph on Harmony PCs 1-35 (k = round(2.3 x number of samples)), refined neighbourhoods (prop 0.2; set.seed(1)),
#            counts per sample, testNhoods ~ Platform + DCB (reference NDB; Platform dropped if one level), TMM,
#            graph-overlap spatial FDR; neighbourhood label = majority imm_anno_lv2, "Mixed" if its fraction < 0.7
#         3. Figure 3C: neighbourhood logFC per subtype (Mixed excluded), coloured if SpatialFDR < 0.1
#         4. Figure S7E: neighbourhoods on the T/NK UMAP (index cells), size = neighbourhood size, fill = logFC if SpatialFDR < 0.1
# Output: TNK_milo_mLN_DA.rds (DA table), TNK_milo_mLN_design.csv, Fig3C_TNK_milo_mLN_beeswarm.png / .pdf,
#         FigS7E_TNK_milo_mLN_nhood_graph.png / .pdf
# Tools : miloR 2.2.0, SingleCellExperiment, Seurat 5.2.1, igraph, vipor, ggplot2, ragg
# =============================================================================
library(miloR)
library(SingleCellExperiment)
library(Seurat)
library(dplyr)
library(ggplot2)
source("../00_common/color.R")

TNK_RDS      <- "NK_T_subclusters.rds"
SAMPLE_TABLE <- "sample_table.csv"

ANNO    <- "imm_anno_lv2"
EXCLUDE <- c("Unassigned","MT_high","AMB")
FMIN    <- 50
DD      <- 35
FDR     <- 0.1

## ---- 1. cells and samples --------------------------------------------------------------------------------------
t <- readRDS(TNK_RDS)
cl <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE, check.names = FALSE)
for (v in c("Analysis_status", "Histology", "Tissue_origin", "Treatment_status", "DCB", "Platform"))
  t[[v]] <- cl[[v]][match(t$orig.ident, cl$orig.ident)]
DefaultAssay(t) <- "RNA"
t[["RNA"]] <- tryCatch(JoinLayers(t[["RNA"]]), error = function(e) t[["RNA"]])
md <- t@meta.data
keep0 <- md$Analysis_status == "Core" & md$Histology %in% c("LUAD","LUSC") &
         md$Tissue_origin %in% "Metastatic LN" & md$Treatment_status %in% "pre" &
         !(md[[ANNO]] %in% EXCLUDE) & md$DCB %in% c("DCB","NDB")
cnt <- table(md$orig.ident[keep0])
keep_samp  <- names(cnt)[cnt > FMIN]
cells_keep <- rownames(md)[keep0 & md$orig.ident %in% keep_samp]
sub.f <- subset(t, cells = cells_keep)
sub.f$imm_anno_lv2 <- droplevels(factor(sub.f$imm_anno_lv2))
rm(t); gc()
N <- length(unique(sub.f$orig.ident)); k <- round(2.3 * N)

## ---- 2. Milo -----------------------------------------------------------------------------------------------------
sce <- as.SingleCellExperiment(sub.f)
milo.obj <- Milo(sce)
milo.obj <- buildGraph(milo.obj, k = k, d = DD, reduced.dim = "HARMONY")
set.seed(1)
milo.obj <- makeNhoods(milo.obj, k = k, d = DD, refined = TRUE, prop = 0.2, reduced_dims = "HARMONY")
milo.obj <- countCells(milo.obj, meta.data = data.frame(colData(milo.obj)), samples = "orig.ident")
milo.obj <- calcNhoodDistance(milo.obj, d = DD, reduced.dim = "HARMONY")

design <- data.frame(colData(milo.obj))[, c("orig.ident","DCB","Platform")]
design$DCB <- relevel(as.factor(as.character(design$DCB)), ref = "NDB")   # logFC > 0 = higher in DCB
design <- distinct(design); rownames(design) <- design$orig.ident
covars <- if (length(unique(design$Platform)) > 1) "Platform" else c()
## model (edgeR NB GLM on neighbourhood counts, TMM): ~ Platform + DCB (reference NDB); ~ DCB if a single platform
form <- as.formula(paste("~", paste(c(covars, "DCB"), collapse = " + ")))
da <- testNhoods(milo.obj, design = form, design.df = design,
                 fdr.weighting = "graph-overlap", norm.method = "TMM")
da <- annotateNhoods(milo.obj, da, coldata_col = ANNO)
da[[ANNO]] <- ifelse(da[[paste0(ANNO, "_fraction")]] < 0.7, "Mixed", da[[ANNO]])
saveRDS(da, "TNK_milo_mLN_DA.rds")
write.csv(design, "TNK_milo_mLN_design.csv", row.names = FALSE)

## ---- 3. Figure 3C: beeswarm, subtypes as rows (top = highest median logFC) ---------------------------------------
db <- da; db$ct <- as.character(db[[ANNO]]); db <- db[db$ct != "Mixed", ]
db$sig <- !is.na(db$SpatialFDR) & db$SpatialFDR < FDR
ord <- names(sort(tapply(db$logFC, db$ct, median), decreasing = TRUE))
db$ct <- factor(db$ct, levels = rev(ord))
set.seed(1); db$ypos <- NA_real_
for (g in levels(db$ct)) { i <- which(db$ct == g)
  db$ypos[i] <- match(g, levels(db$ct)) + vipor::offsetX(db$logFC[i], width = 0.42, method = "quasirandom") }
M <- suppressWarnings(max(abs(db$logFC[db$sig]), na.rm = TRUE)); if (!is.finite(M)) M <- max(abs(db$logFC))
p <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55", linewidth = 0.3) +
  geom_point(data = db[!db$sig, ], aes(logFC, ypos), colour = "grey72", size = 0.9, stroke = 0) +
  geom_point(data = db[db$sig, ], aes(logFC, ypos, colour = logFC), size = 1.1, stroke = 0) +
  scale_colour_gradient2(low = DCB_COL[["NDB"]], mid = "white", high = DCB_COL[["DCB"]], midpoint = 0, limits = c(-M, M),
                         name = "log2FC") +                                # legend title as in the final figure
  scale_y_continuous(breaks = seq_along(levels(db$ct)), labels = levels(db$ct), expand = expansion(add = 0.6)) +
  labs(x = "NDB ← log2FC → DCB", y = NULL) +
  theme_classic(base_size = 7, base_family = "Arial") +
  theme(axis.text = element_text(colour = "black"), axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        legend.title = element_text(size = 6), legend.text = element_text(size = 6), legend.key.height = unit(4, "mm"), legend.key.width = unit(2.5, "mm"))
ggsave("Fig3C_TNK_milo_mLN_beeswarm.png", p, width = 95, height = 85, units = "mm", dpi = 600, bg = "white", device = ragg::agg_png)
ggsave("Fig3C_TNK_milo_mLN_beeswarm.pdf", p, width = 95, height = 85, units = "mm", bg = "white", device = cairo_pdf)

## ---- 4. Figure S7E: neighbourhoods on the T/NK UMAP --------------------------------------------------------------
## neighbourhood = its index cell on the T/NK UMAP; edges = shared cells between neighbourhoods (>= 5 cells drawn)
um <- reducedDim(milo.obj, "INTEGRATED.UMAP"); idx <- unlist(nhoodIndex(milo.obj))
nd <- data.frame(UMAP_1 = um[idx, 1], UMAP_2 = um[idx, 2], size = colSums(nhoods(milo.obj)), logFC = da$logFC,
                 sig = !is.na(da$SpatialFDR) & da$SpatialFDR < FDR)
bg <- data.frame(UMAP_1 = um[, 1], UMAP_2 = um[, 2])
M <- max(abs(nd$logFC[nd$sig]))
milo.obj <- buildNhoodGraph(milo.obj); g <- nhoodGraph(milo.obj)
el <- igraph::as_edgelist(g, names = FALSE); w <- igraph::E(g)$weight
vn <- as.numeric(igraph::V(g)$name); pos <- if (all(vn %in% idx)) match(vn, idx) else match(vn, seq_len(nrow(nd)))
ed <- data.frame(x = nd$UMAP_1[pos[el[, 1]]], y = nd$UMAP_2[pos[el[, 1]]], xend = nd$UMAP_1[pos[el[, 2]]], yend = nd$UMAP_2[pos[el[, 2]]], w = w)
ed <- ed[ed$w >= 5, ]
p <- ggplot() +
  geom_point(data = bg, aes(UMAP_1, UMAP_2), colour = "grey85", size = 0.15, stroke = 0) +
  geom_segment(data = ed, aes(x, y, xend = xend, yend = yend, linewidth = w), colour = "grey55", alpha = 0.12, lineend = "round") +
  scale_linewidth(range = c(0.05, 0.4), guide = "none") +
  geom_point(data = nd[!nd$sig, ], aes(UMAP_1, UMAP_2, size = size), shape = 21, fill = "white", colour = "grey60", stroke = 0.15) +
  geom_point(data = nd[nd$sig, ][order(abs(nd$logFC[nd$sig])), ], aes(UMAP_1, UMAP_2, size = size, fill = logFC), shape = 21, colour = "grey20", stroke = 0.15) +
  scale_fill_gradient2(low = DCB_COL[["NDB"]], mid = "white", high = DCB_COL[["DCB"]], midpoint = 0, limits = c(-M, M),
                       name = "log2FC") +                                  # legend title as in the final figure
  scale_size(range = c(0.3, 2.2), name = "Nhood size") +
  coord_equal(xlim = quantile(bg$UMAP_1, c(0.001, 0.999)), ylim = quantile(bg$UMAP_2, c(0.001, 0.999))) + labs(x = "UMAP_1", y = "UMAP_2") +
  theme_void(base_size = 7) + theme(legend.title = element_text(size = 6), legend.text = element_text(size = 5.5),
                                    legend.key.height = unit(3.5, "mm"), legend.key.width = unit(2.5, "mm"))
ggsave("FigS7E_TNK_milo_mLN_nhood_graph.png", p, width = 90, height = 70, units = "mm", dpi = 600, bg = "white")
ggsave("FigS7E_TNK_milo_mLN_nhood_graph.pdf", p, width = 90, height = 70, units = "mm", bg = "white")
