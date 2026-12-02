# =============================================================================
# 04. Functional scores of clonotype-detected T cells by clone size (Figure 4C, Figure S8D)
#
# Input : REP_RDS (TCR_BCR_seuratlist_cloneCallby_CTaa_processed.rds, 01_scRepertoire_clonotypes.R; $tcr = NK/T object)
#         SAMPLE_TABLE (one row per sample: orig.ident, Analysis_status, Histology, DCB = DCB / NDB, Regimen = IOonly / chemoIO)
# Steps : 1. NK/T cells of Core samples with a paired TCR clonotype (5'; cloneSize2 not "not.detected"), NK_CD16, NK_NCAM1,
#            AMB, MT_high and Unassigned excluded (clone sizes were computed before this exclusion, 01)
#            -> UCell scores (AddModuleScore_UCell) of four signatures defined below: Exhaustion (14 genes), Cytotoxic (15),
#            Regulation (12), Naive (8)
#         2. cell table: subtype, response, regimen, clone size, scores
#         3. Figure S8D: all samples; CD8 subtypes (Exhaustion vs Cytotoxic) and CD4 subtypes (Exhaustion vs Regulation),
#            one facet per sample (NSCLC / SCLC), bubble size = clone size, strip colour = response x regimen
#         4. Figure 4C: seven representative samples (NSCLC DCB, NSCLC NDB, SCLC NDB), CD8 (top) and CD4 (bottom)
# Output: TCR_bubbleplot.txt (meta.data with scores), tcr_bubble_cache.csv.gz (cell table),
#         Fig4_TCR_bubbleplot.png / .pdf (S8D), Fig4_TCR_bubbleplot_main_panelc.png / .pdf (4C)
# Tools : UCell 2.10.1, Seurat 5.2.1, dplyr, ggplot2, ggh4x 0.3.1, patchwork, ragg
# =============================================================================
suppressMessages({ library(Seurat); library(UCell); library(dplyr); library(ggplot2); library(ggh4x); library(patchwork) })
source("../00_common/color.R")

REP_RDS      <- "TCR_BCR_seuratlist_cloneCallby_CTaa_processed.rds"
SAMPLE_TABLE <- "sample_table.csv"
CACHE        <- "tcr_bubble_cache.csv.gz"

## =============================================================================================
## 1. UCell scores
## =============================================================================================
sr.list <- readRDS(REP_RDS)
combined.sr <- sr.list$tcr; rm(sr.list); gc()
combined.sr$imm_anno_lv2 <- as.character(combined.sr$imm_anno_lv2)
combined.sr$orig.ident <- as.character(combined.sr$orig.ident)
cl <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE)
for (v in c("Analysis_status", "Histology", "DCB", "Regimen")) combined.sr[[v]] <- cl[[v]][match(combined.sr$orig.ident, cl$orig.ident)]

Index <- combined.sr@meta.data %>% dplyr::filter(Analysis_status == "Core", !(imm_anno_lv2 %in% c("NK_CD16", "NK_NCAM1", "AMB", "MT_high", "Unassigned")), cloneSize2 != "not.detected") %>% pull(Index)
combined.sr <- subset(combined.sr, cells = Index)
combined.sr$DCB_IO <- paste0(combined.sr$DCB, "-", combined.sr$Regimen)

## curated signatures
signatures_manual <- list(

  # Exhaustion: Li et al. Cell 2019 + Guo et al. Nat Med 2018
  Exhaustion = c(
    "PDCD1", "HAVCR2", "LAG3", "TIGIT", "CTLA4",
    "CXCL13", "ENTPD1", "ITGAE", "LAYN", "RBPJ",
    "TOX", "TOX2", "NR4A1", "NR4A2"
  ),

  # Cytotoxic: common to Guo et al. 2018 / Zheng et al. Science 2021
  Cytotoxic = c(
    "GZMA", "GZMB", "GZMH", "GZMK",
    "PRF1", "GNLY", "NKG7",
    "IFNG", "TNF",
    "CCL3", "CCL4",
    "FGFBP2", "CX3CR1", "KLRD1", "S1PR5"
  ),

  # Treg: Zemmour et al. Nat Immunol 2018 + Guo et al. Nat Med 2018
  Regulation = c(
    "FOXP3", "IL2RA", "CTLA4", "TIGIT",
    "IKZF2", "TNFRSF9", "IL1R2", "LAYN",
    "BATF", "CCR8", "TNFRSF4", "ENTPD1"
  ),

  # Naive / stemness: TCF1 axis
  Naive = c(
    "TCF7", "LEF1", "CCR7", "SELL",
    "IL7R", "KLF2", "S1PR1", "FOXO1"
  )
)

combined.sr <- AddModuleScore_UCell(
  combined.sr,
  features  = signatures_manual,   # list of gene vectors
  assay     = "RNA",
  name      = NULL                 # score columns named as the signatures
)

df <- combined.sr@meta.data
write.table(df, "TCR_bubbleplot.txt", quote = FALSE, sep = "\t")

## =============================================================================================
## 2. Cell table
## =============================================================================================
d <- read.delim("TCR_bubbleplot.txt", stringsAsFactors = FALSE)
keep <- c("orig.ident","imm_anno_lv2","Histology","DCB","Regimen",
          "cloneSize","cloneSize2","Exhaustion","Cytotoxic","Regulation","Naive")
d <- d[, intersect(keep, colnames(d))]
d$DCB_IO <- paste0(d$DCB, "-", d$Regimen)
gz <- gzfile(CACHE, "w"); write.csv(d, gz, row.names = FALSE); close(gz)
d <- read.csv(CACHE, stringsAsFactors = FALSE)

## =============================================================================================
## 3. Figure S8D: all samples
## =============================================================================================
k <- 1.0
DCB_IO_PAL <- DCB_REGIMEN_COL
CD8_PAL    <- BUBBLE_CD8_COL
CD4_PAL    <- BUBBLE_CD4_COL

SIZE_VEC <- c("Hyperexpanded (20 < X <= Inf)"=5, "Large (10 < X <= 20)"=3.5,
              "Medium (5 < X <= 10)"=2.2, "Small (1 < X <= 5)"=1.2,
              "Single (0 < X <= 1)"=0.6)
## display labels of the final figure (Illustrator wording; Figure 4C and S8D), analysis values (cloneSize) unchanged
LAB_CLONE <- c("Hyperexpanded (20 < X <= Inf)" = "Hyperexp. (>20)", "Large (10 < X <= 20)" = "Large (11–20)",
               "Medium (5 < X <= 10)" = "Medium (6–10)", "Small (1 < X <= 5)" = "Small (2–5)",
               "Single (0 < X <= 1)" = "Single (1)")

ALL_LUT <- setNames(d$DCB_IO, d$orig.ident)
ALL_LUT <- ALL_LUT[!duplicated(names(ALL_LUT))]
get_strip_fills <- function(tmp, idents) {
  unname(DCB_IO_PAL[ALL_LUT[idents]])
}

make_scatter <- function(tmp, title, x_score, y_score, pal,
                         ncol=NULL, nrow=NULL, show_legend=TRUE, idents) {
  tmp$orig.ident <- factor(tmp$orig.ident, levels = idents)
  fills <- get_strip_fills(tmp, idents)
  strip_th <- strip_themed(
    background_x = elem_list_rect(fill = fills, colour = "black", linewidth = 0.3),
    text_x       = elem_list_text(colour = "white", face = "bold", size = 10 * k))
  fa <- if (!is.null(ncol)) facet_wrap2(~orig.ident, ncol=ncol, strip=strip_th, drop=FALSE)
        else                facet_wrap2(~orig.ident, nrow=nrow, strip=strip_th, drop=FALSE)

  xr <- range(tmp[[x_score]], na.rm=TRUE); yr <- range(tmp[[y_score]], na.rm=TRUE)

  ggplot(tmp, aes(.data[[x_score]], .data[[y_score]], size=cloneSize, fill=imm_anno_lv2)) +
    geom_point(pch=21, color="black", alpha=0.7, stroke=0.2*k) +
    geom_abline(slope=1, intercept=0, colour="black", linetype="dashed", linewidth=0.3*k) +
    fa +
    scale_x_continuous(limits=xr, breaks=round(c(xr[1], mean(xr), xr[2]),1),
                       expand=expansion(mult=0.05)) +
    scale_y_continuous(limits=yr, breaks=round(c(yr[1], mean(yr), yr[2]),1),
                       expand=expansion(mult=0.05)) +
    scale_size_manual(values=SIZE_VEC, labels=function(x) LAB_CLONE[x], name="Clone size") +
    scale_fill_manual(values=pal, breaks=names(pal), name="Cell type") +
    labs(x=x_score, y=y_score, title=title) +     # axis title = score name (final figure)
    guides(fill=guide_legend(override.aes=list(size=2.5), order=1),
           size=guide_legend(order=2)) +
    theme_bw(base_size=11*k) +
    theme(legend.position  = if(show_legend) "right" else "none",
          legend.title     = element_text(face="bold", size=11*k),
          legend.text      = element_text(size=10*k),
          legend.key.size  = unit(0.4*k,"cm"),
          plot.title       = element_blank(),
          plot.margin      = margin(2,2,2,2),
          axis.title       = element_text(size=10*k, color="black"),
          axis.text        = element_text(size=9*k, color="black"),
          panel.grid       = element_blank(),
          panel.spacing    = unit(3,"pt"),
          strip.text       = element_text(size=9*k))
}

cd8_subs <- c("CD8+T_CXCL13","CD8+Temra_GZMH","Tprof_MKI67",
              "CD8+Tem_GZMK","CD8+Trm_ZNF683","T_ISG15",
              "CD8+Tn_LEF1","CD8+MAIT_SLC4A10")
cd4_subs <- c("CD4+Treg_FOXP3","CD4+Tm_IL7R","CD4+Tfh_PDCD1","CD4+Tn_TCF7")

si <- d %>% distinct(orig.ident, DCB_IO, Histology)
nsclc_id <- si %>% filter(Histology!="SCLC") %>% arrange(factor(DCB_IO,names(DCB_IO_PAL))) %>% pull(orig.ident)
sclc_id  <- si %>% filter(Histology=="SCLC") %>% arrange(factor(DCB_IO,names(DCB_IO_PAL))) %>% pull(orig.ident)

mk <- function(hist_cond, subs) d %>% filter(eval(hist_cond), imm_anno_lv2 %in% subs)

p1 <- make_scatter(mk(quote(Histology!="SCLC"), cd8_subs),
                   NULL, "Cytotoxic","Exhaustion", CD8_PAL, ncol=6, idents=nsclc_id)
p2 <- make_scatter(mk(quote(Histology=="SCLC"), cd8_subs),
                   NULL, "Cytotoxic","Exhaustion", CD8_PAL, ncol=3, show_legend=FALSE, idents=sclc_id)
p3 <- make_scatter(mk(quote(Histology!="SCLC"), cd4_subs),
                   NULL, "Regulation","Exhaustion", CD4_PAL, ncol=6, idents=nsclc_id)
p4 <- make_scatter(mk(quote(Histology=="SCLC"), cd4_subs),
                   NULL, "Regulation","Exhaustion", CD4_PAL, ncol=3, show_legend=FALSE, idents=sclc_id)

g <- wrap_plots(list(p1,p2,p3,p4), ncol=2, nrow=2) +
  plot_layout(guides="collect", widths=c(2,1)) &
  theme(plot.margin=margin(0,0,0,0))

W <- 12; H <- 8
ggsave("Fig4_TCR_bubbleplot.png", g, width=W*k, height=H*k, dpi=600, bg="white")
ggsave("Fig4_TCR_bubbleplot.pdf", g, width=W*k, height=H*k, bg="white")

## =============================================================================================
## 4. Figure 4C: seven representative samples
##    NSCLC DCB: EBUS_IO_08, EBUS_90, EBUS_27; NSCLC NDB: EBUS_IO_38, EBUS_17, EBUS_84; SCLC NDB: EBUS_IO_34
## =============================================================================================
d <- read.csv(CACHE, stringsAsFactors = FALSE)
IDS <- c("EBUS_IO_08", "EBUS_90", "EBUS_27", "EBUS_IO_38", "EBUS_17", "EBUS_84", "EBUS_IO_34")
d <- d[d$orig.ident %in% IDS, ]
lut <- unique(d[, c("orig.ident", "DCB", "Histology", "DCB_IO")]); print(lut, row.names = FALSE)

STRIP <- DCB_REGIMEN_COL
SIZE_VEC <- c("Hyperexpanded (20 < X <= Inf)"=3.2, "Large (10 < X <= 20)"=2.2, "Medium (5 < X <= 10)"=1.4,
              "Small (1 < X <= 5)"=0.8, "Single (0 < X <= 1)"=0.4)

## strip label: sample + group
lab <- setNames(sprintf("%s\n%s %s", lut$orig.ident, ifelse(lut$Histology == "SCLC", "SCLC", "NSCLC"), lut$DCB), lut$orig.ident)
fills <- unname(STRIP[lut$DCB_IO[match(IDS, lut$orig.ident)]])

mk <- function(subs, x, y, pal, size_legend = TRUE) {
  tmp <- d[d$imm_anno_lv2 %in% subs, ]; tmp$orig.ident <- factor(tmp$orig.ident, IDS)
  tmp$imm_anno_lv2 <- factor(tmp$imm_anno_lv2, names(pal)); tmp$cloneSize <- factor(tmp$cloneSize, names(SIZE_VEC))
  tmp <- tmp[order(tmp$cloneSize, decreasing = TRUE), ]          # big bubbles first, small on top
  xr <- range(tmp[[x]], na.rm = TRUE); yr <- range(tmp[[y]], na.rm = TRUE)
  ggplot(tmp, aes(.data[[x]], .data[[y]], size = cloneSize, fill = imm_anno_lv2)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey40", linetype = "dashed", linewidth = 0.25) +
    geom_point(pch = 21, colour = "black", alpha = 0.75, stroke = 0.12) +
    facet_wrap2(~ orig.ident, nrow = 1, drop = FALSE, labeller = as_labeller(lab),
                strip = strip_themed(background_x = elem_list_rect(fill = fills, colour = NA),
                                     text_x = elem_list_text(colour = "white", face = "bold", size = 6))) +
    scale_x_continuous(limits = xr, breaks = c(0, 0.4, 0.8), labels = c("0", "0.4", "0.8"), expand = expansion(mult = 0.06)) +
    scale_y_continuous(limits = yr, breaks = round(seq(yr[1], yr[2], length.out = 3), 1), expand = expansion(mult = 0.06)) +
    scale_size_manual(values = SIZE_VEC, name = "Clone size", drop = FALSE) +
    scale_fill_manual(values = pal, name = "Cell type", drop = FALSE) +
    labs(x = x, y = y) +
    guides(fill = guide_legend(override.aes = list(size = 2), order = 1), size = if (size_legend) guide_legend(order = 2) else "none") +
    theme_bw(base_size = 7, base_family = "Arial") +
    theme(aspect.ratio = 1, legend.justification = c(0, 0.5), legend.box.just = "left", panel.grid = element_blank(), panel.spacing = unit(5, "pt"), panel.border = element_rect(linewidth = 0.3),
          axis.text = element_text(size = 5.5, colour = "black"), axis.title = element_text(size = 6.5, colour = "black"),
          axis.ticks = element_line(linewidth = 0.25), strip.text = element_text(margin = margin(1.5, 0, 1.5, 0), lineheight = 0.9),
          legend.title = element_text(size = 6.5, face = "bold"), legend.text = element_text(size = 5.5),
          legend.key.size = unit(2.4, "mm"), legend.spacing.y = unit(1, "mm"), legend.box.spacing = unit(2, "mm"),
          plot.margin = margin(2, 2, 2, 2))
}
sv <- function(p, f, w, h) { ggsave(paste0(f, ".png"), p, width = w, height = h, dpi = 600, bg = "white", device = ragg::agg_png)
  ggsave(paste0(f, ".pdf"), p, width = w, height = h, bg = "white", device = cairo_pdf) }

## nested strips (group > sample); strip colour = response x regimen; each row keeps its own legend,
## clone size and treatment legends once
GRP <- setNames(ifelse(lut$Histology == "SCLC", "SCLC NDB", paste("NSCLC", lut$DCB)), lut$orig.ident)
d$grp <- factor(GRP[d$orig.ident], c("NSCLC DCB", "NSCLC NDB", "SCLC NDB"))
sf <- c("#DCE6F2", "#F9DCDC", "#F9DCDC", fills); tc <- c(rep("black", 3), ifelse(fills == "#ffb3b3", "black", "white"))
fc <- function(p, x, pal, nm, legend_extra) {
  p$data$grp <- factor(GRP[as.character(p$data$orig.ident)], levels(d$grp))
  dm <- data.frame(g = factor(names(STRIP), names(STRIP)), xx = 0, yy = 0, grp = factor("NSCLC DCB", levels(d$grp)), orig.ident = factor(IDS[1], IDS))
  q <- p + facet_nested_wrap(~ grp + orig.ident, nrow = 1, drop = TRUE,
                    strip = strip_nested(background_x = elem_list_rect(fill = sf, colour = NA),
                                         text_x = elem_list_text(colour = tc, face = rep("bold", 10)), by_layer_x = FALSE)) +
    scale_fill_manual(values = pal, name = nm, drop = FALSE) +
    scale_x_continuous(limits = c(0, 0.8), breaks = c(0, 0.4, 0.8), labels = c("", "0.4", ""), expand = expansion(mult = 0.06)) +
    labs(x = x, y = "Exhaustion") +                # axis title = score name (final figure)
    theme(axis.text = element_text(size = 4.6), axis.title = element_text(size = 5.6), axis.ticks.length = unit(0.6, "mm"),
          panel.spacing = unit(1.5, "pt"), strip.text = element_text(size = 3.9, margin = margin(1, 0, 1, 0)),
          legend.title = element_text(size = 5.2, face = "bold"), legend.text = element_text(size = 4.5),
          legend.key.size = unit(1.7, "mm"), legend.key.spacing.y = unit(0, "mm"), legend.spacing.y = unit(0.5, "mm"), legend.box.spacing = unit(0.8, "mm"), legend.margin = margin(0, 0, 0, 0))
  if (legend_extra) q + geom_point(data = dm, aes(xx, yy, colour = g), inherit.aes = FALSE, alpha = 0, shape = 15) +
    scale_colour_manual(values = STRIP, labels = c("DCB IO+chemo", "DCB IO", "NDB IO+chemo", "NDB IO"), name = "Treatment") +
    guides(fill = guide_legend(override.aes = list(size = 1.8), order = 1), colour = guide_legend(override.aes = list(alpha = 1, size = 2), order = 3, ncol = 1))
  else q + guides(fill = guide_legend(override.aes = list(size = 1.8), order = 1))
}
SIZE_VEC[] <- c(2.6, 1.8, 1.1, 0.6, 0.3)
c8 <- fc(mk(names(CD8_PAL), "Cytotoxic", "Exhaustion", CD8_PAL, size_legend = FALSE), "Cytotoxic", CD8_PAL, "CD8 cell type", TRUE)
c4 <- fc(mk(names(CD4_PAL), "Regulation", "Exhaustion", CD4_PAL), "Regulation", CD4_PAL, "CD4 cell type", FALSE) + guides(size = guide_legend(order = 2)) + scale_size_manual(values = SIZE_VEC, labels = function(x) LAB_CLONE[x], name = "Clone size", drop = FALSE)
sv(c8 / c4, "Fig4_TCR_bubbleplot_main_panelc", 112 / 25.4, 63.3 / 25.4)
