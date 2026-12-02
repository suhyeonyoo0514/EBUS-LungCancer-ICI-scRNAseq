# =============================================================================
# 02. Repertoire size and per-sample clone-size composition of TCR and BCR repertoires (Figure 4A)
#
# Input : REP_RDS (TCR_BCR_seuratlist_cloneCallby_CTaa_processed.rds, 01_scRepertoire_clonotypes.R)
#         SAMPLE_TABLE (one row per sample: orig.ident, Analysis_status, Platform, Histology, Tissue_origin, DCB = DCB / NDB)
# Steps : 1. cells with a paired clonotype (CTaa) per chain: samples, cells, clonotypes, expanded clonotypes (> 1 cell)
#            for all samples, Core samples and Core 5' samples; per-sample table (Core 5')
#         2. Figure 4A: Core 5' samples, cells with a clonotype (cloneSize2 not "not.detected"); all NK/T and B/plasma
#            subtypes included. Rows = samples (NSCLC -> SCLC, DCB -> NDB -> NA, then fraction of hyperexpanded T cells);
#            columns = tissue / histology / response, clonotype-detected T and B cell counts, T and B clone-size composition
# Output: clone_counts_TCR_BCR.csv, clone_counts_TCR_BCR_persample.csv, Fig4_clone_barplot_horizontal.png / .pdf
# Tools : Seurat 5.2.1, dplyr, tidyr, ggplot2, ggnewscale, patchwork
# =============================================================================
suppressMessages({ library(Seurat); library(dplyr); library(ggplot2); library(ggnewscale); library(patchwork); library(tidyr) })
source("../00_common/color.R")

REP_RDS      <- "TCR_BCR_seuratlist_cloneCallby_CTaa_processed.rds"
SAMPLE_TABLE <- "sample_table.csv"

obj <- readRDS(REP_RDS)
cl  <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE)
add_samples <- function(md, cols) { md[, cols] <- cl[match(md$orig.ident, cl$orig.ident), cols]; md }

## =============================================================================================
## 1. Number of clonotype-detected cells and clonotypes (all / Core / Core 5')
## =============================================================================================
summarise_one <- function(md, chain, tag) {
  d <- md[!is.na(md$CTaa) & md$CTaa != "", ]
  if (!nrow(d)) return(NULL)
  d$exp <- d$clonalFrequency > 1
  data.frame(
    chain        = chain,
    subset       = tag,
    samples      = n_distinct(d$orig.ident),
    cells        = nrow(d),
    clones       = n_distinct(d$CTaa),
    expanded_clones = n_distinct(d$CTaa[d$exp]),
    singleton_clones = n_distinct(d$CTaa[!d$exp]),
    expanded_cells  = sum(d$exp),
    max_clone_size  = max(d$clonalFrequency, na.rm = TRUE),
    stringsAsFactors = FALSE)
}

res <- list(); per <- list()
for (nm in names(obj)) {
  md <- add_samples(obj[[nm]]@meta.data, c("Analysis_status", "DCB"))
  sets <- list(All = rep(TRUE, nrow(md)))
  sets$Core <- md$Analysis_status == "Core"
  sets[["Core_5P"]] <- md$Analysis_status == "Core" & md$Platform == "5P"

  for (tg in names(sets)) {
    k <- sets[[tg]]; k[is.na(k)] <- FALSE
    res[[paste(nm, tg)]] <- summarise_one(md[k, , drop = FALSE], toupper(nm), tg)
  }

  # per sample (Core 5')
  k <- sets[["Core_5P"]]
  k[is.na(k)] <- FALSE
  d <- md[k & !is.na(md$CTaa) & md$CTaa != "", ]
  if (nrow(d)) {
    d$exp <- d$clonalFrequency > 1
    per[[nm]] <- d %>% group_by(orig.ident) %>%
      summarise(chain = toupper(nm), DCB = first(DCB), cells = n(),
                clones = n_distinct(CTaa),
                expanded_clones = n_distinct(CTaa[exp]),
                expanded_cells = sum(exp), .groups = "drop")
  }
}

tab <- do.call(rbind, res); rownames(tab) <- NULL
print(tab, row.names = FALSE)
write.csv(tab, "clone_counts_TCR_BCR.csv", row.names = FALSE)
ps <- do.call(rbind, per)
write.csv(ps, "clone_counts_TCR_BCR_persample.csv", row.names = FALSE)

## =============================================================================================
## 2. Figure 4A: per-sample clone-size composition (Core, 5')
## =============================================================================================
k <- 1.0
CLONE_LV <- c("Hyperexpanded (20 < X <= Inf)", "Large (10 < X <= 20)",
              "Medium (5 < X <= 10)", "Small (1 < X <= 5)", "Single (0 < X <= 1)")
## display labels of the final figure (Illustrator wording); analysis values (cloneSize2) unchanged
LAB_CLONE <- c("Hyperexpanded (20 < X <= Inf)" = "Hyperexp. (>20)", "Large (10 < X <= 20)" = "Large (11–20)",
               "Medium (5 < X <= 10)" = "Medium (6–10)", "Small (1 < X <= 5)" = "Small (2–5)",
               "Single (0 < X <= 1)" = "Single (1)")

grab <- function(o) {
  m <- add_samples(o@meta.data, c("Analysis_status", "Histology", "Tissue_origin", "DCB"))
  m <- m[m$Analysis_status == "Core" & m$Platform == "5P", ]
  m <- m[!is.na(m$cloneSize2) & as.character(m$cloneSize2) != "not.detected", ]
  m$cloneSize2 <- factor(as.character(m$cloneSize2), levels = CLONE_LV)
  m
}
mt <- grab(obj$tcr); mb <- grab(obj$bcr)

cnt_t <- as.data.frame.matrix(table(mt$orig.ident, mt$cloneSize2))
cnt_b <- as.data.frame.matrix(table(mb$orig.ident, mb$cloneSize2))

# sample annotation (union of TCR and BCR samples)
meta <- bind_rows(mt, mb) %>%
  distinct(orig.ident, Histology, Tissue_origin, DCB) %>%
  group_by(orig.ident) %>% slice(1) %>% ungroup() %>% as.data.frame()
rownames(meta) <- meta$orig.ident

# ---- palettes ----------------------------------------------------------------
clone_pal  <- CLONE_SIZE_COL
dcb_pal    <- c(DCB_COL, DCB_NA_COL)
hist_pal   <- HISTOLOGY_COL
tissue_pal <- TISSUE_COL
lin_pal    <- RECEPTOR_COL

# ---- sample order --------------------------------------------------------------
meta$DCBc  <- ifelse(is.na(meta$DCB) | meta$DCB == "NA", "NA", meta$DCB)
meta$histg <- ifelse(meta$Histology == "SCLC", "SCLC", "NSCLC")
tot_t <- rowSums(cnt_t)[meta$orig.ident]; tot_t[is.na(tot_t)] <- 0
hyp   <- cnt_t[meta$orig.ident, CLONE_LV[1]]; hyp[is.na(hyp)] <- 0
meta$hyper_frac <- ifelse(tot_t > 0, hyp / tot_t, 0)
ord <- meta$orig.ident[order(match(meta$histg, c("NSCLC","SCLC")),
                             match(meta$DCBc, c("DCB","NDB","NA")),
                             -meta$hyper_frac)]
# y axis is drawn bottom -> top: reversed levels put the first sample on top
LV <- rev(ord)
meta$sample <- factor(meta$orig.ident, levels = LV)
meta$DCBc          <- factor(meta$DCBc, levels = names(dcb_pal))
meta$Histology     <- factor(meta$Histology, levels = names(hist_pal))
meta$Tissue_origin <- factor(meta$Tissue_origin, levels = names(tissue_pal))

tolong <- function(m, lab) {
  d <- as.data.frame(as.table(as.matrix(m[intersect(ord, rownames(m)), CLONE_LV, drop = FALSE])))
  colnames(d) <- c("sample","cloneSize","n")
  d$sample    <- factor(as.character(d$sample), levels = LV)
  # most expanded on the left: stacked Hyperexpanded -> Single
  d$cloneSize <- factor(as.character(d$cloneSize), levels = CLONE_LV)
  d$receptor  <- lab; d
}
lt <- tolong(cnt_t, "T"); lb <- tolong(cnt_b, "B")

blanky <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

# ---- (1) annotation tiles (rows = samples, 3 columns) ---------------------------
pA <- ggplot(meta) +
  geom_tile(aes(1, sample, fill = Tissue_origin), color = "white", linewidth = 0.15) +
    scale_fill_manual(values = tissue_pal, name = "Tissue",
                      guide = guide_legend(order = 1, ncol = 1)) + new_scale_fill() +
  geom_tile(aes(2, sample, fill = Histology), color = "white", linewidth = 0.15) +
    scale_fill_manual(values = hist_pal, name = "Histology",
                      guide = guide_legend(order = 2, ncol = 1)) + new_scale_fill() +
  geom_tile(aes(3, sample, fill = DCBc), color = "white", linewidth = 0.15) +
    scale_fill_manual(values = dcb_pal, name = "DCB",
                      guide = guide_legend(order = 3, ncol = 1)) +
  # column labels on top
  scale_x_continuous(breaks = 1:3, labels = c("Tissue","Histology","DCB"),
                     expand = c(0,0), position = "top") +
  scale_y_discrete(expand = c(0,0)) + labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12 * k) +
  theme(panel.grid = element_blank(),
        axis.text.y = element_text(size = 10.5 * k, color = "black"),
        axis.text.x = element_text(size = 11 * k, color = "black", angle = 90, hjust = 0, vjust = 0.5),
        plot.margin = margin(4, 2, 4, 4) * k)

# ---- (2) clonotype-detected cell counts (T / B dodged) ------------------------
cdf <- rbind(
  data.frame(sample = names(rowSums(cnt_t)), value = as.numeric(rowSums(cnt_t)), lineage = "T cells"),
  data.frame(sample = names(rowSums(cnt_b)), value = as.numeric(rowSums(cnt_b)), lineage = "B cells"))
cdf <- cdf[cdf$sample %in% LV, ]
cdf$sample  <- factor(cdf$sample, levels = LV)
cdf$lineage <- factor(cdf$lineage, levels = c("T cells","B cells"))
pC <- ggplot(cdf, aes(value, sample, fill = lineage)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72) +
  scale_fill_manual(values = lin_pal, name = "Lineage", guide = guide_legend(order = 4, ncol = 1)) +
  scale_x_continuous(breaks = c(0, 1000, 2000), labels = c("0", "1k", "2k"), expand = expansion(mult = c(0, 0.08))) +
  scale_y_discrete(expand = c(0,0), drop = FALSE) +
  labs(x = "Cells", y = NULL) +
  theme_classic(base_size = 12 * k) +
  theme(axis.text.x = element_text(size = 10.5 * k, color = "black"),
        axis.title.x = element_text(size = 12 * k, color = "black"),
        axis.line = element_line(color = "grey40", linewidth = 0.3),
        axis.ticks = element_line(color = "grey40", linewidth = 0.3),
        plot.margin = margin(4, 10, 4, 2) * k) + blanky

# ---- (3)(4) clone-size composition (stacked, fill) -------------------------------
freq_bar <- function(d, xlab) {
  ggplot(d, aes(n, sample, fill = cloneSize)) +
    geom_col(position = position_fill(reverse = TRUE), width = 0.82, color = "white",
             linewidth = 0.12) +
    scale_fill_manual(values = clone_pal, breaks = CLONE_LV, labels = function(x) LAB_CLONE[x], name = "Clone size",
                      guide = guide_legend(order = 5, ncol = 1, reverse = FALSE)) +
    scale_x_continuous(expand = c(0,0), breaks = c(0, 0.5, 1),
                       labels = function(x) ifelse(x == 0, "", x)) +
    scale_y_discrete(expand = c(0,0), drop = FALSE) +
    labs(x = xlab, y = NULL) +
    theme_classic(base_size = 12 * k) +
    theme(axis.text.x = element_text(size = 10.5 * k, color = "black"),
          axis.title.x = element_text(size = 12 * k, color = "black"),
          axis.line = element_line(color = "grey40", linewidth = 0.3),
          axis.ticks = element_line(color = "grey40", linewidth = 0.3),
          plot.margin = margin(4, 4, 4, 2) * k) + blanky
}
pT <- freq_bar(lt, "T clone frequency")
pB <- freq_bar(lb, "B clone frequency")

# no plot title (the title of the original PDF was removed in the final figure)
g <- pA + pC + pT + pB +
  plot_layout(nrow = 1, widths = c(0.9, 1.2, 2.4, 2.4), guides = "collect")

W <- 12.0; H <- 7.4
ggsave("Fig4_clone_barplot_horizontal.png", g, width = W*k, height = H*k, dpi = 600, bg = "white")
ggsave("Fig4_clone_barplot_horizontal.pdf", g, width = W*k, height = H*k, bg = "white")
