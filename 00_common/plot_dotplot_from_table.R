# =============================================================================
# Dot plot of marker genes from a cell table: dotplot_stats, dotplot_dendro, DotPlot2_txt
# (sourced by 04_total_immune_analysis/01_figures_total_immune.R, 02_figures_myeloid.R)
#
# dotplot_stats : per-group dot-plot statistics from a cell-level table (pct = fraction of cells with expression > 0,
#                 zscore = per-gene z-score of the group means across groups, as in SeuratExtend::DotPlot2)
# dotplot_dendro: hierarchical clustering of the groups on the dot-plot statistics; branches rotated toward a given order
# DotPlot2_txt  : DotPlot2-style dot plot drawn from the dotplot_stats() table
# Tools : ggplot2, ggdendro, dendextend, scales
# =============================================================================

`%||%` <- function(a, b) if (is.null(a)) b else a

## ---- dot-plot statistics from a cell-level table ------------------------------------------------------
## x: data.frame (or file) with one row per cell: cell, metadata columns, one column per gene (log-normalized expression)
## features: character vector, or named list (= feature blocks)
## returns long table: gene, group, pct, zscore (+ split, FeatureGroup)
dotplot_stats <- function(x, group.by, features = NULL, split.by = NULL,
                          group_levels = NULL, file = NULL) {
  d <- if (is.character(x)) utils::read.delim(x, stringsAsFactors = FALSE, check.names = FALSE) else as.data.frame(x)
  if (!group.by %in% names(d)) stop("group.by column not found: ", group.by)

  if (is.list(features)) {
    feat_grp <- rep(names(features), lengths(features)); genes <- unlist(features, use.names = FALSE)
  } else if (!is.null(features)) { genes <- features; feat_grp <- NULL
  } else { genes <- setdiff(names(d), c("cell", group.by, split.by)); feat_grp <- NULL }
  dup <- genes[duplicated(genes)]
  if (length(dup)) warning("duplicated features collapse in facets: ", paste(unique(dup), collapse = ", "))
  miss <- setdiff(genes, names(d))
  if (length(miss)) warning(length(miss), " features not in the table (skipped)")
  if (!is.null(feat_grp)) feat_grp <- feat_grp[genes %in% names(d)]
  genes <- intersect(genes, names(d))
  if (!length(genes)) stop("no feature found in the table")

  key <- as.character(d[[group.by]])
  if (!is.null(split.by)) key <- paste(key, as.character(d[[split.by]]), sep = "___")
  m <- t(as.matrix(d[, genes, drop = FALSE]))          # gene x cell
  idx <- split(seq_len(ncol(m)), factor(key))
  pct <- vapply(idx, function(j) rowMeans(m[, j, drop = FALSE] > 0), numeric(length(genes)))
  mu  <- vapply(idx, function(j) rowMeans(m[, j, drop = FALSE]),     numeric(length(genes)))
  if (!is.matrix(pct)) { pct <- matrix(pct, nrow = length(genes), dimnames = list(genes, names(idx)))
                         mu  <- matrix(mu,  nrow = length(genes), dimnames = list(genes, names(idx))) }
  rownames(pct) <- rownames(mu) <- genes
  ## per-gene z-score of the group means across groups (DotPlot2 default); one group: mean itself
  z <- if (ncol(mu) > 1) t(scale(t(mu))) else mu
  z[is.na(z)] <- 0

  out <- data.frame(gene = rep(rownames(pct), ncol(pct)),
                    key  = rep(colnames(pct), each = nrow(pct)),
                    pct  = as.vector(pct), zscore = as.vector(z), stringsAsFactors = FALSE)
  if (!is.null(split.by)) {
    sp <- do.call(rbind, strsplit(out$key, "___", fixed = TRUE))
    out$group <- sp[, 1]; out$split <- sp[, 2]
  } else { out$group <- out$key; out$split <- NA }
  out$key <- NULL
  if (!is.null(feat_grp)) out$FeatureGroup <- feat_grp[match(out$gene, genes)]

  gl <- group_levels %||% sort(unique(out$group))
  out$gene  <- factor(out$gene,  levels = unique(genes))
  out$group <- factor(out$group, levels = gl[gl %in% out$group])
  if (!is.null(feat_grp)) out$FeatureGroup <- factor(out$FeatureGroup, levels = unique(feat_grp))
  out <- out[order(out$group, out$gene), ]; rownames(out) <- NULL

  if (!is.null(file)) utils::write.table(out, file, sep = "\t", quote = FALSE, row.names = FALSE)
  invisible(out)
}

## ---- group dendrogram on the dot-plot statistics ------------------------------------------------------
## dist "correlation" = 1 - Pearson correlation of the value column across genes; hclust (ward.D2 by default)
## priority: wanted group order; the tree topology is kept and only branches are rotated (stats::reorder.dendrogram)
## family / family_colors: branch colours by group family (dendextend); branches spanning families stay base_color
## horizontal = TRUE: dendrogram left of the rows (top to bottom = order), aligned with DotPlot2_txt(flip = TRUE)
## returns list(order = group order, plot = dendrogram ggplot, hc = hclust)
dotplot_dendro <- function(x, value = "zscore", dist = c("correlation", "euclidean"),
                           method = "ward.D2", groups = NULL, priority = NULL,
                           family = NULL, family_colors = NULL,
                           base_color = "grey35", linewidth = 0.4,
                           horizontal = FALSE) {
  suppressMessages({ library(ggplot2); library(ggdendro) })
  dist <- match.arg(dist)
  d <- if (is.character(x)) utils::read.delim(x, stringsAsFactors = FALSE) else as.data.frame(x)
  if (!is.null(groups)) d <- d[d$group %in% groups, , drop = FALSE]
  m <- reshape(d[, c("gene", "group", value)], idvar = "gene", timevar = "group", direction = "wide")
  rownames(m) <- m$gene; m$gene <- NULL
  colnames(m) <- sub(paste0("^", value, "\\."), "", colnames(m))
  m <- as.matrix(m)
  dd <- if (dist == "correlation") stats::as.dist(1 - stats::cor(m, use = "pairwise.complete.obs"))
        else stats::dist(t(m))
  hc <- stats::hclust(dd, method = method)
  dend <- stats::as.dendrogram(hc)
  if (!is.null(priority)) {
    ## weights are indexed by the leaves in hc$labels order (not the plotted order)
    wts <- match(hc$labels, priority)
    wts[is.na(wts)] <- length(priority) + seq_len(sum(is.na(wts)))
    dend <- stats::reorder(dend, wts, agglo.FUN = mean)
  }
  ord <- labels(dend)

  ## branch colours by family
  if (!is.null(family)) {
    if (is.null(family_colors)) {
      fl <- unique(family[ord]); family_colors <- setNames(grDevices::hcl.colors(length(fl), "Dark 3"), fl)
    }
    fam_leaf <- family[ord]
    cl <- as.integer(factor(fam_leaf, levels = names(family_colors)))
    dend <- dendextend::color_branches(dend, clusters = cl, col = family_colors[sort(unique(cl))])
    seg <- dendextend::as.ggdend(dend)$segments
    seg$col[is.na(seg$col)] <- base_color
  } else {
    seg <- ggdendro::dendro_data(dend)$segments; seg$col <- base_color
  }
  n <- length(ord)
  if (horizontal) {
    ## leaves on y (top to bottom = ord), height on negative x (root on the left)
    s2 <- data.frame(x = -seg$y, y = n + 1 - seg$x, xend = -seg$yend, yend = n + 1 - seg$xend,
                     col = seg$col)
    p <- ggplot(s2) +
      geom_segment(aes(x = x, y = y, xend = xend, yend = yend, color = I(col)),
                   linewidth = linewidth, lineend = "round") +
      scale_y_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0)) +
      scale_x_continuous(expand = expansion(mult = c(0.02, 0))) +
      theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
  } else {
    p <- ggplot(seg) +
      geom_segment(aes(x = x, y = y, xend = xend, yend = yend, color = I(col)),
                   linewidth = linewidth, lineend = "round") +
      scale_x_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0)) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
      theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
  }
  list(order = ord, plot = p, hc = hc)
}

## ---- dot plot from the dotplot_stats() table -----------------------------------------------------------
## size = pct, colour = zscore; color_scheme "BuRd" / "RdBu" / "RdYlBu" (diverging, symmetric around 0),
## a viridis option ("A"-"H") or a colour vector; flip = TRUE: x = gene, y = group
DotPlot2_txt <- function(x, color_scheme = "A", split.by.method = "border",
                         nudge_factor = 0.35, split.colors = NULL, center_color = NULL,
                         angle = NULL, hjust = NULL, vjust = NULL, flip = FALSE,
                         border = TRUE, border.width = 0.6, dot.range = c(0.5, 6),
                         show_grid = TRUE, free_space = TRUE, legend_position = "right",
                         panel.spacing = ggplot2::unit(5, "pt"), strip.placement = "outside",
                         gene_levels = NULL, group_levels = NULL) {
  suppressMessages(library(ggplot2))
  d <- if (is.character(x)) utils::read.delim(x, stringsAsFactors = FALSE) else as.data.frame(x)
  need <- c("gene", "group", "pct", "zscore")
  if (!all(need %in% names(d))) stop("missing columns: ", paste(setdiff(need, names(d)), collapse = ", "))

  gl <- gene_levels  %||% unique(d$gene)
  kl <- group_levels %||% unique(d$group)
  d$gene  <- factor(d$gene,  levels = if (flip) gl else rev(gl))   # as DotPlot2: reversed when vertical
  d$group <- factor(d$group, levels = if (flip) rev(kl) else kl)
  if ("FeatureGroup" %in% names(d)) d$FeatureGroup <- factor(d$FeatureGroup, levels = unique(d$FeatureGroup))
  has_split <- "split" %in% names(d) && !all(is.na(d$split))
  if (has_split) {
    d$split <- factor(d$split, levels = unique(d$split)); ns <- nlevels(d$split)
    d$nudge <- seq(-nudge_factor/2, nudge_factor/2, length.out = ns)[d$split]
  } else d$nudge <- 0

  ## x label angle (DotPlot2 rule) when not given
  if (is.null(angle)) {
    ml <- max(nchar(as.character(levels(if (flip) d$gene else d$group))))
    angle <- if (ml <= 2) 0 else 45
  }
  if (is.null(hjust)) hjust <- if (angle > 0) 1 else if (angle < 0) 0 else 0.5
  if (is.null(vjust)) vjust <- if (abs(angle) == 90) 0.5 else 1

  rng <- range(d$zscore, na.rm = TRUE)
  cont_scale <- function(aes_type) .dp2_cont_scale(aes_type, color_scheme, center_color, rng)

  if (has_split && split.by.method == "color") {
    p <- ggplot(d, aes(group, gene, size = pct, color = split, alpha = zscore)) +
      geom_point(position = position_nudge(x = d$nudge)) +
      scale_alpha(range = c(0.1, 1)) + .dp2_disc_scale("color", split.colors, nlevels(d$split))
  } else if (has_split) {
    p <- ggplot(d, aes(group, gene, size = pct, fill = zscore, color = split)) +
      geom_point(shape = 21, stroke = border.width, position = position_nudge(x = d$nudge)) +
      cont_scale("fill") + .dp2_disc_scale("color", split.colors, nlevels(d$split))
  } else if (border) {
    p <- ggplot(d, aes(group, gene, size = pct, fill = zscore)) +
      geom_point(shape = 21, color = "black", stroke = border.width) + cont_scale("fill")
  } else {
    p <- ggplot(d, aes(group, gene, size = pct, color = zscore)) +
      geom_point() + cont_scale("color")
  }

  p <- p + scale_size_continuous(range = dot.range, labels = scales::percent) +
    scale_x_discrete(expand = expansion(add = 0.5)) +      # aligned with the dendrogram (continuous 0.5 .. n + 0.5)
    theme_bw() +
    theme(axis.title = element_blank(),
          axis.text.x = element_text(angle = angle, hjust = hjust, vjust = vjust),
          strip.background = element_rect(fill = NA, linewidth = 0),
          panel.spacing = panel.spacing, strip.placement = strip.placement,
          legend.position = legend_position) +
    labs(size = "Percent\nexpressed")
  if (has_split && split.by.method == "color") p <- p + labs(color = "split", alpha = "zscore")
  else if (has_split)                          p <- p + labs(fill = "zscore", color = "split")
  else if (border)                             p <- p + labs(fill = "zscore")
  else                                         p <- p + labs(color = "zscore")

  if ("FeatureGroup" %in% names(d)) {
    sc <- if (flip) "free_x" else "free_y"; sp <- if (free_space) "free" else "fixed"
    p <- p + if (flip) facet_grid(cols = vars(FeatureGroup), scales = sc, space = sp)
             else      facet_grid(rows = vars(FeatureGroup), scales = sc, space = sp)
  }
  if (!show_grid) p <- p + theme(panel.grid = element_blank())
  if (flip) p <- p + coord_flip()
  p
}

## colour scales of DotPlot2_txt (palettes of SeuratExtend::DotPlot2)
.dp2_cont_scale <- function(aes_type, scheme, center_color, rng) {
  div <- list(BuRd   = c("#2166AC", "#4393C3", "#F7F7F7", "#F4A582", "#B2182B"),
              RdBu   = rev(c("#2166AC", "#4393C3", "#F7F7F7", "#F4A582", "#B2182B")),
              RdYlBu = c("#4575B4", "#91BFDB", "#FFFFBF", "#FC8D59", "#D73027"))
  f <- if (aes_type == "fill") ggplot2::scale_fill_gradientn else ggplot2::scale_color_gradientn
  fv <- if (aes_type == "fill") ggplot2::scale_fill_viridis_c else ggplot2::scale_color_viridis_c
  if (length(scheme) > 1) return(f(colours = scheme))
  if (scheme %in% names(div)) {
    cols <- div[[scheme]]
    if (!is.null(center_color)) cols[ceiling(length(cols)/2)] <- center_color
    lim <- max(abs(rng)); return(f(colours = cols, limits = c(-lim, lim)))   # symmetric around 0
  }
  fv(option = scheme)
}

.dp2_disc_scale <- function(aes_type, cols, n) {
  f <- if (aes_type == "color") ggplot2::scale_color_manual else ggplot2::scale_fill_manual
  if (is.null(cols)) cols <- grDevices::hcl.colors(n, "Dark 3")
  f(values = cols)
}
