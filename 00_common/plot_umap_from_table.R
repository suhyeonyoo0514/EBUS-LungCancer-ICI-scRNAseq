# =============================================================================
# UMAP plot from a cell table: DimPlot2_txt
# (sourced by 04_total_immune_analysis/01_figures_total_immune.R, 02_figures_myeloid.R,
#  05_T_cell_analysis/01_TNK_subtype_figures.R, 06_repertoire_analysis/03_clone_size_UMAP.R)
#
# DimPlot2_txt : SeuratExtend::DimPlot2-style UMAP from a table of coordinates and labels (no Seurat object needed)
# Tools : ggplot2, grid, ggrepel
# =============================================================================

`%||%` <- function(a, b) if (is.null(a)) b else a

## ---- UMAP from a coordinate table ------------------------------------------------------------------
## x: data.frame (or tab-separated file) with two coordinate columns (dims) and a group column (group.by)
## cols: named colour vector (names = groups; its order sets the group order)
## arrows = TRUE: arrow axes in the lower-left corner (theme_umap_arrows style)
DimPlot2_txt <- function(x, group.by, dims = NULL, cols = NULL,
                         label = TRUE, repel = TRUE, label.color = "black",
                         label.size = 4, label.bg = "white", label.bg.r = 0.15,
                         label.box.padding = 0.5, label.force = 8,
                         pt.size = 0.2, alpha = 1, legend.point.size = 3.2,
                         axis_labels = NULL, arrows = TRUE, text_size = 10,
                         line_width = 1, arrow_len = 13, anchor = 9, arrow.space = 0.10,
                         legend = "right", legend.title = NULL,
                         legend.text.size = NULL, key.size = 0.5,
                         title = NULL, shuffle = TRUE, seed = 42) {
  suppressMessages({ library(ggplot2); library(grid) })
  d <- if (is.character(x)) utils::read.delim(x, stringsAsFactors = FALSE, check.names = FALSE) else as.data.frame(x)
  if (!group.by %in% names(d)) stop("group.by column not found: ", group.by)

  ## coordinate columns
  if (is.null(dims)) {
    cand <- grep("^(UMAP|umap|tSNE|TSNE|tsne|PC|DC|integratedumap)[_ ]?[12]$", names(d), value = TRUE)
    if (length(cand) < 2) cand <- names(d)[sapply(d, is.numeric)][1:2]
    dims <- cand[1:2]
  }
  if (any(is.na(dims)) || !all(dims %in% names(d))) stop("coordinate columns not found; set dims =")
  d$.x <- d[[dims[1]]]; d$.y <- d[[dims[2]]]
  d$.g <- if (is.factor(d[[group.by]])) d[[group.by]] else factor(d[[group.by]])
  if (!is.null(cols)) d$.g <- factor(as.character(d$.g), levels = names(cols)[names(cols) %in% unique(d$.g)])
  if (shuffle) { set.seed(seed); d <- d[sample(nrow(d)), ] }   # random drawing order (no group drawn on top of all others)

  p <- ggplot(d, aes(.x, .y, color = .g)) +
    geom_point(size = pt.size, alpha = alpha, shape = 16, stroke = 0)
  p <- p + if (is.null(cols)) scale_color_discrete(name = legend.title %||% group.by)
           else scale_color_manual(values = cols, name = legend.title %||% group.by, drop = TRUE)

  ## group labels at the group medians
  if (label) {
    ctr <- do.call(rbind, lapply(split(d, d$.g), function(s)
      data.frame(.x = stats::median(s$.x), .y = stats::median(s$.y), lab = as.character(s$.g[1]))))
    ctr <- ctr[!is.na(ctr$lab), ]
    if (repel && requireNamespace("ggrepel", quietly = TRUE)) {
      ## white halo (bg.color) keeps labels readable over the points
      p <- p + ggrepel::geom_text_repel(data = ctr, aes(.x, .y, label = lab), inherit.aes = FALSE,
                                        color = label.color, size = label.size, fontface = "bold",
                                        bg.color = label.bg, bg.r = label.bg.r,
                                        box.padding = label.box.padding, point.padding = 0.2,
                                        force = label.force, force_pull = 0.3, max.iter = 20000,
                                        min.segment.length = 0.3, segment.color = "grey40",
                                        segment.size = 0.3, max.overlaps = Inf, seed = seed)
    } else {
      p <- p + geom_text(data = ctr, aes(.x, .y, label = lab), inherit.aes = FALSE,
                         color = label.color, size = label.size, fontface = "bold")
    }
  }

  p <- p + guides(color = guide_legend(override.aes = list(size = legend.point.size, alpha = 1))) +
    labs(title = title) + coord_cartesian(clip = "off")

  ## axes: arrows in the lower-left corner
  if (arrows) {
    xl <- (axis_labels %||% dims)[1]; yl <- (axis_labels %||% dims)[2]
    a  <- unit(anchor, "mm"); L <- unit(arrow_len, "mm"); off <- unit(1.6, "mm")
    ar <- arrow(length = unit(2.5, "mm"), ends = "last", type = "closed")
    p <- p +
      annotation_custom(segmentsGrob(a, a, a + L, a, arrow = ar, gp = gpar(lwd = line_width * 2))) +
      annotation_custom(segmentsGrob(a, a, a, a + L, arrow = ar, gp = gpar(lwd = line_width * 2))) +
      annotation_custom(textGrob(xl, x = a + L * 0.5, y = a - off, just = c("center", "top"),
                                 gp = gpar(fontsize = text_size))) +
      annotation_custom(textGrob(yl, x = a - off, y = a + L * 0.5, rot = 90, just = c("center", "bottom"),
                                 gp = gpar(fontsize = text_size))) +
      ## extra space on the left / bottom so that the arrows do not overlap the cells
      scale_x_continuous(expand = expansion(mult = c(arrow.space, 0.02))) +
      scale_y_continuous(expand = expansion(mult = c(arrow.space, 0.02))) +
      theme_void()
  } else {
    p <- p + labs(x = (axis_labels %||% dims)[1], y = (axis_labels %||% dims)[2]) + theme_classic()
  }

  p + theme(legend.position = legend,
            legend.title = element_text(size = (legend.text.size %||% text_size) + 1, face = "bold"),
            legend.text  = element_text(size = legend.text.size %||% text_size),
            legend.key.size = unit(key.size, "cm"),
            plot.title = element_text(face = "bold", size = text_size + 3, hjust = 0),
            plot.margin = margin(6, 10, 10, 10))
}
