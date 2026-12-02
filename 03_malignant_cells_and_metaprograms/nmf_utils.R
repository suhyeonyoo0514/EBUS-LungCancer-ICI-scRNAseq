# =============================================================================
# Functions for the NMF metaprogram analysis (sourced by the metaprogram scripts of this folder)
#   robust_nmf_programs()        robust NMF program selection (tiroshlab/3ca, verbatim)
#   derive_NMF_metaprograms()    robust programs -> iterative clustering -> metaprograms (MPs)
#                                (logic as dravishays/GBM-CARE-WT/R/GBM-CARE-WT_NMF.R; Gavish et al., 2023)
#   plot_mp_similarity_heatmap() Figure S3A: program x program shared-gene heatmap in MP-block order,
#                                representative genes inside each MP block and ORA pathways per MP
# =============================================================================

# -------------------------------------------------------------------------------------------
# Function for selecting robust nonnegative matrix factorization (NMF) programs
# Source: tiroshlab/3ca (https://github.com/tiroshlab/3ca) and dravishays/GBM-CARE-WT (verbatim)
# - nmf_programs = a list; each element contains a matrix with NMF programs (top 50 genes)
#   generated for a specific sample using different NMF factorization ranks.
# - intra_min = minimum overlap with a program from the same sample (robust)
# - intra_max = maximum overlap with a program from the same sample (remove redundant)
# - inter_filter = logical; filter based on similarity to programs of other samples
# - inter_min = minimum overlap with a program from another sample
# -------------------------------------------------------------------------------------------
robust_nmf_programs <- function(nmf_programs, intra_min = 35, intra_max = 10, inter_filter=T, inter_min = 10) {

  # Select NMF programs based on the minimum overlap with other NMF programs from the same sample
  intra_intersect <- lapply(nmf_programs, function(z) apply(z, 2, function(x) apply(z, 2, function(y) length(intersect(x,y)))))
  intra_intersect_max <- lapply(intra_intersect, function(x) apply(x, 2, function(y) sort(y, decreasing = T)[2]))
  nmf_sel <- lapply(names(nmf_programs), function(x) nmf_programs[[x]][,intra_intersect_max[[x]]>=intra_min])
  names(nmf_sel) <- names(nmf_programs)

  # Select NMF programs based on i) the maximum overlap with other NMF programs from the same sample and
  # ii) the minimum overlap with programs from another sample
  nmf_sel_unlist <- do.call(cbind, nmf_sel)
  inter_intersect <- apply(nmf_sel_unlist , 2, function(x) apply(nmf_sel_unlist , 2, function(y) length(intersect(x,y)))) ## intersection between all programs

  final_filter <- NULL
  for(i in names(nmf_sel)) {
    a <- inter_intersect[grep(i, colnames(inter_intersect), invert = T),grep(i, colnames(inter_intersect))]
    b <- sort(apply(a, 2, max), decreasing = T) # for each sample, ranks programs based on their maximum overlap with programs of other samples
    if(inter_filter==T) b <- b[b>=inter_min] # selects programs with a maximum intersection of at least inter_min
    if(length(b) > 1) {
      c <- names(b[1])
      for(y in 2:length(b)) {
        if(max(inter_intersect[c,names(b[y])]) <= intra_max) c <- c(c,names(b[y])) # only programs with intersection <= intra_max with previously selected programs
      }
      final_filter <- c(final_filter, c)
    } else {
      final_filter <- c(final_filter, names(b))
    }
  }
  return(final_filter)
}

# -------------------------------------------------------------------------------------------
# derive_NMF_metaprograms: robust filtering + iterative clustering -> MPs
#   Genes_nmf_w_basis : named list, each entry = gene x program matrix (NMF basis W) of one sample;
#                       entry name ends in ".RDS" (program names "<entry>.<rank>.<program>"); rownames = genes
#   Saves nmf_intersect.RDS (program x program shared genes, clustered order) and nmf_programs_sig.RDS
#   (top n_genes of each robust program) to save_path.
#   Returns list(clusters = programs of each MP, MP_list = top n_genes of each MP, MP_tbl, nmf_intersect_melt)
# -------------------------------------------------------------------------------------------
derive_NMF_metaprograms <- function(Genes_nmf_w_basis,
                                    n_genes = 50,
                                    intra_min = 35, intra_max = 10, inter_min = 10,
                                    Min_intersect_initial = 10, Min_intersect_cluster = 10,
                                    Min_group_size = 5,
                                    save_path = "") {

  # top n_genes of each program
  nmf_programs_sig <- lapply(Genes_nmf_w_basis, function(x) apply(x, 2, function(y) names(sort(y, decreasing = T))[1:n_genes]))
  nmf_programs_sig <- lapply(nmf_programs_sig, toupper)

  # robust programs
  nmf_filter <- robust_nmf_programs(nmf_programs_sig, intra_min = intra_min, intra_max = intra_max,
                                    inter_filter = TRUE, inter_min = inter_min)
  nmf_programs_sig <- lapply(nmf_programs_sig, function(x) x[, is.element(colnames(x), nmf_filter), drop = FALSE])
  nmf_programs_sig <- do.call(cbind, nmf_programs_sig)

  # similarity = number of shared genes between programs
  nmf_intersect <- apply(nmf_programs_sig, 2, function(x) apply(nmf_programs_sig, 2, function(y) length(intersect(x, y))))

  # hierarchical clustering of the similarity matrix
  hc <- hclust(as.dist(n_genes - nmf_intersect), method = "average")
  hc <- reorder(as.dendrogram(hc), colMeans(nmf_intersect))
  nmf_intersect <- nmf_intersect[order.dendrogram(hc), order.dendrogram(hc)]

  saveRDS(nmf_intersect,    file = file.path(save_path, "nmf_intersect.RDS"))
  saveRDS(nmf_programs_sig, file = file.path(save_path, "nmf_programs_sig.RDS"))

  # iterative clustering
  nmf_intersect_KEEP    <- nmf_intersect
  nmf_programs_sig_KEEP <- nmf_programs_sig

  Sorted_intersection <- sort(apply(nmf_intersect, 2, function(x) (length(which(x >= Min_intersect_initial)) - 1)), decreasing = TRUE)
  Cluster_list <- list(); MP_list <- list(); k <- 1; Curr_cluster <- c()

  while (Sorted_intersection[1] > Min_group_size) {
    Curr_cluster <- c(Curr_cluster, names(Sorted_intersection[1]))
    Genes_MP <- nmf_programs_sig[, names(Sorted_intersection[1])]
    nmf_programs_sig <- nmf_programs_sig[, -match(names(Sorted_intersection[1]), colnames(nmf_programs_sig))]
    Intersection_with_Genes_MP <- sort(apply(nmf_programs_sig, 2, function(x) length(intersect(Genes_MP, x))), decreasing = TRUE)
    NMF_history <- Genes_MP

    while (Intersection_with_Genes_MP[1] >= Min_intersect_cluster) {
      Curr_cluster <- c(Curr_cluster, names(Intersection_with_Genes_MP)[1])
      Genes_MP_temp   <- sort(table(c(NMF_history, nmf_programs_sig[, names(Intersection_with_Genes_MP)[1]])), decreasing = TRUE)
      Genes_at_border <- Genes_MP_temp[which(Genes_MP_temp == Genes_MP_temp[n_genes])]

      if (length(Genes_at_border) > 1) {
        Genes_curr_NMF_score <- c()
        for (i in Curr_cluster) {
          curr_study <- paste(strsplit(i, "[.]")[[1]][1:which(strsplit(i, "[.]")[[1]] == "RDS")], collapse = ".")
          Q <- Genes_nmf_w_basis[[curr_study]][match(names(Genes_at_border), toupper(rownames(Genes_nmf_w_basis[[curr_study]])))[!is.na(match(names(Genes_at_border), toupper(rownames(Genes_nmf_w_basis[[curr_study]]))))], i]
          names(Q) <- names(Genes_at_border[!is.na(match(names(Genes_at_border), toupper(rownames(Genes_nmf_w_basis[[curr_study]]))))])
          Genes_curr_NMF_score <- c(Genes_curr_NMF_score, Q)
        }
        Genes_curr_NMF_score_sort <- sort(Genes_curr_NMF_score, decreasing = TRUE)
        Genes_curr_NMF_score_sort <- Genes_curr_NMF_score_sort[unique(names(Genes_curr_NMF_score_sort))]
        Genes_MP_temp <- c(names(Genes_MP_temp[which(Genes_MP_temp > Genes_MP_temp[n_genes])]), names(Genes_curr_NMF_score_sort))
      } else {
        Genes_MP_temp <- names(Genes_MP_temp)[1:n_genes]
      }
      NMF_history <- c(NMF_history, nmf_programs_sig[, names(Intersection_with_Genes_MP)[1]])
      Genes_MP <- Genes_MP_temp[1:n_genes]
      nmf_programs_sig <- nmf_programs_sig[, -match(names(Intersection_with_Genes_MP)[1], colnames(nmf_programs_sig))]
      Intersection_with_Genes_MP <- sort(apply(nmf_programs_sig, 2, function(x) length(intersect(Genes_MP, x))), decreasing = TRUE)
    }

    Cluster_list[[paste0("Cluster_", k)]] <- Curr_cluster
    MP_list[[paste0("MP_", k)]] <- Genes_MP
    k <- k + 1
    nmf_intersect <- nmf_intersect[-match(Curr_cluster, rownames(nmf_intersect)), -match(Curr_cluster, colnames(nmf_intersect))]
    Sorted_intersection <- sort(apply(nmf_intersect, 2, function(x) (length(which(x >= Min_intersect_initial)) - 1)), decreasing = TRUE)
    Curr_cluster <- c()
  }

  # similarity matrix re-ordered by MP (long format)
  inds_sorted <- c()
  for (j in seq_along(Cluster_list)) inds_sorted <- c(inds_sorted, match(Cluster_list[[j]], colnames(nmf_intersect_KEEP)))
  inds_new <- c(inds_sorted, which(is.na(match(1:dim(nmf_intersect_KEEP)[2], inds_sorted))))
  melt_mat <- reshape2::melt(nmf_intersect_KEEP[inds_new, inds_new])

  MP_tbl <- do.call(cbind, MP_list)
  list(clusters = Cluster_list, MP_list = MP_list, MP_tbl = MP_tbl, nmf_intersect_melt = melt_mat)
}

# -------------------------------------------------------------------------------------------
# plot_mp_similarity_heatmap (Figure S3A)
#   res        : output of derive_NMF_metaprograms()
#   M          : nmf_intersect.RDS (program x program shared genes)
#   sig        : nmf_programs_sig.RDS (top 50 genes of each robust program)
#   sm         : sample table used for NMF (columns sample, Hist2 = NSCLC / SCLC, DCB = DCB / NDB)
#   en         : ORA table (columns MP, Pathway, padj) from the pathway-enrichment script
#   out_prefix : output file name without extension (.png and .pdf are written)
#   colors     : 00_common/color.R must be sourced first (MP_COL, HIST2_COL, DCB_COL, SAMPLE_PAL_*, SHARED_GENES_COL)
# Genes in each MP block: top NG genes of the MP signature by recurrence (number of contributing programs
# that include the gene in their own top 50); GENE_OVR replaces them for selected MPs.
# Pathways per MP: ORA adjusted P < 0.05, top TOPN by adjusted P, the same cleaned name from two databases kept once.
# -------------------------------------------------------------------------------------------
plot_mp_similarity_heatmap <- function(res, M, sig, sm, en, out_prefix,
                                       ENTRY_SUFFIX = "_rank4_9_nruns10.RDS",
                                       GENE_OVR = list(MP_6 = c("B2M", "HLA-A", "HLA-C", "CALR", "PDIA3", "HSPA5")),   # MHC-I + ER chaperone / peptide-loading genes of the MP6 signature
                                       TOPN = 5, NG = 4, BODY = 136, PW = 48, MINBLK = 11, XMAX = 21, W = 10, H = 7) {
  suppressMessages({ library(ComplexHeatmap); library(circlize); library(grid) })
  FS <- list(gene = 6.8, path = 6.2, path_wrap = 5.2, axis = 5.5, anno = 7, title = 7.5)
  MP_PAL <- unname(MP_COL); HIS_COL <- HIST2_COL

  sample_of <- function(p) strsplit(p, ENTRY_SUFFIX, fixed = TRUE)[[1]][1]; h2 <- setNames(as.character(sm$Hist2), sm$sample); d2 <- setNames(as.character(sm$DCB), sm$sample)
  progs <- colnames(M); mp_of <- setNames(rep("unassigned", length(progs)), progs); mp_levels <- character(0)
  for (cl in names(res$clusters)) { mp <- sub("Cluster_", "MP_", cl); mp_of[res$clusters[[cl]]] <- mp; mp_levels <- c(mp_levels, mp) }
  names(res$clusters) <- mp_levels; names(res$MP_list) <- mp_levels
  samp_of <- setNames(vapply(progs, sample_of, character(1)), progs); hist_of <- setNames(unname(h2[samp_of]), progs); dcb_of <- setNames(unname(d2[samp_of]), progs)
  SMP <- sm$sample[order(sm$Hist2, sm$sample)]; SMP_H <- sm$Hist2[match(SMP, sm$sample)]
  WARM <- SAMPLE_PAL_NSCLC; COOL <- SAMPLE_PAL_SCLC
  SMP_COL <- setNames(c(WARM[seq_len(sum(SMP_H == "NSCLC"))], COOL[seq_len(sum(SMP_H == "SCLC"))]), SMP); stopifnot(!anyNA(SMP_COL))
  mp_cols <- setNames(c(MP_PAL[seq_along(mp_levels)], "grey85"), c(mp_levels, "unassigned"))

  ## matrix in MP-block order
  clustered <- unlist(res$clusters, use.names = FALSE); ord <- c(clustered, setdiff(progs, clustered)); ord <- ord[ord %in% progs]
  Mo <- M[ord, ord]; diag(Mo) <- NA
  mp_f <- factor(mp_of[ord], levels = c(mp_levels, "unassigned")); hist_f <- factor(hist_of[ord], levels = names(HIS_COL)); samp_f <- factor(samp_of[ord], levels = SMP); dcb_f <- factor(dcb_of[ord], levels = names(DCB_COL)); stopifnot(!any(is.na(hist_f)), !any(is.na(samp_f)), !any(is.na(dcb_f)))

  ## genes per MP: recurrence (% of contributing programs using the gene), top NG of the MP's own signature
  prog_genes <- setNames(lapply(seq_len(ncol(sig)), function(j) unique(na.omit(sig[, j]))), colnames(sig))
  GENE <- lapply(mp_levels, function(mp) { pr <- res$clusters[[mp]]; tb <- table(unlist(prog_genes[pr])); g <- res$MP_list[[mp]]; r <- as.integer(tb[g]); r[is.na(r)] <- 0; head(g[order(-r)], NG) }); names(GENE) <- mp_levels
  for (mp in names(GENE_OVR)) { stopifnot(all(GENE_OVR[[mp]] %in% res$MP_list[[mp]])); GENE[[mp]] <- GENE_OVR[[mp]] }
  ## pathways per MP: ORA padj < 0.05, top TOPN by padj, same cleaned name from two DBs kept once
  clean <- function(x) gsub("_", " ", gsub("^(HALLMARK_|GOBP_|GOCC_|GOMF_|REACTOME_|KEGG_)", "", x))
  EN <- lapply(mp_levels, function(mp) { d <- en[en$MP == mp & en$padj < 0.05, ]; d <- d[order(d$padj), ]; d$lab <- clean(d$Pathway); d <- head(d[!duplicated(d$lab), ], TOPN)
    data.frame(lab = d$lab, x = pmin(-log10(pmax(d$padj, 1e-300)), 20)) }); names(EN) <- mp_levels
  PATH <- lapply(EN, `[[`, "lab"); PX <- lapply(EN, `[[`, "x")

  col_fun <- colorRamp2(c(0, 6, 12, 18, 25), SHARED_GENES_COL)
  LG <- list(title_gp = gpar(fontsize = 7.5, fontface = "bold"), labels_gp = gpar(fontsize = 6.5), grid_height = unit(3, "mm"), grid_width = unit(3, "mm"))
  ta <- HeatmapAnnotation(MP = mp_f, Histology = hist_f, DCB = dcb_f, Sample = samp_f, col = list(MP = mp_cols, Histology = HIS_COL, DCB = DCB_COL, Sample = SMP_COL), simple_anno_size = unit(2.2, "mm"), border = FALSE, gap = unit(0.5, "mm"),
    annotation_name_side = "left", annotation_name_gp = gpar(fontsize = FS$anno, fontface = "bold"), show_legend = c(MP = FALSE, Histology = TRUE, DCB = TRUE, Sample = FALSE), annotation_legend_param = list(Histology = LG, DCB = LG))
  la <- rowAnnotation(MP = mp_f, col = list(MP = mp_cols), simple_anno_size = unit(2.2, "mm"), border = FALSE, show_legend = FALSE, show_annotation_name = FALSE)
  lg_smp <- packLegend(
    Legend(title = "Sample (NSCLC)", at = SMP[SMP_H == "NSCLC"], legend_gp = gpar(fill = SMP_COL[SMP_H == "NSCLC"]), ncol = 2, title_gp = LG$title_gp, labels_gp = LG$labels_gp, grid_height = unit(3, "mm"), grid_width = unit(3, "mm")),
    Legend(title = "Sample (SCLC)",  at = SMP[SMP_H == "SCLC"],  legend_gp = gpar(fill = SMP_COL[SMP_H == "SCLC"]),  ncol = 2, title_gp = LG$title_gp, labels_gp = LG$labels_gp, grid_height = unit(3, "mm"), grid_width = unit(3, "mm")), gap = unit(2, "mm"))
  ht <- Heatmap(Mo, name = "Shared genes", col = col_fun, na_col = "grey92", cluster_rows = FALSE, cluster_columns = FALSE, show_row_names = FALSE, show_column_names = FALSE,
    row_split = mp_f, column_split = mp_f, row_gap = unit(0.5, "mm"), column_gap = unit(0.5, "mm"), column_title = NULL,
    row_title = NULL, left_annotation = la,
    top_annotation = ta, right_annotation = rowAnnotation(path = anno_empty(border = FALSE, width = unit(PW, "mm")), show_annotation_name = FALSE),
    rect_gp = gpar(col = NA), border = FALSE, width = unit(BODY, "mm"), height = unit(BODY, "mm"),
    heatmap_legend_param = c(list(at = c(0, 10, 20, 30), legend_height = unit(22, "mm")), LG))

  BLK <- as.integer(table(mp_f)[mp_levels]) / length(ord) * BODY
  SLOT <- 2.4   # mm of block height per label line; a wrapped (2-line) label takes two slots and a taller bar
  CAP <- pmax(1L, floor((BLK - 0.6) / SLOT))
  wrap_lab <- function(lab, maxw) { fs <- FS$path   # full name; if wider than the panel: wrap to 2 lines and shrink
    if (convertWidth(grobWidth(textGrob(lab, gp = gpar(fontsize = fs))), "mm", valueOnly = TRUE) > maxw) { fs <- FS$path_wrap; w <- 70
      repeat { lab2 <- paste(strwrap(lab, w), collapse = "\n"); if (convertWidth(grobWidth(textGrob(lab2, gp = gpar(fontsize = fs))), "mm", valueOnly = TRUE) <= maxw || w <= 20) break; w <- w - 4 }; lab <- lab2 }
    list(lab = lab, fs = fs, lines = 1L + grepl("\n", lab)) }
  deco <- function() {
    for (k in seq_along(mp_levels)) {
      decorate_annotation("path", slice = k, { if (length(PATH[[k]]) == 0) return(invisible()); maxw <- PW - 3
        L <- lapply(PATH[[k]], wrap_lab, maxw = maxw); ln <- vapply(L, `[[`, integer(1), "lines"); n <- max(1L, sum(cumsum(ln) <= CAP[k])); n <- min(n, TOPN)   # as many labels as fit the block
        L <- L[seq_len(n)]; ln <- ln[seq_len(n)]; x <- PX[[k]][seq_len(n)]; h <- ln / sum(ln); yc <- 1 - (cumsum(h) - h / 2)
        pushViewport(viewport(xscale = c(0, XMAX), yscale = c(0, 1), x = unit(1, "mm"), width = unit(1, "npc") - unit(1, "mm"), just = "left"))
        grid.rect(x = unit(0, "native"), y = unit(yc, "native"), width = unit(x, "native"), height = unit(0.82 * h, "native"), just = "left", gp = gpar(fill = mp_cols[mp_levels[k]], col = NA))
        for (i in seq_len(n)) grid.text(L[[i]]$lab, x = unit(0.8, "mm"), y = unit(yc[i], "native"), just = "left", gp = gpar(fontsize = L[[i]]$fs, lineheight = 0.8))
        grid.lines(x = unit(c(0, 0), "native"), y = unit(c(0, 1), "npc"), gp = gpar(col = "grey40", lwd = 0.5))
        if (k == length(mp_levels)) { grid.xaxis(at = c(0, 10, 20), gp = gpar(fontsize = FS$axis, col = "grey40")); grid.text(expression(-log[10]*"(adj. P)"), x = unit(10, "native"), y = unit(-5.5, "mm"), just = c("centre", "top"), gp = gpar(fontsize = FS$path)) }
        popViewport() })
      decorate_heatmap_body("Shared genes", row_slice = k, column_slice = k, { g <- GENE[[k]]; per <- ceiling(length(g) / 2)   # two lines, text only (white halo), may exceed the block
        txt <- paste(c(paste(g[seq_len(per)], collapse = ", "), paste(g[-seq_len(per)], collapse = ", ")), collapse = "\n"); fs <- FS$gene
        for (dx in c(-1, 0, 1)) for (dy in c(-1, 0, 1)) if (dx != 0 || dy != 0) grid.text(txt, x = unit(0.5, "npc") + unit(0.2 * dx, "mm"), y = unit(0.5, "npc") + unit(0.2 * dy, "mm"), gp = gpar(fontsize = fs, fontface = "italic", col = "white", lineheight = 0.85))
        grid.text(txt, gp = gpar(fontsize = fs, fontface = "italic", col = "black", lineheight = 0.85), just = "centre") }) }
    decorate_annotation("path", slice = 1, { grid.text("Pathway enrichment (ORA, padj < 0.05)", x = unit(1, "mm"), y = unit(1, "npc") + unit(2, "mm"), just = c("left", "bottom"), gp = gpar(fontsize = FS$title, fontface = "bold")) }) }
  DRAW <- function() { ob <- draw(ht, merge_legend = TRUE, heatmap_legend_side = "right", annotation_legend_side = "right", annotation_legend_list = list(lg_smp), padding = unit(c(3, 3, 3, 3), "mm")); deco(); ob }
  for (dev in c("png", "pdf")) { f <- paste0(out_prefix, ".", dev)
    if (dev == "png") png(f, width = W, height = H, units = "in", res = 600) else cairo_pdf(f, width = W, height = H)
    DRAW(); dev.off() }
  invisible(list(genes = GENE, pathways = PATH))
}
