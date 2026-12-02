# =============================================================================
# 05. Metaprograms (MPs): robust NMF programs -> iterative clustering (Gavish et al., 2023)
#
# Input : NMF_DIR/Genes_nmf_w_basis.rds (04_nmf.R), SAMPLE_TABLE (04_nmf.R)
# Steps : top 50 genes of each program
#         -> robust programs: >= 35 shared genes with another program of the same sample, <= 10 with already
#            selected programs of the same sample, >= 10 with a program of another sample
#         -> iterative clustering of robust programs sharing >= 10 genes; clusters of more than MIN_GROUP_SIZE
#            programs = MPs; MP genes = top 50 genes by recurrence across the cluster's programs
#         -> MP class by the histology of contributing programs (SCLC fraction >= 0.8 SCLC-specific,
#            <= 0.2 NSCLC-specific, otherwise shared)
# Output: RES_DIR/MP_result.rds, nmf_intersect.RDS, nmf_programs_sig.RDS; Meta_Programs_genes.csv; MP_annotation.csv
# Tools : functions in nmf_utils.R (robust_nmf_programs: tiroshlab/3ca; derive_NMF_metaprograms)
# =============================================================================
source("nmf_utils.R")

NMF_DIR      <- "nmf"
SAMPLE_TABLE <- "sample_meta_used.rds"
RES_DIR      <- "nmf_results"
ENTRY_SUFFIX <- "_rank4_9_nruns10.RDS"

N_GENES_PROG <- 50
INTRA_MIN <- 35; INTRA_MAX <- 10; INTER_MIN <- 10
MIN_INTERSECT_INITIAL <- 10; MIN_INTERSECT_CLUSTER <- 10
MIN_GROUP_SIZE <- 3          # set for this cohort (function default 5): MP = cluster of > 3 programs

dir.create(RES_DIR, showWarnings = FALSE)

## ---- 1. metaprograms -----------------------------------------------------------------------------
Genes_nmf_w_basis <- readRDS(file.path(NMF_DIR, "Genes_nmf_w_basis.rds"))
samp_meta <- readRDS(SAMPLE_TABLE)

res <- derive_NMF_metaprograms(
  Genes_nmf_w_basis,
  n_genes = N_GENES_PROG,
  intra_min = INTRA_MIN, intra_max = INTRA_MAX, inter_min = INTER_MIN,
  Min_intersect_initial = MIN_INTERSECT_INITIAL, Min_intersect_cluster = MIN_INTERSECT_CLUSTER,
  Min_group_size = MIN_GROUP_SIZE,
  save_path = RES_DIR)
saveRDS(res, file.path(RES_DIR, "MP_result.rds"))
write.csv(res$MP_tbl, "Meta_Programs_genes.csv", row.names = FALSE)

## ---- 2. MP class by histology of contributing programs ---------------------------------------------
sample_of <- function(prog) strsplit(prog, ENTRY_SUFFIX, fixed = TRUE)[[1]][1]
h2 <- setNames(samp_meta$Hist2, samp_meta$sample)

anno <- do.call(rbind, lapply(names(res$clusters), function(cl) {
  progs <- res$clusters[[cl]]
  samps <- unique(vapply(progs, sample_of, character(1)))
  ph <- h2[vapply(progs, sample_of, character(1))]
  n_nsclc <- sum(ph == "NSCLC", na.rm = TRUE); n_sclc <- sum(ph == "SCLC", na.rm = TRUE)
  frac_sclc <- if ((n_nsclc + n_sclc) == 0) NA_real_ else n_sclc / (n_nsclc + n_sclc)
  cls <- if (is.na(frac_sclc)) "unclassified" else if (frac_sclc >= 0.8) "SCLC-specific" else if (frac_sclc <= 0.2) "NSCLC-specific" else "Shared"
  data.frame(MP = sub("Cluster_", "MP_", cl), n_programs = length(progs), n_samples = length(samps),
             n_NSCLC_prog = n_nsclc, n_SCLC_prog = n_sclc, frac_SCLC = round(frac_sclc, 2),
             class = cls, samples = paste(samps, collapse = ";"), stringsAsFactors = FALSE)
}))
write.csv(anno, "MP_annotation.csv", row.names = FALSE)
print(anno[, c("MP", "n_programs", "n_samples", "n_NSCLC_prog", "n_SCLC_prog", "frac_SCLC", "class")])
