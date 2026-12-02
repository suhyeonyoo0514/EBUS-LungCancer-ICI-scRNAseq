# =============================================================================
# 04. Per-sample NMF of malignant cells (Gavish et al., 2023)
#
# Input : TUMOR_RDS (02_cnv_score_and_malignant_classification.R: malignant cells;
#         meta.data incl. orig.ident, Analysis_status, Histology, DCB = DCB / NDB)
# Steps : 1. input: Core samples with >= MIN_CELLS malignant cells
#            -> per sample: exclude mitochondrial, ribosomal, mitochondrial-ribosomal and hemoglobin genes
#               -> top N_TOP_GENES genes by mean expression (log-normalized data) -> center each gene -> negative values set to 0
#         2. NMF: ranks 4-9, 10 runs per rank (seed = NMF_SEED + run), brunet, default maxIter (run to convergence),
#            every (sample, rank, run) run in parallel over all cores
#         3. per (sample, rank): basis W of the run with the lowest residual (best of NMF_NRUN);
#            per sample: W of ranks 4-9 combined; programs named "<sample>_rank4_9_nruns10.RDS.<rank>.<program>"
# Run   : 04_nmf.sh (Linux server)
# Output: SAMPLE_TABLE (samples used), INPUT_DIR/<sample>.rds,
#         NMF_DIR/Genes_nmf_w_basis.rds (one gene x program matrix per sample; input of 05_metaprograms.R)
# Tools : Seurat 5, NMF (R package), parallel
# =============================================================================
library(Seurat)
library(Matrix)
library(NMF)
library(parallel)

TUMOR_RDS    <- "tumor_only.rds"
SAMPLE_TABLE <- "sample_meta_used.rds"
INPUT_DIR    <- "nmf_input"
NMF_DIR      <- "nmf"

MIN_CELLS    <- 100
N_TOP_GENES  <- 7000
NMF_RANKS    <- 4:9
NMF_NRUN     <- 10
NMF_METHOD   <- "brunet"
NMF_SEED     <- 123
ENTRY_SUFFIX <- "_rank4_9_nruns10.RDS"

DIR_RUNS <- file.path(NMF_DIR, "runs"); DIR_PART <- file.path(NMF_DIR, "parts")
for (d in c(INPUT_DIR, DIR_RUNS, DIR_PART)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
hist2 <- function(h) ifelse(h == "SCLC", "SCLC", "NSCLC")

## confounder genes excluded from the NMF input
HB_GENES <- c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ","HBBP1")
is_confounder <- function(g) {
  mt    <- grepl("^MT-", g)                              # mitochondrial
  ribo  <- grepl("^RP[SL]", g) & !grepl("^RPS6K", g)     # cytosolic ribosomal (RPS6K kinases kept)
  mribo <- grepl("^MRP[SL]", g)                          # mitochondrial ribosomal
  hb    <- g %in% HB_GENES                               # hemoglobin
  mt | ribo | mribo | hb
}

## ---- 1. input: relative expression per sample ---------------------------------------------------
obj <- readRDS(TUMOR_RDS)
core_cells <- rownames(obj@meta.data)[obj@meta.data$Analysis_status == "Core" & !is.na(obj@meta.data$Analysis_status)]
md <- obj@meta.data[core_cells, ]
ncell <- table(md$orig.ident)
keep_samples <- names(ncell)[ncell >= MIN_CELLS]

samp_meta <- do.call(rbind, lapply(keep_samples, function(s) {
  m <- md[md$orig.ident == s, ][1, ]
  data.frame(sample = s, ncell = as.integer(ncell[s]), Histology = m$Histology, Hist2 = hist2(m$Histology), DCB = m$DCB, stringsAsFactors = FALSE)
}))
samp_meta <- samp_meta[order(samp_meta$Hist2, samp_meta$DCB, -samp_meta$ncell), ]
saveRDS(samp_meta, SAMPLE_TABLE)
print(table(samp_meta$Hist2, samp_meta$DCB))

dat <- LayerData(obj, assay = "RNA", layer = "data")[, core_cells]
rm(obj); invisible(gc())
for (s in keep_samples) {
  cells_s <- rownames(md)[md$orig.ident == s]
  m <- as.matrix(dat[, cells_s])
  m <- m[!is_confounder(rownames(m)), , drop = FALSE]   # confounders excluded before the top-gene selection
  m <- m[rowSums(m) > 0, , drop = FALSE]
  gm <- rowMeans(m)
  top <- names(sort(gm, decreasing = TRUE))[1:min(N_TOP_GENES, length(gm))]
  m <- m[top, , drop = FALSE]
  m <- m - rowMeans(m)
  m[m < 0] <- 0
  m <- m[rowSums(m) > 0, , drop = FALSE]
  saveRDS(m, file.path(INPUT_DIR, paste0(s, ".rds")))
}
rm(dat); invisible(gc())

## ---- 2. single NMF runs (sample x rank x run) -------------------------------------------------------
samples <- sub("\\.rds$", "", list.files(INPUT_DIR, pattern = "\\.rds$"))
ncell_in <- sapply(samples, function(s) ncol(readRDS(file.path(INPUT_DIR, paste0(s, ".rds")))))
jobs <- do.call(rbind, lapply(samples, function(s) do.call(rbind, lapply(NMF_RANKS, function(r)
  data.frame(sample = s, rank = r, run = seq_len(NMF_NRUN), ncell = ncell_in[s], stringsAsFactors = FALSE)))))
jobs <- jobs[order(-jobs$ncell * jobs$rank), ]          # largest jobs first (scheduling only)
job_list <- split(jobs, seq_len(nrow(jobs)))

run_one <- function(j) {
  m <- readRDS(file.path(INPUT_DIR, paste0(j$sample, ".rds")))
  fit <- NMF::nmf(m, rank = j$rank, nrun = 1, method = NMF_METHOD, seed = NMF_SEED + j$run, .pbackend = "seq")   # default maxIter
  saveRDS(list(resid = NMF::residuals(fit), w = NMF::basis(fit)),
          file.path(DIR_RUNS, sprintf("%s.%d.%d.rds", j$sample, j$rank, j$run)))
  "ok"
}
res <- mclapply(job_list, run_one, mc.cores = detectCores(), mc.preschedule = FALSE)

## ---- 3. best run per (sample, rank); ranks combined per sample -------------------------------------
for (s in samples) for (r in NMF_RANKS) {
  runs <- lapply(file.path(DIR_RUNS, sprintf("%s.%d.%d.rds", s, r, seq_len(NMF_NRUN))), readRDS)
  best <- runs[[which.min(vapply(runs, function(x) x$resid, numeric(1)))]]
  w <- best$w
  colnames(w) <- paste0(s, ENTRY_SUFFIX, ".", r, ".", seq_len(ncol(w)))
  saveRDS(w, file.path(DIR_PART, paste0(s, ".", r, ".rds")))
}
Genes_nmf_w_basis <- list()
for (s in samples) Genes_nmf_w_basis[[paste0(s, ENTRY_SUFFIX)]] <- do.call(cbind, lapply(file.path(DIR_PART, paste0(s, ".", NMF_RANKS, ".rds")), readRDS))
saveRDS(Genes_nmf_w_basis, file.path(NMF_DIR, "Genes_nmf_w_basis.rds"))
