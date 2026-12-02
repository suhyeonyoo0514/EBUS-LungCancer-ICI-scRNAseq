# =============================================================================
# 06. Pathway over-representation analysis (ORA) of the metaprograms and the metaprogram heatmap (Figure S3A)
#
# Input : RES_DIR/MP_result.rds, nmf_intersect.RDS, nmf_programs_sig.RDS (05_metaprograms.R),
#         NMF_DIR/Genes_nmf_w_basis.rds and SAMPLE_TABLE (04_nmf.R)
# Steps : universe = all genes of the per-sample NMF inputs
#         -> clusterProfiler::enricher per MP against MSigDB Hallmark, GO:BP and KEGG (C2 CP:KEGG)
#            (gene-set size 10-500, Benjamini-Hochberg within each MP)
#         -> Figure S3A: program x program shared genes in MP-block order, representative genes and
#            ORA pathways (adjusted P < 0.05) of each MP (plot_mp_similarity_heatmap in nmf_utils.R)
# Output: MP_enrichment_full.csv, MP_similarity_heatmap.png / .pdf
# Tools : clusterProfiler 4.14.6, msigdbr, ComplexHeatmap
# =============================================================================
library(clusterProfiler)
library(msigdbr)
source("../00_common/color.R")
source("nmf_utils.R")

NMF_DIR      <- "nmf"
RES_DIR      <- "nmf_results"
SAMPLE_TABLE <- "sample_meta_used.rds"
OUT_ORA      <- "MP_enrichment_full.csv"
OUT_HEATMAP  <- "MP_similarity_heatmap"

## ---- 1. ORA per MP ---------------------------------------------------------------------------------
res     <- readRDS(file.path(RES_DIR, "MP_result.rds"))
MP_list <- res$MP_list; nMP <- length(MP_list)

Genes_nmf_w_basis <- readRDS(file.path(NMF_DIR, "Genes_nmf_w_basis.rds"))
universe <- toupper(unique(unlist(lapply(Genes_nmf_w_basis, rownames))))

get_sets_df <- function(cat, subcat = NULL) {
  m <- tryCatch(msigdbr(species = "Homo sapiens", category = cat, subcategory = subcat),
                error = function(e) msigdbr(species = "Homo sapiens", collection = cat, subcollection = subcat))   # newer msigdbr argument names
  data.frame(gs_name = m$gs_name, gene_symbol = toupper(m$gene_symbol), stringsAsFactors = FALSE)
}
t2g <- rbind(get_sets_df("H"), get_sets_df("C5", "GO:BP"), get_sets_df("C2", "CP:KEGG"))

ora <- do.call(rbind, lapply(names(MP_list), function(mn) {
  mp <- toupper(intersect(MP_list[[mn]], universe))
  e  <- clusterProfiler::enricher(gene = mp, universe = universe, TERM2GENE = t2g,
                                  pvalueCutoff = 1, qvalueCutoff = 1, pAdjustMethod = "BH",
                                  minGSSize = 10, maxGSSize = 500)
  d  <- as.data.frame(e)
  if (nrow(d) == 0) return(NULL)
  data.frame(MP = mn, Pathway = d$ID, overlap = d$Count, k_MP = length(mp), pval = d$pvalue, padj = d$p.adjust, stringsAsFactors = FALSE)
}))
ora$MP <- factor(ora$MP, levels = paste0("MP_", 1:nMP))
ora$source <- sub("_.*", "", ora$Pathway)                  # HALLMARK / GOBP / KEGG
write.csv(ora, OUT_ORA, row.names = FALSE)

## ---- 2. Figure S3A -----------------------------------------------------------------------------------
M   <- readRDS(file.path(RES_DIR, "nmf_intersect.RDS"))
sig <- readRDS(file.path(RES_DIR, "nmf_programs_sig.RDS"))
sm  <- readRDS(SAMPLE_TABLE)
en  <- read.csv(OUT_ORA)
plot_mp_similarity_heatmap(res, M, sig, sm, en, out_prefix = OUT_HEATMAP)
