# =============================================================================
# 02. Candidate genes for the immune infiltration score: immune vs non-immune cells (single-cell cohort)
#
# Input : IN_RDS (integrated_lineage.rds, 02_preprocessing_and_lineage_annotation/03_integration_clustering_lineage.R; cell_lineage),
#         LV1_MARKERS (FindAllMarkers table of the immune lv1 subsets; columns cluster, gene, avg_log2FC, pct.1, pct.2)
# Steps : cells labelled immune (NK/T, Myeloid, B/plasma, Mast) or non-immune (Epithelial, Stromal, RBC, Oligodendrocyte)
#         -> FindMarkers immune vs non-immune (Wilcoxon, only.pos, min.pct 0.10, logfc.threshold 0.25, max 20,000 cells per group)
#         -> candidates: pct.1 >= 0.20, pct.2 <= 0.35, pct.1 - pct.2 >= 0.15, avg_log2FC >= 0.35, excluding
#            T / B cell state-related genes (activation, exhaustion, cytotoxicity, proliferation, plasma / class-switched B)
#            and non-immune contamination patterns
#         -> the 20 genes of the infiltration score (INFILTRATION_GENES in signatures.R) were then selected from these
#            candidates as representative pan-immune candidates (not scripted)
# Output: panimmune_immune_vs_nonimmune_DEG.csv, panimmune_candidates.csv
# Tools : Seurat 5, dplyr, readr
# =============================================================================
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(readr) })

IN_RDS        <- "integrated_lineage.rds"
LV1_MARKERS   <- "lv1_FindAllMarkers.csv"
OUT_DEG       <- "panimmune_immune_vs_nonimmune_DEG.csv"
OUT_CANDIDATE <- "panimmune_candidates.csv"

obj <- readRDS(IN_RDS)
DefaultAssay(obj) <- "RNA"

lineage <- as.character(obj$cell_lineage)
immune_lineages <- c("NK/T", "Myeloid", "B/plasma", "Mast")
nonimmune_lineages <- c("Epithelial", "Stromal", "RBC", "Oligodendrocyte")
obj$immune_status <- ifelse(lineage %in% immune_lineages, "immune", ifelse(lineage %in% nonimmune_lineages, "nonimmune", NA))
obj2 <- subset(obj, cells = colnames(obj)[!is.na(obj$immune_status)])
Idents(obj2) <- obj2$immune_status

pan_deg <- FindMarkers(obj2, ident.1 = "immune", ident.2 = "nonimmune", assay = "RNA", slot = "data", test.use = "wilcox",
                       only.pos = TRUE, min.pct = 0.10, logfc.threshold = 0.25, max.cells.per.ident = 20000)
pan_deg$gene <- rownames(pan_deg)
pan_deg <- pan_deg %>%
  relocate(gene) %>%
  mutate(pct_diff = pct.1 - pct.2, pan_score = avg_log2FC * pmax(pct_diff, 0)) %>%
  arrange(desc(pan_score), desc(avg_log2FC))
write_csv(pan_deg, OUT_DEG)

## exclusion lists
lv1 <- read_csv(LV1_MARKERS, show_col_types = FALSE) %>%
  mutate(avg_log2FC = as.numeric(avg_log2FC), pct.1 = as.numeric(pct.1), pct.2 = as.numeric(pct.2), pct_diff = pct.1 - pct.2)
top50_by_cluster <- lv1 %>% arrange(cluster, desc(avg_log2FC), desc(pct_diff)) %>% group_by(cluster) %>% slice_head(n = 50) %>% ungroup()
treg_blacklist <- top50_by_cluster %>% filter(cluster == "Treg") %>% pull(gene)
state_blacklist <- c(
  "FOXP3", "IL2RA", "CTLA4", "IKZF2", "TIGIT", "ICOS", "CCR8",
  "TNFRSF18", "TNFRSF4", "BATF", "TOX", "TOX2", "PDCD1", "LAG3",
  "HAVCR2", "CXCL13", "TNFRSF9", "GZMB", "GZMK", "GZMH", "PRF1",
  "NKG7", "GNLY", "IFNG", "MKI67", "TOP2A", "STMN1", "TYMS", "RRM2",
  "MCM10", "CDCA5", "AICDA", "IGHG1", "IGHG3", "IGHG4", "IGHA1",
  "IGHD", "IGKC", "JCHAIN", "MZB1", "XBP1")
contam_blacklist_patterns <- c(
  "^KRT", "^MUC", "^SFTPA", "^SFTPB", "^SFTPC", "^SCGB", "^CEACAM",
  "^COL[0-9]", "^DCN$", "^LUM$", "^ACTA2$", "^PECAM1$", "^VWF$",
  "^HBA", "^HBB", "^ALAS2$", "^MBP$", "^PLP1$", "^MOG$")
is_contam_gene <- function(x) Reduce(`|`, lapply(contam_blacklist_patterns, function(p) grepl(p, x)))

pan_candidates <- pan_deg %>%
  filter(pct.1 >= 0.20, pct.2 <= 0.35, pct_diff >= 0.15, avg_log2FC >= 0.35,
         !gene %in% unique(c(treg_blacklist, state_blacklist)), !is_contam_gene(gene))
write_csv(pan_candidates, OUT_CANDIDATE)
