# =============================================================================
# 02. Cell barcode -> donor table for each multiplexed pool
#
# Input : curated cluster-to-donor table (from Assign_output/ref_clust_pearson_correlations.tsv of 01), columns
#           Batch    pool
#           CLUST    freemuxlet cluster (CLUST0, CLUST1, ...)
#           <ASSIGN_COL>  "<n>-<donor>" or "AMB" (final assignment; column "Assignment.7" in our table)
#         freemuxlet per-droplet calls: <FREEMUXLET_DIR>/freemuxlet_output_<pool>/freemuxlet/dsc_pileup.<pool>.freemuxlet.clust1.samples.gz
# Output: list (one data.frame per pool) of BARCODE, DROPLET.TYPE (SNG / DBL / AMB), Batch, orig.ident (donor, DBL, AMB, or AMB cluster)
#         -> input of 02_preprocessing_and_lineage_annotation
# Tools : R (dplyr, stringr)
# =============================================================================
library(dplyr)
library(stringr)

ASSIGN_TABLE   <- "pool-cluster-to-sample.csv"
ASSIGN_COL     <- "Assignment.7"
FREEMUXLET_DIR <- "."
OUT_RDS        <- "per-pool-barcode-sample.rds"

# cluster -> donor ("<n>-<donor>" -> "<donor>"; AMB clusters stay "AMB")
assignTab <- read.csv(ASSIGN_TABLE) %>%
  rename(donor = all_of(ASSIGN_COL)) %>%
  mutate(donor = ifelse(donor == "AMB", "AMB", str_split_fixed(pattern = "-", donor, n = 2)[, 2])) %>%
  select(Batch, CLUST, donor)

df.list <- list()
for (pool in unique(assignTab$Batch)) {
  tmp.df <- read.table(gzfile(file.path(FREEMUXLET_DIR, paste0("freemuxlet_output_", pool), "freemuxlet",
                                        paste0("dsc_pileup.", pool, ".freemuxlet.clust1.samples.gz"))),
                       header = TRUE, stringsAsFactors = FALSE)

  # singlets -> CLUST<best-guess cluster>; DBL and AMB droplets keep their droplet type
  tmp.df <- tmp.df %>%
    mutate(DROPLET.genotype = case_when(
      DROPLET.TYPE %in% c("DBL", "AMB") ~ DROPLET.TYPE,
      TRUE ~ paste0("CLUST", str_split_fixed(tmp.df$BEST.GUESS, ",", 2)[, 1]))) %>%
    select(c("BARCODE", "DROPLET.TYPE", "DROPLET.genotype"))

  # cluster -> donor; droplets without a donor (DBL, AMB) keep their droplet genotype
  tmp.df <- tmp.df %>%
    left_join(assignTab %>% filter(Batch == pool), by = c("DROPLET.genotype" = "CLUST")) %>%
    mutate(donor = if_else(is.na(donor), DROPLET.genotype, donor))

  print(paste0("======== Pool: ", pool, " ========"))
  print(table(tmp.df$DROPLET.genotype, tmp.df$donor))

  df.list[[pool]] <- tmp.df %>% select(-DROPLET.genotype) %>% rename("orig.ident" = "donor")
}
saveRDS(df.list, OUT_RDS)
