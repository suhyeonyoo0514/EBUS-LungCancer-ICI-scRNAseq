# =============================================================================
# 05. STARTRAC expansion index of T cell subtypes (Figure 4D)
#
# Input : REP_RDS (TCR_BCR_seuratlist_cloneCallby_CTaa_processed.rds, 01_scRepertoire_clonotypes.R; $tcr = NK/T object)
#         SAMPLE_TABLE (one row per sample: orig.ident, Analysis_status, Histology, DCB = DCB / NDB)
# Steps : 1. NK/T cells of Core samples with a paired TCR clonotype (5'; cloneSize2 not "not.detected"), NK_CD16, NK_NCAM1,
#            AMB, MT_high and Unassigned excluded; samples with > 50 such cells
#            -> StartracDiversity (scRepertoire; cloneCall "aa", clusters = imm_anno_lv2, type = NSCLC / SCLC, per sample)
#            -> expansion index (expa) per sample x subtype; Group = NSCLC_DCB / NSCLC_NDB / SCLC
#         2. Figure 4D: CD8 compartment (incl. T_ISG15 and Tprof_MKI67) and CD4 compartment, box + points per group
#            (no statistical test drawn; panel titles with the wording of the final figure)
# Output: STARTRACexp_Total.txt, Fig4_STARTRAC_expa_CD4CD8.png / .pdf, STARTRAC_expa_CD4CD8_summary.csv (median per group)
# Tools : scRepertoire 2.2.1 (StartracDiversity), Seurat 5.2.1, dplyr, tibble, ggplot2, patchwork
# =============================================================================
suppressMessages({ library(scRepertoire); library(Seurat); library(dplyr); library(tibble); library(ggplot2); library(patchwork) })
source("../00_common/color.R")

REP_RDS      <- "TCR_BCR_seuratlist_cloneCallby_CTaa_processed.rds"
SAMPLE_TABLE <- "sample_table.csv"
SRC          <- "STARTRACexp_Total.txt"

## =============================================================================================
## 1. STARTRAC expansion index
## =============================================================================================
sr.list <- readRDS(REP_RDS)
combined.sr <- sr.list$tcr; rm(sr.list); gc()
cl <- read.csv(SAMPLE_TABLE, stringsAsFactors = FALSE)
for (v in c("Analysis_status", "Histology", "DCB")) combined.sr[[v]] <- cl[[v]][match(combined.sr$orig.ident, cl$orig.ident)]

Index <- combined.sr@meta.data %>% filter(Analysis_status == "Core", !(imm_anno_lv2 %in% c("NK_CD16", "NK_NCAM1", "AMB", "MT_high", "Unassigned")), cloneSize2 != "not.detected") %>% pull(Index)
combined.sr <- subset(combined.sr, cells = Index)
combined.sr$imm_anno_lv2 <- as.character(combined.sr$imm_anno_lv2)

filtered_s <- combined.sr@meta.data %>% summarise(.by = orig.ident, n =n()) %>% deframe()
filtered_s <- names(filtered_s[filtered_s > 50])

combined.sr <- subset(combined.sr, orig.ident %in% filtered_s)
combined.sr$orig.ident <- as.character(combined.sr$orig.ident)

combined.sr$new.Histology <- ifelse(combined.sr$Histology == "SCLC", "SCLC", "NSCLC")

combined.sr$imm_anno_lv2 <- factor(combined.sr$imm_anno_lv2, unique(combined.sr$imm_anno_lv2))
Idents(combined.sr) <- "imm_anno_lv2"
df <- StartracDiversity(combined.sr, group.by = "orig.ident", type = "new.Histology", cloneCall = "aa", exportTable = TRUE)
df <- df %>% select(group, majorCluster, expa)
rownames(df) <- NULL
df <- df %>% filter(!is.na(expa))
df$expa <- as.numeric(df$expa)

meta <- combined.sr@meta.data %>% group_by(orig.ident, DCB, Histology) %>% summarise(.groups = "drop")
df <- df %>% left_join(meta, by = c("group" = "orig.ident"))
df$DCB <- factor(df$DCB, c("DCB", "NDB"))
df$majorCluster <- factor(df$majorCluster, c("CD8+T_CXCL13","T_ISG15", "CD8+Tem_GZMK", "CD8+Trm_ZNF683", "CD8+MAIT_SLC4A10", "CD8+Temra_GZMH", "CD8+Tn_LEF1",
                                             "CD4+Treg_FOXP3", "CD4+Tfh_PDCD1", "CD4+T_ISG15", "CD4+Tm_IL7R",
                                             "CD4+Tn_TCF7", "Tprof_MKI67"))

df <- df %>%
  mutate(
    Group = case_when(
      Histology == "SCLC" ~ "SCLC",
      Histology != "SCLC" & DCB == "DCB" ~ "NSCLC_DCB",
      Histology != "SCLC" & DCB == "NDB" ~ "NSCLC_NDB",
      TRUE ~ NA_character_
    ),
    Group = factor(Group, levels = c("NSCLC_DCB", "NSCLC_NDB", "SCLC"))
  )
write.table(df, SRC, sep = "\t", quote = FALSE)

## =============================================================================================
## 2. Figure 4D: CD8 and CD4 compartments
## =============================================================================================
k <- 1.0

# compartments: T_ISG15 and Tprof_MKI67 with CD8
CD8 <- c("CD8+T_CXCL13", "CD8+Tem_GZMK", "CD8+Trm_ZNF683", "CD8+Temra_GZMH",
         "CD8+MAIT_SLC4A10", "CD8+Tn_LEF1", "T_ISG15", "Tprof_MKI67")
CD4 <- c("CD4+Treg_FOXP3", "CD4+Tfh_PDCD1", "CD4+Tm_IL7R", "CD4+Tn_TCF7")
GRP_COL <- STARTRAC_GROUP_COL
GRP_LV  <- c("NSCLC_DCB", "NSCLC_NDB", "SCLC")

d <- read.table(SRC, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
d$compart <- ifelse(d$majorCluster %in% CD8, "CD8", ifelse(d$majorCluster %in% CD4, "CD4", NA))
miss <- unique(d$majorCluster[is.na(d$compart)])
if (length(miss)) message("subtype without a compartment: ", paste(miss, collapse = ", "))
d <- d[!is.na(d$compart), ]
d$Group <- factor(d$Group, levels = GRP_LV)
print(table(d$compart, d$Group))

panel <- function(lv, ttl) {
  s <- d[d$majorCluster %in% lv, ]
  s$majorCluster <- factor(s$majorCluster, levels = lv)        # x = subtype (left -> right)
  ggplot(s, aes(majorCluster, expa, fill = Group)) +
    geom_boxplot(width = 0.7, outlier.shape = NA, alpha = 0.5,
                 position = position_dodge(width = 0.8),
                 colour = "black", linewidth = 0.35) +
    geom_point(aes(colour = Group), size = 0.9, alpha = 0.75,
               position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8)) +
    scale_fill_manual(values = GRP_COL, name = NULL, drop = FALSE) +
    scale_colour_manual(values = GRP_COL, name = NULL, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
    labs(x = NULL, y = NULL, title = ttl) +        # final figure: no y-axis title; "STARTRAC expansion" in the panel title
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(size = 7.5, colour = "black",
                                     angle = 45, hjust = 1, vjust = 1),
          axis.text.y = element_text(size = 7.5, colour = "black"),
          axis.title.y = element_text(size = 8.5, face = "bold"),
          plot.title = element_text(face = "bold", size = 9.5, hjust = 0,
                                    margin = margin(b = 2)),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.grid.major.y = element_line(linewidth = 0.25, colour = "grey90"),
          panel.border = element_rect(linewidth = 0.4, colour = "grey30", fill = NA),
          legend.text = element_text(size = 7.5),
          legend.key.size = unit(0.35, "cm"),
          plot.margin = margin(3, 4, 2, 3))
}

p8 <- panel(CD8, "STARTRAC expansion – CD8 compartment")
p4 <- panel(CD4, "STARTRAC expansion – CD4 compartment")

# compartments side by side; panel widths proportional to the number of subtypes (8 : 4)
p <- p8 | p4
p <- p + plot_layout(widths = c(length(CD8), length(CD4)), guides = "collect") &
     theme(legend.position = "right")

W <- 8.6 * k; H <- 3.4 * k
ggsave("Fig4_STARTRAC_expa_CD4CD8.png", p, width = W, height = H, dpi = 600, bg = "white")
ggsave("Fig4_STARTRAC_expa_CD4CD8.pdf", p, width = W, height = H, bg = "white")

# median per group (reference)
sm <- d %>% group_by(compart, majorCluster, Group) %>%
      summarise(n = n(), median_expa = median(expa), .groups = "drop")
write.csv(sm, "STARTRAC_expa_CD4CD8_summary.csv", row.names = FALSE)
