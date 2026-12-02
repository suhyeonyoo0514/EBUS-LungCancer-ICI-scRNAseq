# =============================================================================
# 05-4. Myeloid - T/NK ligand-receptor interactions (Figure S6F-G)
#
# Input : BINOM_CSV (Cohort_binomial_LR.csv, 05_cellphonedb_3_binomial_recurrence.py),
#         PS_DIR (per-sample CellPhoneDB outputs and _manifest.tsv, 05_cellphonedb_2_run_persample.py)
# Steps : interaction families: co-inhibitory, co-stimulatory (fixed lists) and cytokine / chemokine (ligand name pattern)
#         S6F: APC <-> T/NK pairs with binomial padj < 0.05 and expressing fraction >= 25% for ligand and receptor
#              -> number of significant interactions sent (outgoing) and received (incoming) per cell type
#         S6G: monocytes / macrophages / DCs -> CD8+T_CXCL13 and Treg, padj < 0.05, expressing fraction >= 10%
#              -> every sender-receiver combination of the selected interactions; colour = mean CellPhoneDB mean in DCB minus NDB
#                 samples, size = number of samples with a significant interaction
# Output: LR_role_scatter.csv, FigS6F_LR_role_scatter.png / .pdf, LR_targeted_values.csv, FigS6G_LR_targeted_dotplot.png / .pdf
# Tools : dplyr, tidyr, ggplot2, ggrepel
# =============================================================================
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
source("../00_common/color.R")

BINOM_CSV <- "Cohort_binomial_LR.csv"
PS_DIR    <- "cpdb_persample_NSCLC"

COINHIB <- c("CD274_PDCD1", "PDCD1LG2_PDCD1", "CD80_CTLA4", "CD86_CTLA4", "LGALS9_HAVCR2",
             "FGL1_LAG3", "NECTIN2_TIGIT", "NECTIN3_TIGIT", "PVR_TIGIT", "PVR_CD96", "HLA-E_KLRC1")
COSTIM  <- c("CD80_CD28", "CD86_CD28", "ICOSLG_ICOS", "CD70_CD27", "TNFSF9_TNFRSF9", "TNFSF4_TNFRSF4",
             "TNFSF18_TNFRSF18", "PVR_CD226", "CD58_CD2", "CD48_CD244", "TNFSF14_TNFRSF14")
cc_rx <- "^(CCL|CXCL|CX3CL|XCL|PPBP|PF4|IL[0-9]|IFNG|IFNB|IFNA|TNF$|LTA|LTB|TGFB|CSF[0-9]|OSM|LIF|FASLG)"
d0 <- read.csv(BINOM_CSV, check.names = FALSE)

## ---- 1. Figure S6F: signaling role of each cell type --------------------------------------------------
COSTIM_S6F <- c(COSTIM, "CD40LG_CD40", "CD40_CD40LG")
COMP_COL <- c(APC = "#E6934A", T = "#3182BD", NK = "#3E8E8C")
APC <- c("monocyte", "Macro", "RTM", "DC", "Bm", "Bn", "Plasma", "GC")
TNK <- c("CD4+Tm", "CD8+T_CXCL13", "CD8+Tem/Trm", "CD8+Temra", "Tn", "Treg", "NK_CD16", "NK_NCAM1")
comp_of <- function(x) ifelse(x %in% APC, "APC", ifelse(grepl("^NK_", x), "NK", "T"))
d <- d0
d$family <- ifelse(d$interacting_pair %in% COINHIB, "co-inhibitory",
            ifelse(d$interacting_pair %in% COSTIM_S6F, "co-stimulatory",
            ifelse(grepl(cc_rx, d$ligand), "cyto/chemo", NA)))
cross <- (d$sender %in% APC & d$receiver %in% TNK) | (d$sender %in% TNK & d$receiver %in% APC)
v <- d %>% filter(cross, !is.na(family), padj < 0.05, pct_L >= 0.25, pct_R >= 0.25)
role <- full_join(v %>% count(sender, name = "outgoing") %>% rename(ct = sender),
                  v %>% count(receiver, name = "incoming") %>% rename(ct = receiver), by = "ct") %>%
  mutate(outgoing = coalesce(outgoing, 0), incoming = coalesce(incoming, 0),
         total = outgoing + incoming, compartment = comp_of(ct)) %>%
  filter(total > 0) %>% arrange(desc(total))
role$compartment <- factor(role$compartment, levels = c("APC", "T", "NK"))
write.csv(role, "LR_role_scatter.csv", row.names = FALSE)
lim <- max(role$outgoing, role$incoming) * 1.10
set.seed(1)
p <- ggplot(role, aes(outgoing, incoming)) +
  geom_abline(slope = 1, intercept = 0, linetype = "22", color = "grey75", linewidth = 0.4) +
  geom_point(aes(size = total, fill = compartment), shape = 21, color = "grey25", stroke = 0.5, alpha = 0.9) +
  geom_text_repel(aes(label = ct), size = 3.9, color = "black", bg.color = "white", bg.r = 0.14,
                  box.padding = 0.55, point.padding = 0.35, force = 6, min.segment.length = 0.2, segment.color = "grey55",
                  segment.size = 0.3, max.overlaps = Inf, seed = 1) +
  scale_fill_manual(values = COMP_COL, name = "Compartment") +
  scale_size_continuous(range = c(2.6, 10), name = "Total L–R\n(out + in)") +
  coord_fixed(xlim = c(0, lim), ylim = c(0, lim)) +
  labs(x = "Outgoing  (# significant L–R sent)", y = "Incoming  (# significant L–R received)") +   # no title (final figure)
  guides(fill = guide_legend(override.aes = list(size = 5))) +
  theme_classic(base_size = 15) +
  theme(axis.text = element_text(color = "black", size = 13), axis.title = element_text(color = "black", size = 14.5),
        axis.line = element_line(color = "grey25", linewidth = 0.5), axis.ticks = element_line(color = "grey25", linewidth = 0.5),
        plot.title = element_text(face = "bold", size = 16, hjust = 0, margin = margin(b = 8)),
        legend.title = element_text(face = "bold", size = 12.5), legend.text = element_text(size = 11.5),
        legend.key.size = unit(0.5, "cm"), plot.margin = margin(4, 8, 4, 4))
ggsave("FigS6F_LR_role_scatter.png", p, width = 6.3, height = 5.7, dpi = 600, bg = "white", device = ragg::agg_png)
ggsave("FigS6F_LR_role_scatter.pdf", p, width = 6.3, height = 5.7, bg = "white", device = cairo_pdf)

## ---- 2. Figure S6G: myeloid -> CD8+T_CXCL13 / Treg -----------------------------------------------------
SEND <- c("monocyte", "Macro", "DC")
RECV <- c("CD8+T_CXCL13", "Treg")
cps  <- as.vector(outer(SEND, RECV, paste, sep = "|"))
coh <- d0
coh$family <- ifelse(coh$interacting_pair %in% COINHIB, "co-inhibitory",
              ifelse(coh$interacting_pair %in% COSTIM, "co-stimulatory",
              ifelse(grepl(cc_rx, coh$ligand), "cytokine/chemokine", NA)))
sel <- coh %>% filter(sender %in% SEND, receiver %in% RECV, !is.na(family), padj < 0.05, pct_L >= 0.10, pct_R >= 0.10)
keep_lr <- unique(sel$interacting_pair)
fam_lut <- sel %>% distinct(interacting_pair, family)

## per-sample means -> DCB - NDB difference; number of samples with a significant interaction
man <- read.delim(file.path(PS_DIR, "_manifest.tsv"), stringsAsFactors = FALSE)
man <- man[man$status %in% c("ok", "ok_cached"), ]
rd <- function(s, kind) {
  f <- file.path(PS_DIR, sprintf("statistical_analysis_%s_%s.txt", kind, s))
  if (!file.exists(f)) return(NULL)
  x <- read.delim(f, check.names = FALSE, stringsAsFactors = FALSE)
  keep <- intersect(cps, colnames(x)); if (!length(keep)) return(NULL)
  x %>% filter(interacting_pair %in% keep_lr) %>% select(interacting_pair, all_of(keep)) %>%
    pivot_longer(-interacting_pair, names_to = "cp", values_to = "val") %>% mutate(sample = s)
}
mn <- bind_rows(lapply(man$sample, rd, "means"))
sg <- bind_rows(lapply(man$sample, rd, "significant_means"))
mn$DCB <- man$DCB[match(mn$sample, man$sample)]
nsig <- sg %>% group_by(interacting_pair, cp) %>% summarise(n_sig = sum(!is.na(val)), .groups = "drop")
mn <- mn %>% filter(!is.na(val))
d <- mn %>% group_by(interacting_pair, cp) %>%
  summarise(mean_DCB = mean(val[DCB == "DCB"]), mean_NDB = mean(val[DCB == "NDB"]), delta = mean_DCB - mean_NDB, .groups = "drop") %>%
  left_join(nsig, by = c("interacting_pair", "cp")) %>% left_join(fam_lut, by = "interacting_pair") %>%
  mutate(n_sig = ifelse(is.na(n_sig), 0L, n_sig), sender = sub("[|].*", "", cp), receiver = sub(".*[|]", "", cp))
d <- d %>% complete(interacting_pair, cp, fill = list(n_sig = 0L)) %>%                 # all 6 sender-receiver combinations
  mutate(sender = sub("[|].*", "", cp), receiver = sub(".*[|]", "", cp)) %>%
  left_join(fam_lut, by = "interacting_pair", suffix = c("", ".y")) %>% mutate(family = coalesce(family, family.y)) %>% select(-family.y)
## binomial padj (CellPhoneDB records both orientations; matched as myeloid -> target)
binom_lut <- coh %>%
  mutate(match_key = paste(interacting_pair, ifelse(sender %in% SEND, sender, receiver), ifelse(sender %in% SEND, receiver, sender), sep = "@@")) %>%
  select(match_key, binom_padj = padj) %>% distinct(match_key, .keep_all = TRUE)
d <- d %>% mutate(match_key = paste(interacting_pair, sender, receiver, sep = "@@")) %>%
  left_join(binom_lut, by = "match_key") %>% select(-match_key)
d$binom_sig <- !is.na(d$binom_padj) & d$binom_padj < 0.05

SLAB <- c(monocyte = "Mono", Macro = "Mac", DC = "DC")
d <- d %>% mutate(sender = factor(unname(SLAB[as.character(sender)]), levels = c("Mono", "Mac", "DC")),
                  receiver = factor(receiver, levels = RECV),
                  family = factor(family, levels = c("co-inhibitory", "co-stimulatory", "cytokine/chemokine")))
fr <- c(`co-inhibitory` = 1, `co-stimulatory` = 2, `cytokine/chemokine` = 3)
o <- d %>% group_by(family, interacting_pair) %>% summarise(mx = max(n_sig), .groups = "drop") %>%
  mutate(f = fr[as.character(family)]) %>% arrange(f, mx) %>% mutate(lab = gsub("_", " - ", interacting_pair))
d$lr_lab <- factor(gsub("_", " - ", d$interacting_pair), levels = unique(o$lab))
write.csv(d, "LR_targeted_values.csv", row.names = FALSE)
lim <- max(abs(d$delta), na.rm = TRUE)
p <- ggplot(d, aes(lr_lab, sender)) +
  geom_point(data = subset(d, n_sig == 0), shape = 4, size = 1.2, color = "grey78") +
  geom_point(data = subset(d, n_sig > 0), aes(size = n_sig, fill = delta, color = binom_sig, stroke = ifelse(binom_sig, 0.9, 0.25)), shape = 21) +
  scale_y_discrete(limits = rev(c("Mono", "Mac", "DC"))) +
  facet_grid(receiver ~ family, scales = "free_x", space = "free_x") +
  scale_size_continuous(range = c(1.8, 9.0), limits = c(0, 22), breaks = c(3, 6, 11, 17, 22), name = "# detected\nsamples (of 22)") +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-lim, lim), name = "difference\n(DCB - NDB)") +
  scale_color_manual(values = c(`TRUE` = "black", `FALSE` = "grey60"), labels = c(`TRUE` = "padj < 0.05", `FALSE` = "ns"), name = "Binomial\nrecurrence") +
  labs(x = NULL, y = "sender (myeloid)") +
  guides(fill = guide_colorbar(barwidth = unit(0.32, "cm"), barheight = unit(2.0, "cm"), order = 1),
         size = guide_legend(override.aes = list(fill = "grey55", color = "grey35"), order = 2),
         color = guide_legend(override.aes = list(size = 4, fill = "grey85"), order = 3)) +
  theme_bw(base_size = 14) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(color = "grey93", linewidth = .25),
        panel.border = element_rect(color = "grey80", fill = NA, linewidth = .5), panel.spacing = unit(4, "pt"),
        strip.background = element_blank(), strip.text.x = element_text(face = "bold", size = 13),
        strip.text.y = element_text(face = "bold", size = 11, angle = -90),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10.5, face = "italic", color = "black"),
        axis.text.y = element_text(size = 12.5, color = "black"), axis.title.y = element_text(size = 13, margin = margin(r = 4)),
        legend.title = element_text(size = 12, face = "bold"), legend.text = element_text(size = 11), plot.margin = margin(4, 4, 4, 4))
ggsave("FigS6G_LR_targeted_dotplot.png", p, width = 14.0, height = 5.2, dpi = 600, bg = "white")
ggsave("FigS6G_LR_targeted_dotplot.pdf", p, width = 14.0, height = 5.2, bg = "white")
