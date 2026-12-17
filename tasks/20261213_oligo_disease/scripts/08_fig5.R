# 08_fig5.R: draft Fig5 panels for the oligodendrocyte lineage -> results/figures/.
# a  WNN UMAP of the OPC / COP / Oligo states (Doublet / LowInfo cells left out)
# b  sccomp effects (logit fold change, disease vs Healthy of the same datasets) of the Oligo states; "*" FDR < 0.05,
#    "**" FDR < 0.05 and every leave-one-dataset-out refit has the same sign
# c  per-sample proportions within Oligo of the focus states, Healthy vs disease, in the datasets with both arms
# d  within-sample markers of the focus states in measured counts: median logFC across datasets (colour) and the fraction
#    of datasets with FDR < 0.05 in that direction (size)
# e  motif accessibility (chromVAR, measured ATAC) of the focus states vs the other Oligo cells of the same samples,
#    depth-stratified and centred (07b_chromvar_strat.R): median over samples; "*" FDR < 0.05
source("src/io.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(ggplot2); library(patchwork) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results", "figures"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
focus <- c("Oligo_LRP2", "Oligo_CRYAB", "Oligo_OPALIN")
contrasts <- c("AnyDisease", "AD", "PD", "FTLD", "ALS", "MS", "MDD", "ASD", "Drug")

md <- readRDS(file.path(td, "results", "cell_meta.rds"))
lab <- read_csv(file.path(td, "results", "labels", "cell_labels.csv.gz"), show_col_types = FALSE)
ss <- readxl::read_excel(cfg$sample_sheet, sheet = 1) |> filter(Enrollment == "Y") |> select(batch, DATASET, DISEASE)

# a ----
emb <- md |> select(cell, u1 = wnn.umap_1, u2 = wnn.umap_2) |> inner_join(lab, by = "cell") |>
  filter(ol_level1 %in% c("OPC", "COP", "Oligo")) |> slice_sample(prop = 1)
cen <- emb |> group_by(ol_level2) |> summarise(u1 = median(u1), u2 = median(u2))
pa <- ggplot(emb, aes(u1, u2, colour = ol_level2)) + geom_point(size = .02, alpha = .3) +
  geom_text(data = cen, aes(label = ol_level2), colour = "black", size = 2.6) +
  coord_fixed() + theme_void() + theme(legend.position = "none") + ggtitle("a  Oligodendrocyte-lineage states")

# b ----
res <- read_csv(file.path(td, "results", "sccomp", "sccomp_results.csv"), show_col_types = FALSE)
lodo <- read_csv(file.path(td, "results", "sccomp", "sccomp_lodo.csv"), show_col_types = FALSE)
rob <- lodo |> left_join(res |> select(class, contrast, cell_group, full = c_effect), by = c("class", "contrast", "cell_group")) |>
  group_by(class, contrast, cell_group) |> summarise(robust = all(sign(c_effect) == sign(first(full))), .groups = "drop")
hb <- res |> filter(class == "Oligo", contrast %in% contrasts, !cell_group %in% c("Oligo_HSP", "Oligo_IFN")) |>
  left_join(rob, by = c("class", "contrast", "cell_group")) |>
  mutate(mark = case_when(c_FDR < 0.05 & coalesce(robust, FALSE) ~ "**", c_FDR < 0.05 ~ "*", TRUE ~ ""),
         contrast = factor(contrast, contrasts))
ord <- hb |> filter(contrast == "AnyDisease") |> arrange(c_effect) |> pull(cell_group)
pb <- ggplot(hb, aes(contrast, factor(cell_group, ord), fill = c_effect)) + geom_tile(colour = "white") +
  geom_text(aes(label = mark), size = 3) +
  scale_fill_gradient2(low = "#2166ac", high = "#b2182b", mid = "white", limits = c(-1.8, 1.8), oob = scales::squish,
                       name = "logit FC") +
  labs(x = NULL, y = NULL, title = "b  Disease vs Healthy (sccomp)") + theme_minimal(9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())

# c ----
used <- read_csv(file.path(td, "results", "sccomp", "counts_used.csv"), show_col_types = FALSE) |>
  filter(class == "Oligo", contrast != "AnyDisease", contrast %in% c("AD", "PD", "FTLD")) |>
  group_by(contrast, batch) |> mutate(p = abundance / sum(abundance)) |> ungroup() |>
  filter(cell_group %in% focus) |>
  mutate(arm = factor(ifelse(DISEASE == "Healthy", "Healthy", "Disease"), c("Healthy", "Disease")),
         cell_group = factor(cell_group, focus),
         panel = paste(contrast, DATASET, sep = "\n")) |>
  group_by(panel) |> filter(min(table(arm[cell_group == focus[1]])) >= 3) |> ungroup()   # >= 3 samples per arm
pc <- ggplot(used, aes(arm, p, colour = arm)) + geom_boxplot(outlier.shape = NA, width = .6) +
  geom_jitter(width = .15, size = .5) + facet_grid(cell_group ~ panel, scales = "free_y") +
  scale_colour_manual(values = c(Healthy = "grey45", Disease = "#b2182b")) +
  labs(x = NULL, y = "proportion of Oligo", title = "c  Per-sample proportions") + theme_bw(8) +
  theme(legend.position = "none", strip.text.x = element_text(size = 6))

# d ----
genes <- list(Oligo_LRP2 = c("LRP2", "LUCAT1", "TOX3", "CPXM2", "SORL1", "ABCA6"),
              Oligo_CRYAB = c("CRYAB", "QDPR", "CD9", "LAMP2", "SLC38A2", "NFKBIA", "B2M", "DDIT4"),
              Oligo_OPALIN = c("OPALIN", "NRXN3", "SVEP1", "NLGN1"))
meta <- read_csv(file.path(td, "results", "measured", "stateDE_measured_meta.csv.gz"), show_col_types = FALSE) |>
  filter(focus %in% names(genes), gene %in% unlist(genes)) |>
  mutate(frac = ifelse(med_logFC > 0, n_up, n_down) / n_ds,
         gene = factor(gene, rev(unique(unlist(genes)))), focus = factor(focus, names(genes)))
pd <- ggplot(meta, aes(focus, gene, colour = med_logFC, size = frac)) + geom_point() +
  scale_colour_gradient2(low = "#2166ac", high = "#b2182b", mid = "grey90", limits = c(-2, 2), oob = scales::squish,
                         name = "median logFC") +
  scale_size(range = c(.5, 5), limits = c(0, 1), name = "datasets FDR<0.05") +
  labs(x = NULL, y = NULL, title = "d  Within-sample markers, measured counts") + theme_minimal(9) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

# e ----
motifs <- c("MA0501.1_MAF::NFE2", "MA0150.2_Nfe2l2", "MA0442.2_SOX10", "MA0103.3_ZEB1", "MA0678.1_OLIG2",
            "MA0817.1_BHLHE23", "MA1419.1_IRF4", "MA0051.1_IRF2", "MA0517.1_STAT1::STAT2", "MA1126.1_FOS::JUN",
            "MA1140.2_JUNB", "MA1643.1_NFIB", "MA0113.3_NR3C1")
cvr <- read_csv(file.path(td, "results", "chromvar", "motif_state_diff_depth_strat.csv"), show_col_types = FALSE) |>
  filter(motif %in% motifs) |>
  mutate(tf = factor(tf, rev(unique(tf[match(motifs, motif)]))), focus = factor(focus, .env$focus),
         mark = ifelse(fdr_centred < 0.05, "*", ""))
pe <- ggplot(cvr, aes(focus, tf, fill = centred)) + geom_tile(colour = "white") + geom_text(aes(label = mark), size = 3) +
  scale_fill_gradient2(low = "#2166ac", high = "#b2182b", mid = "white", limits = c(-.3, .3), oob = scales::squish,
                       name = "motif dev.\n(centred)") +
  labs(x = NULL, y = NULL, title = "e  Motif accessibility, measured ATAC") + theme_minimal(9) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank())
ggsave(file.path(out, "fig5_oligo_e_chromvar.png"), pe, width = 4.2, height = 4.5, dpi = 200, bg = "white")

ggsave(file.path(out, "fig5_oligo_a_umap.png"), pa, width = 7, height = 6, dpi = 200, bg = "white")
ggsave(file.path(out, "fig5_oligo_bcd.pdf"), (pb | pd) / pc + plot_layout(heights = c(1, 1.3)), width = 13, height = 11)
ggsave(file.path(out, "fig5_oligo_bcd.png"), (pb | pd) / pc + plot_layout(heights = c(1, 1.3)), width = 13, height = 11, dpi = 150)
