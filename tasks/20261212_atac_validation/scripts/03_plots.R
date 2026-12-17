# Plots of 02_compare.py results.
# Output: results/plots/01_r_heatmap.{png,pdf}, 02_marker_auroc.png, 03_per_dataset.png, 04_partial_r.png
suppressPackageStartupMessages({
  library(tidyverse)
})
source("src/io.R")
td <- task_dir()
tab <- file.path(td, "results", "tables")
out <- file.path(td, "results", "plots")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

read_r <- function(k) {
  read_csv(file.path(tab, str_glue("r_{k}_meas.csv")), show_col_types = FALSE) |>
    rename(row = 1) |>
    pivot_longer(-row, names_to = "meas", values_to = "r") |>
    mutate(source = k)
}
r <- bind_rows(read_r("pred"), read_r("recon"))

# class order: hierarchical clustering of the pred x meas matrix
m <- r |> filter(source == "pred") |> select(-source) |> pivot_wider(names_from = meas, values_from = r) |> column_to_rownames("row") |> as.matrix()
ord <- rownames(m)[hclust(as.dist(1 - (m + t(m)) / 2), method = "average")$order]

lab_src <- c(pred = "Predicted (snRNA-only cells)", recon = "Reconstructed (cells with measured ATAC)")
p1 <- r |>
  mutate(row = factor(row, rev(ord)), meas = factor(meas, ord), source = lab_src[source]) |>
  ggplot(aes(meas, row, fill = r)) +
  geom_tile() +
  geom_tile(data = \(d) filter(d, as.character(row) == as.character(meas)), colour = "black", fill = NA, linewidth = 0.4) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, name = "Pearson r") +
  facet_wrap(~source) +
  labs(x = "Measured ATAC class", y = "MIDAS ATAC class") +
  theme_minimal(base_size = 9) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1), panel.grid = element_blank())
ggsave(file.path(out, "01_r_heatmap.png"), p1, width = 13, height = 6.5, dpi = 200, bg = "white")
ggsave(file.path(out, "01_r_heatmap.pdf"), p1, width = 13, height = 6.5)

s <- read_csv(file.path(tab, "class_summary.csv"), show_col_types = FALSE) |> mutate(class = factor(class, rev(ord)))

p2 <- s |>
  select(class, `Predicted ATAC` = auroc_pred_genepeaks, `RNA of closest gene` = auroc_rna_genepeaks,
         `Reconstructed ATAC` = auroc_recon) |>
  pivot_longer(-class, names_to = "score", values_to = "auroc") |>
  ggplot(aes(auroc, class, colour = score)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey50") +
  geom_point(size = 2) +
  scale_colour_manual(values = c(`Predicted ATAC` = "#B2182B", `RNA of closest gene` = "#4D4D4D", `Reconstructed ATAC` = "#2166AC")) +
  labs(x = "AUROC for measured class-specific peaks", y = NULL, colour = NULL) +
  theme_minimal(base_size = 9) + theme(legend.position = "top")
ggsave(file.path(out, "02_marker_auroc.png"), p2, width = 6, height = 6.5, dpi = 200, bg = "white")

kind_lab <- c(pred = "Predicted (snRNA-only dataset)", meas_loo = "Measured (vs other ATAC datasets)")
d <- read_csv(file.path(tab, "per_dataset.csv"), show_col_types = FALSE) |>
  mutate(kind = factor(kind_lab[kind], kind_lab),
         margin = r_same - r_best_other,
         DATASET = fct_reorder(DATASET, r_same, .fun = median))
p3 <- d |>
  ggplot(aes(r_same, DATASET)) +
  geom_boxplot(aes(fill = kind), outlier.shape = NA, alpha = 0.3, colour = "grey40") +
  geom_point(aes(colour = matched), size = 1.3, alpha = 0.8, position = position_jitter(height = 0.15, seed = 1)) +
  scale_fill_manual(values = c("#B2182B", "#2166AC") |> set_names(kind_lab), name = NULL) +
  scale_colour_manual(values = c(`TRUE` = "grey20", `FALSE` = "#E08214"), name = "Own class best") +
  labs(x = "r with the same measured class (centred within dataset)", y = NULL) +
  theme_minimal(base_size = 9) + theme(legend.position = "top", legend.box = "vertical")
ggsave(file.path(out, "03_per_dataset.png"), p3, width = 7, height = 7, dpi = 200, bg = "white")

p4 <- s |>
  select(class, `Predicted vs measured` = r_pred_meas_genepeaks, `RNA vs measured` = r_rna_meas,
         `Predicted vs measured, given RNA` = partial_r_pred_meas_given_rna) |>
  pivot_longer(-class, names_to = "what", values_to = "r") |>
  ggplot(aes(r, class, colour = what)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_point(size = 2) +
  scale_colour_manual(values = c(`Predicted vs measured` = "#B2182B", `RNA vs measured` = "#4D4D4D",
                                 `Predicted vs measured, given RNA` = "#E08214")) +
  labs(x = "Pearson r over peaks (centred class profiles)", y = NULL, colour = NULL) +
  theme_minimal(base_size = 9) + theme(legend.position = "top")
ggsave(file.path(out, "04_partial_r.png"), p4, width = 6.5, height = 6.5, dpi = 200, bg = "white")
cat("plots written to", out, "\n")
