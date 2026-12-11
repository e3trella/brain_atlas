# Run 1 (C3 and C7 in each other's reference, results/run1_mutual_reference/) vs the current run (both left out of
# the reference): marker numbers, log2FC per gene, and GSEA NES of inflammation-related Hallmark sets.
suppressPackageStartupMessages(library(tidyverse))
source("src/io.R")
cfg <- read_config()
out <- file.path(task_dir(), "results")
r1 <- file.path(out, "run1_mutual_reference")

m <- bind_rows(
  run1 = bind_rows(readRDS(file.path(r1, "markers.rds"))),
  run2 = bind_rows(readRDS(file.path(out, "markers.rds"))), .id = "run"
) |> select(run, comparison, gene, avg_log2FC, pct.1, pct.2, p_val_adj, marker)
w <- m |> pivot_wider(id_cols = c(comparison, gene), names_from = run, values_from = c(avg_log2FC, pct.2, marker))

summ <- w |> group_by(comparison) |>
  summarise(markers_run1 = sum(marker_run1, na.rm = TRUE), markers_run2 = sum(marker_run2, na.rm = TRUE),
            in_both = sum(marker_run1 & marker_run2, na.rm = TRUE),
            only_run2 = sum(marker_run2 & !coalesce(marker_run1, FALSE), na.rm = TRUE),
            only_run1 = sum(marker_run1 & !coalesce(marker_run2, FALSE), na.rm = TRUE),
            pearson_logfc = cor(avg_log2FC_run1, avg_log2FC_run2, use = "complete.obs"),
            median_shift_run1_markers = median(avg_log2FC_run2[marker_run1 %in% TRUE] - avg_log2FC_run1[marker_run1 %in% TRUE], na.rm = TRUE))
write_csv(summ, file.path(out, "tables", "compare_runs_markers.csv"))
print(summ)

genes <- w |> filter(gene %in% cfg$inflam_genes) |>
  mutate(shift = avg_log2FC_run2 - avg_log2FC_run1) |>
  select(comparison, gene, avg_log2FC_run1, avg_log2FC_run2, shift, pct.2_run1, pct.2_run2, marker_run1, marker_run2) |>
  arrange(comparison, desc(shift))
write_csv(genes, file.path(out, "tables", "compare_runs_inflam_genes.csv"))
genes |> mutate(across(where(is.numeric), \(x) round(x, 2))) |> print(n = Inf, width = Inf)

# Genes that became markers in run 2 (top by log2FC)
w |> filter(marker_run2, !coalesce(marker_run1, FALSE)) |> group_by(comparison) |>
  slice_max(avg_log2FC_run2, n = 25) |>
  summarise(new_markers = paste0(gene, " ", round(avg_log2FC_run1, 2), "->", round(avg_log2FC_run2, 2), collapse = "; ")) |>
  pwalk(\(comparison, new_markers) cat("\n", comparison, "new markers in run 2:\n", new_markers, "\n"))

if (file.exists(file.path(out, "enrichment.rds"))) {
  e <- bind_rows(run1 = readRDS(file.path(r1, "enrichment.rds")), run2 = readRDS(file.path(out, "enrichment.rds")), .id = "run") |>
    filter(collection == "Hallmark", inflam) |>
    select(run, comparison, term, NES, gsea_padj, ora_padj) |>
    pivot_wider(names_from = run, values_from = c(NES, gsea_padj, ora_padj)) |>
    arrange(comparison, desc(NES_run2))
  write_csv(e, file.path(out, "tables", "compare_runs_hallmark_inflam.csv"))
  e |> mutate(term = str_remove(term, "HALLMARK_"), across(starts_with("NES"), \(x) round(x, 2)),
              across(contains("padj"), \(x) signif(x, 2))) |> print(n = Inf, width = Inf)
}
