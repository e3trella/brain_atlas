# BH over all GWAS x class tests of the main model, and plots.
# Output: results/tables/enrichment_summary.csv, results/plots/01_h2_screen.png, 02_tau_heatmap.png, 03_enrichment.png
source("src/io.R")
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

cfg <- read_config()
res <- file.path(task_dir(), "results")
dir.create(file.path(res, "plots"), showWarnings = FALSE)

h2 <- read_csv(file.path(res, "tables/h2_screen.csv"), show_col_types = FALSE)
en <- read_csv(file.path(res, "tables/enrichment.csv"), show_col_types = FALSE)
main <- en |>
  filter(model == "main") |>
  select(id, disease, class, tau, tau_se, tau_z, tau_p) |>
  mutate(fdr = p.adjust(tau_p, "BH"))
ld <- en |>
  filter(model == "ld") |>
  select(id, class, prop_snps, prop_h2, prop_h2_se, enrichment, enrichment_se, enrichment_p)
out <- inner_join(main, ld, by = c("id", "class")) |> arrange(tau_p)
write_csv(out, file.path(res, "tables/enrichment_summary.csv"))
out |>
  filter(fdr < 0.1) |>
  select(id, class, tau_z, tau_p, fdr, enrichment, enrichment_se) |>
  print(n = Inf, width = Inf)

# classes ordered by similarity of their top peak sets
jac <- as.matrix(read.csv(file.path(res, "tables/topset_jaccard.csv"), row.names = 1, check.names = FALSE))
cls_order <- rownames(jac)[hclust(as.dist(1 - jac), method = "average")$order]
out <- out |> mutate(class = factor(class, levels = cls_order))
n_id <- n_distinct(out$id)

p1 <- h2 |>
  mutate(id = reorder(id, h2_z)) |>
  ggplot(aes(h2_z, id, fill = pass)) +
  geom_col() +
  geom_vline(xintercept = cfg$h2_z_min, linetype = "dashed") +
  scale_fill_manual(values = c(`TRUE` = "grey30", `FALSE` = "grey75")) +
  labs(x = "total h2 z-score (baseline v1.2)", y = NULL, fill = "used") +
  theme_bw()
ggsave(file.path(res, "plots/01_h2_screen.png"), p1, width = 6, height = 0.25 * nrow(h2) + 1.5, dpi = 150)

p2 <- ggplot(out, aes(class, id, fill = -log10(tau_p))) +
  geom_tile(colour = "white") +
  geom_text(aes(label = if_else(fdr < 0.05, "*", "")), vjust = 0.75) +
  scale_fill_gradient(low = "white", high = "firebrick") +
  labs(x = NULL, y = NULL, fill = "-log10 P(tau)", caption = "* BH FDR < 0.05 over all tests") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 60, hjust = 1))
ggsave(file.path(res, "plots/02_tau_heatmap.png"), p2, width = 10, height = 0.3 * n_id + 3, dpi = 150)

p3 <- ggplot(out, aes(enrichment, class, colour = fdr < 0.05)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_pointrange(aes(xmin = enrichment - 1.96 * enrichment_se, xmax = enrichment + 1.96 * enrichment_se), size = 0.2) +
  scale_colour_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey40")) +
  facet_wrap(~id, scales = "free_x") +
  labs(x = "h2 enrichment (baselineLD v2.2), 95% CI", y = NULL, colour = "FDR < 0.05 (tau)") +
  theme_bw()
ggsave(file.path(res, "plots/03_enrichment.png"), p3,
       width = 4 * min(3, n_id) + 2, height = 6 * ceiling(n_id / 3), dpi = 150)
