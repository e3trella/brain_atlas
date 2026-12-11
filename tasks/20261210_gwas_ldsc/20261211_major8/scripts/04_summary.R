# BH within each GWAS over the 8 cell types (main model tau P), tables and plots.
# Output: results/tables/enrichment_summary.csv, results/plots/01_tau_heatmap.png, results/plots/02_enrichment.png,
# results/plots/03_dotplot.{png,pdf}
source("src/io.R")
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

cfg <- read_config()
res <- file.path(task_dir(), "results")
dir.create(file.path(res, "plots"), showWarnings = FALSE)

en <- read_csv(file.path(res, "tables/enrichment.csv"), show_col_types = FALSE)
main <- en |>
  filter(model == "main") |>
  select(id, disease, type, tau, tau_se, tau_z, tau_p) |>
  group_by(id) |>
  mutate(fdr = p.adjust(tau_p, "BH"), n_tests = n()) |>
  ungroup()
ld <- en |>
  filter(model == "ld") |>
  select(id, type, prop_snps, prop_h2, prop_h2_se, enrichment, enrichment_se, enrichment_p)
out <- inner_join(main, ld, by = c("id", "type")) |> arrange(id, tau_p)
write_csv(out, file.path(res, "tables/enrichment_summary.csv"))
out |>
  select(id, type, tau_z, tau_p, fdr, enrichment, enrichment_se) |>
  print(n = Inf, width = Inf)

out <- out |> mutate(type = factor(type, levels = names(cfg$classes)))
n_id <- n_distinct(out$id)

p1 <- ggplot(out, aes(type, id, fill = -log10(tau_p))) +
  geom_tile(colour = "white") +
  geom_text(aes(label = if_else(fdr < cfg$fdr, "*", "")), vjust = 0.75, size = 6) +
  scale_fill_gradient(low = "white", high = "firebrick") +
  labs(x = NULL, y = NULL, fill = "-log10 P(tau)",
       caption = sprintf("* BH FDR < %s within each GWAS (8 types)", cfg$fdr)) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(res, "plots/01_tau_heatmap.png"), p1, width = 7, height = 0.35 * n_id + 2.5, dpi = 150)

p2 <- ggplot(out, aes(enrichment, type, colour = fdr < cfg$fdr)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_pointrange(aes(xmin = enrichment - 1.96 * enrichment_se, xmax = enrichment + 1.96 * enrichment_se), size = 0.3) +
  scale_colour_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey40")) +
  facet_wrap(~id, scales = "free_x", ncol = 4) +
  labs(x = "h2 enrichment (baselineLD v2.2), 95% CI", y = NULL, colour = "FDR < 0.05 (tau)") +
  theme_bw()
ggsave(file.path(res, "plots/02_enrichment.png"), p2, width = 14, height = 2.8 * ceiling(n_id / 4) + 1, dpi = 150)

# Dot plot: one row per GWAS, -log10 P(tau) per type; large points = BH FDR < fdr within the GWAS.
# Dashed line: BH cut-off of the smallest P in a GWAS (fdr / number of types).
lab <- unlist(cfg$gwas_labels)
p3 <- out |>
  mutate(gwas = factor(lab[id], levels = rev(lab)), sig = fdr < cfg$fdr) |>
  arrange(sig, tau_z) |>                                   # significant and larger points drawn last
  ggplot(aes(-log10(tau_p), gwas)) +
  geom_vline(xintercept = -log10(cfg$fdr / length(cfg$classes)), colour = "red", linetype = "dashed", linewidth = 0.8) +
  geom_point(aes(fill = type, size = sig), shape = 21, colour = "white", stroke = 0.5) +
  scale_fill_manual(values = unlist(cfg$type_colours), breaks = names(cfg$classes), name = "Cell type") +
  scale_size_manual(values = c(`FALSE` = 2.5, `TRUE` = 6), guide = "none") +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0.03, 0.08))) +
  labs(x = expression(atop("Enrichment of SNPs in cell type-specific peaks", (-log[10] ~ "(coefficient" ~ italic(P) * ")"))),
       y = NULL,
       caption = sprintf("Large points: BH FDR < %s within each GWAS\nDashed line: %s / %d", cfg$fdr, cfg$fdr,
                         length(cfg$classes))) +
  guides(fill = guide_legend(ncol = 2, title.position = "top", override.aes = list(size = 5))) +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(), legend.position = "bottom", legend.justification = "left",
        legend.location = "plot", plot.caption.position = "plot",
        plot.caption = element_text(hjust = 0, colour = "grey30"))
ggsave(file.path(res, "plots/03_dotplot.png"), p3, width = 7, height = 7.5, dpi = 200)
ggsave(file.path(res, "plots/03_dotplot.pdf"), p3, width = 7, height = 7.5)
