# 03_plots.R <Tel|Mid>: plots of the iteration in results/iter/<region>/ -> results/iter/<region>/plots/
suppressPackageStartupMessages(library(tidyverse))
source("src/io.R")
cfg <- read_config()
region <- commandArgs(TRUE)[1]
dir_in <- file.path(task_dir(), "results", "iter", region)
dir_out <- file.path(dir_in, "plots")
dir.create(dir_out, showWarnings = FALSE)
theme_set(theme_bw(base_size = 11))
save <- function(p, f, w, h) ggsave(file.path(dir_out, f), p, width = w, height = h, dpi = 150)

it <- read_csv(file.path(dir_in, "iter_summary.csv"), show_col_types = FALSE)
final_iter <- it$final_iter[1]
sub <- sprintf("%s: status %s, final iteration %d", region, it$status[1], final_iter)

# 1. trace
it |> select(iter, pct_react, changed_frac, top_batch_share, top_dataset_share, jaccard_prev, depth_ratio_median) |>
  mutate(changed_frac = 100 * changed_frac, top_batch_share = 100 * top_batch_share, top_dataset_share = 100 * top_dataset_share) |>
  pivot_longer(-iter) |>
  ggplot(aes(iter, value)) + geom_line() + geom_point() + geom_vline(xintercept = final_iter, linetype = 2, colour = "red") +
  facet_wrap(~name, scales = "free_y") + scale_x_continuous(breaks = it$iter) + labs(subtitle = sub, x = "iteration", y = NULL)
save(last_plot(), "01_trace.png", 9, 5)

# 2. dataset share of Reactive cells and % Reactive within dataset
ds <- read_csv(file.path(dir_in, "composition_dataset.csv"), show_col_types = FALSE)
p1 <- ggplot(ds, aes(factor(iter), 100 * share, fill = DATASET)) + geom_col() + labs(x = "iteration", y = "% of Reactive cells")
p2 <- ggplot(ds, aes(factor(iter), DATASET, fill = pct_within)) + geom_tile() + geom_text(aes(label = round(pct_within)), size = 3) +
  scale_fill_viridis_c() + labs(x = "iteration", y = NULL, fill = "% Reactive\nwithin dataset")
save(patchwork::wrap_plots(p1, p2, nrow = 1) + patchwork::plot_annotation(subtitle = sub), "02_dataset.png", 14, 5)

# 3. % Reactive per level2 by iteration
lv <- read_csv(file.path(dir_in, "level2_by_iter.csv"), show_col_types = FALSE)
ggplot(lv, aes(factor(iter), fct_reorder(level2, as.integer(factor(level1))), fill = pct)) + geom_tile() +
  geom_text(aes(label = round(pct)), size = 3) + scale_fill_viridis_c(limits = c(0, 100)) +
  labs(x = "iteration", y = NULL, fill = "% Reactive", subtitle = sub)
save(last_plot(), "03_level2.png", 7, 4.5)

# 4. log2FC of check genes by iteration
ck <- read_csv(file.path(dir_in, "check_genes.csv"), show_col_types = FALSE)
ggplot(ck, aes(factor(iter), factor(gene, rev(cfg$check_genes)), fill = logFC)) + geom_tile() +
  geom_text(aes(label = round(logFC, 1)), size = 3) + scale_fill_gradient2() +
  labs(x = "iteration", y = NULL, fill = "log2FC\nReactive vs ref", subtitle = sub)
save(last_plot(), "04_check_genes.png", 6, 6)

# 5. score difference with threshold per iteration
calls <- readRDS(file.path(dir_in, "cell_calls.rds"))
ks <- it$iter[it$iter > 0 & paste0("score_up", it$iter) %in% names(calls)]
sd <- map(ks, \(k) tibble(iter = k, d = calls[[paste0("score_up", k)]] - calls[[paste0("score_down", k)]])) |> bind_rows()
ggplot(sd, aes(d)) + geom_histogram(bins = 100) + geom_vline(data = filter(it, iter %in% ks), aes(xintercept = thr), colour = "red") +
  facet_wrap(~iter, scales = "free_y", labeller = label_both) + labs(x = "UCell up - down", subtitle = sub)
save(last_plot(), "05_score_hist.png", 10, 6)

# 6. % Reactive per sample by dataset and disease, initial labels vs final call
cnt <- readRDS(file.path(task_dir(), "results", paste0("counts_", region, ".rds")))$cells
ps <- cnt |> select(cell, batch, DATASET, DISEASE) |> inner_join(select(calls, cell, iter0, final), by = "cell") |>
  group_by(DATASET, DISEASE, batch) |> filter(n() >= cfg$min_cells) |>
  summarise(initial = 100 * mean(iter0), final = 100 * mean(final), .groups = "drop") |>
  pivot_longer(c(initial, final), names_to = "call", values_to = "pct") |> mutate(call = factor(call, c("initial", "final")))
ggplot(ps, aes(DISEASE, pct, colour = DISEASE == "Healthy")) + geom_boxplot(outlier.shape = NA) + geom_jitter(width = .2, size = .7) +
  facet_grid(call ~ DATASET, scales = "free_x", space = "free_x") + scale_colour_manual(values = c(`TRUE` = "grey40", `FALSE` = "firebrick")) +
  labs(x = NULL, y = "% Reactive per sample", subtitle = paste(sub, "; samples with >=", cfg$min_cells, "cells")) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none", strip.text.x = element_text(size = 7))
save(last_plot(), "06_sample_pct.png", 16, 6)
