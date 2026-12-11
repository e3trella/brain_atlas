# 04_state_proportions.R: per-sample fraction of Endothelial cells in the cluster-defined states (prop_clusters in config),
# disease vs Healthy within each dataset. Counts only (no expression), so snATAC-only cells are included.
# Model per contrast: quasibinomial GLM, cbind(n_state, n_EC - n_state) ~ disease (+ region if > 1 region with both groups).
# Each state's clusters are also tested one by one (group = C<n>) to see which cluster drives a change.
source("src/io.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(ggplot2); library(purrr) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results/state_props"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
r <- paste0("wsnn_res.", cfg$level1_map_res)

groups <- c(cfg$prop_clusters,
            setNames(as.list(unlist(cfg$prop_clusters)), paste0("C", unlist(cfg$prop_clusters))))
ec <- readRDS(file.path(td, "results/level1/cell_labels.rds")) |>
  filter(vasc_level1 == "Endothelial") |>
  select(cell, cluster = all_of(r)) |>
  left_join(readRDS(cfg$cell_meta) |> select(cell, batch, DATASET, DISEASE, region = all_of(cfg$region_col)), by = "cell")

# Per-sample counts
samp <- ec |>
  summarise(n_EC = n(), region = first(region),
            !!!map(groups, \(k) expr(sum(cluster %in% !!as.character(k)))),
            .by = c(batch, DATASET, DISEASE))
write_csv(samp, file.path(out, "sample_counts.csv"))
long <- samp |>
  filter(n_EC >= cfg$min_cells) |>
  pivot_longer(all_of(names(groups)), names_to = "group", values_to = "n_state") |>
  mutate(prop = n_state / n_EC, group = factor(group, names(groups)))
cat("EC cells:", nrow(ec), "; samples with >=", cfg$min_cells, "EC:", n_distinct(long$batch), "\n")

fit_one <- function(d) {
  regs <- d |> distinct(region, DISEASE) |> count(region) |> filter(n == 2) |> pull(region)
  if (length(regs) > 1) d <- filter(d, region %in% regs)
  d$grp <- factor(ifelse(d$DISEASE == cfg$reference, "ref", "dis"), c("ref", "dis"))
  n_ref <- sum(d$grp == "ref"); n_dis <- sum(d$grp == "dis")
  if (n_ref < cfg$min_samples || n_dis < cfg$min_samples) return(NULL)
  f <- if (length(regs) > 1) cbind(n_state, n_EC - n_state) ~ region + grp else cbind(n_state, n_EC - n_state) ~ grp
  m <- glm(f, family = quasibinomial, data = d)
  co <- summary(m)$coefficients["grpdis", ]
  tibble(n_ref = n_ref, n_dis = n_dis, design = if (length(regs) > 1) "~ region + disease" else "~ disease",
         pooled_ref = sum(d$n_state[d$grp == "ref"]) / sum(d$n_EC[d$grp == "ref"]),
         pooled_dis = sum(d$n_state[d$grp == "dis"]) / sum(d$n_EC[d$grp == "dis"]),
         median_ref = median(d$prop[d$grp == "ref"]), median_dis = median(d$prop[d$grp == "dis"]),
         log_or = co[["Estimate"]], se = co[["Std. Error"]], p = co[["Pr(>|t|)"]],
         dispersion = summary(m)$dispersion)
}

contr <- long |> filter(DISEASE != cfg$reference) |> distinct(DATASET, disease = DISEASE, group)
res <- pmap(contr, \(DATASET, disease, group) {
  d <- filter(long, DATASET == !!DATASET, DISEASE %in% c(disease, cfg$reference), group == !!group)
  x <- fit_one(d)
  if (is.null(x)) NULL else mutate(x, DATASET = DATASET, disease = disease, group = group)
}) |> bind_rows() |>
  mutate(fdr = p.adjust(p, "BH"), .by = group) |>
  relocate(group, DATASET, disease) |>
  mutate(across(c(pooled_ref, pooled_dis, median_ref, median_dis), \(x) round(x, 3)),
         across(c(log_or, se, dispersion), \(x) round(x, 2)), across(c(p, fdr), \(x) signif(x, 3))) |>
  arrange(group, p)
write_csv(res, file.path(out, "state_prop_contrasts.csv"))
cat("contrasts per group:", nrow(distinct(res, DATASET, disease)), "\n")
print(as.data.frame(res |> filter(group %in% names(cfg$prop_clusters)) |> select(-design, -se)), row.names = FALSE)
cat("\nFDR <", cfg$fdr, "(any group):\n")
print(as.data.frame(res |> filter(fdr < cfg$fdr) |> select(group, DATASET, disease, median_ref, median_dis, log_or, fdr)), row.names = FALSE)

# Plot: per-sample fractions in the tested datasets
tested <- distinct(res, DATASET) |> pull()
pd <- long |> filter(DATASET %in% tested) |>
  mutate(DISEASE = relevel(factor(DISEASE), cfg$reference))
sig <- res |> filter(fdr < cfg$fdr) |> mutate(DISEASE = disease, label = "*")
p <- ggplot(pd, aes(DISEASE, prop)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, colour = "grey50") +
  geom_jitter(aes(size = n_EC), width = 0.15, alpha = 0.6, stroke = 0) +
  geom_text(data = sig, aes(DISEASE, Inf, label = label), vjust = 1.2, size = 5, colour = "firebrick") +
  facet_grid(group ~ DATASET, scales = "free", space = "free_x") +
  scale_size_area(max_size = 2.5) +
  labs(x = NULL, y = "fraction of the sample's Endothelial cells", size = "EC per sample",
       caption = paste0("samples with >= ", cfg$min_cells, " EC; * FDR < ", cfg$fdr,
                        " (quasibinomial, BH within group); Activated = C", paste(cfg$prop_clusters$Activated, collapse = "+C"),
                        ", Hypoxia = C", paste(cfg$prop_clusters$Hypoxia, collapse = "+C"))) +
  theme_bw(base_size = 8) + theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.text.x = element_text(size = 6))
ggsave(file.path(out, "state_prop_by_sample.png"), p, width = 14, height = 9, dpi = 150)
