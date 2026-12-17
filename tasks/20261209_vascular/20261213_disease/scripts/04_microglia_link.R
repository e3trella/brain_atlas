# 04_microglia_link.R: do microglia states co-vary with vascular features across samples?
# Per sample: logit fraction of each microglia state among microglia (mg_level3, BAM / T / striatal C11 removed);
# vascular features from 01 (ratios, logit) and 02 (EC / pericyte program scores, measured counts).
# Model per pair: feature ~ stratum + status + mg_state (status = any disease vs Healthy), i.e. within DATASET x REGION_L3 and
# beyond the disease effect; also without status. Leave-one-dataset-out refits for each pair.
# Positive technical control: microglia C6_Stress_HSP vs vascular HSP (shared tissue handling / agonal stress).
source("src/io.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(ggplot2) })
cfg <- read_config(); td <- task_dir()
source(file.path(td, "scripts/common.R"))
out <- file.path(td, "results/microglia_link"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
logit <- function(k, n) log((k + 0.5) / (n - k + 0.5))

ss <- read_samples(cfg)
mg <- readRDS(cfg$mg_meta) |>
  filter(!mg_level3 %in% cfg$mg_exclude) |>
  count(batch, mg_level3) |>
  complete(batch, mg_level3 = cfg$mg_states, fill = list(n = 0)) |>
  mutate(n_mg = sum(n), .by = batch) |>
  filter(n_mg >= cfg$min_mg_cells, mg_level3 %in% cfg$mg_states) |>
  transmute(batch, mg_state = mg_level3, mg = logit(n, n_mg))
cat("samples with >= ", cfg$min_mg_cells, " microglia: ", n_distinct(mg$batch), "\n", sep = "")

ratios <- read_csv(file.path(td, "results/composition/ratio_by_sample.csv"), show_col_types = FALSE) |>
  transmute(batch, feature = ratio, value = logit(k, n))
progs <- read_csv(file.path(td, "results/programs/program_scores.csv"), show_col_types = FALSE)
progs <- purrr::imap_dfr(cfg$programs, \(pr, pop) progs |> filter(population == pop) |>
  pivot_longer(all_of(pr), names_to = "program", values_to = "value") |>
  transmute(batch, feature = paste(pop, program, sep = "_"), value))
vf <- bind_rows(ratios, progs)

d <- inner_join(vf, mg, by = "batch", relationship = "many-to-many") |>
  inner_join(ss, by = "batch") |>
  mutate(status = factor(ifelse(DISEASE == cfg$control, "Healthy", "Disease"), c("Healthy", "Disease")),
         stratum = paste(DATASET, REGION_L3, sep = "|")) |>
  filter(n() >= 3, .by = c(feature, mg_state, stratum))   # strata with < 3 samples carry no within-stratum information

fit_pair <- function(x, with_status = TRUE) {
  f <- as.formula(paste("value ~", paste(c(if (n_distinct(x$stratum) > 1) "stratum",
                                           if (with_status && n_distinct(x$status) > 1) "status", "mg"), collapse = " + ")))
  co <- summary(lm(f, data = x))$coefficients["mg", ]
  tibble(est = co[["Estimate"]], se = co[["Std. Error"]], p = co[["Pr(>|t|)"]])
}
res <- d |>
  group_by(feature, mg_state) |>
  group_modify(\(x, k) {
    a <- fit_lodo(mutate(x, status = status), \(y) fit_pair(y, TRUE))
    b <- fit_pair(x, FALSE)
    mutate(a, n_samples = nrow(x), n_strata = n_distinct(x$stratum), est_no_status = b$est, p_no_status = b$p)
  }) |>
  ungroup() |>
  mutate(fdr = p.adjust(p, "BH"),
         robust = fdr < cfg$fdr & lodo_max_p < 0.05 & lodo_sign_flips == 0,
         across(c(est, se, est_no_status), \(x) round(x, 3)), across(c(p, fdr, lodo_max_p, p_no_status), \(x) signif(x, 3))) |>
  arrange(p)
write_csv(res, file.path(out, "microglia_vascular_assoc.csv"))
print(as.data.frame(head(res, 25)))

p <- ggplot(res, aes(mg_state, feature, fill = est / se)) +
  geom_tile() + geom_text(aes(label = case_when(robust ~ "**", fdr < cfg$fdr ~ "*", TRUE ~ "")), size = 3) +
  scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick", limits = c(-5, 5), oob = scales::squish) +
  labs(x = NULL, y = NULL, fill = "t",
       caption = "feature ~ stratum + status + microglia state (logit fraction); * FDR < 0.05; ** also LODO P < 0.05, no sign change") +
  theme_minimal(base_size = 8) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(out, "assoc_heatmap.png"), p, width = 7, height = 7, dpi = 150)

# Scatter of the strongest pairs, values centred within stratum
top <- res |> filter(fdr < cfg$fdr) |> slice_head(n = 6)
if (nrow(top)) {
  sd <- d |> semi_join(top, by = c("feature", "mg_state")) |>
    mutate(across(c(value, mg), \(x) x - mean(x)), .by = c(feature, mg_state, stratum))
  p2 <- ggplot(sd, aes(mg, value, colour = status)) + geom_point(size = 0.8, alpha = 0.7) +
    geom_smooth(aes(group = 1), method = "lm", se = FALSE, colour = "black", linewidth = 0.4) +
    facet_wrap(~ paste(feature, "vs", mg_state), scales = "free") +
    scale_colour_manual(values = c(Healthy = "grey40", Disease = "firebrick")) +
    labs(x = "microglia state, logit fraction (centred within stratum)", y = "vascular feature (centred within stratum)") +
    theme_bw(base_size = 7)
  ggsave(file.path(out, "assoc_top_scatter.png"), p2, width = 9, height = 5.5, dpi = 150)
}
