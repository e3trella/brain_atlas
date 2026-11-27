# Plot functions for the sccomp results of 01_fit.R. Used by 02_plots.R and for interactive plotting.
#
# Usage (R session started at the repository root):
#   source("tasks/20261124_micro_sccomp/scripts/plot_functions.R")
#   sc <- load_sccomp()
#   plot_forest(sc, "Microglia_BAM", "AD")
#   plot_proportions(sc, "T_cells", "COVID-19")
#   plot_proportions(sc, "Microglia_BAM", "AD", cell_groups = c("C2_Lipid_GPNMB", "C7_Inflam_IL1B"), ncol = 2)
#   plot_heatmap(sc)
#   plot_heatmap(sc, models = "Microglia_BAM", diseases = c("AD", "PD", "FTLD", "ALS"))
#
# Models: "T_cells", "Microglia_BAM". Diseases: see sc$diseases. Cell groups: see sc$cell_groups.
# All functions return ggplot objects, so they can be modified with `+` or saved with ggsave().

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

model_titles <- c(
  T_cells       = "T cells among all immune cells",
  Microglia_BAM = "Microglia and BAM subtypes (T cells excluded)"
)
model_strips <- c(  # short labels for the heatmap panels
  T_cells       = "T cells\n(of all immune cells)",
  Microglia_BAM = "Microglia and BAM\n(T cells excluded)"
)
fdr_note <- "* FDR < 0.05, ** < 0.01, *** < 0.001"


# Read the result tables of a task folder. `fdr` defaults to the value in the task's config.yaml.
load_sccomp <- function(task = "tasks/20261124_micro_sccomp", fdr = NULL) {
  cfg <- yaml::read_yaml(file.path(task, "config.yaml"))
  fdr <- if (is.null(fdr)) cfg$fdr else fdr
  tab_dir <- file.path(task, "results", "tables")

  results <- read.csv(file.path(tab_dir, "sccomp_results.csv"))
  diseases <- unique(results$disease)
  # Cell groups ordered by cluster number (C0, C1, ..., C12)
  cell_groups <- unique(results$cell_group)
  cell_groups <- cell_groups[order(as.numeric(sub("^C([0-9]+).*", "\\1", cell_groups)))]

  results <- results |>
    mutate(
      disease    = factor(disease, levels = diseases),
      cell_group = factor(cell_group, levels = cell_groups),
      sig        = c_FDR < fdr,
      stars      = as.character(cut(c_FDR, c(-Inf, 0.001, 0.01, 0.05, Inf), labels = c("***", "**", "*", "")))
    )

  list(
    results     = results,
    counts      = read.csv(file.path(tab_dir, "counts_used.csv")),
    control     = cfg$control,
    fdr         = fdr,
    diseases    = diseases,
    cell_groups = cell_groups
  )
}

# Stop with the valid choices when a name is misspelled
check_names <- function(x, valid, what) {
  bad <- setdiff(x, valid)
  if (length(bad) > 0) {
    stop("Unknown ", what, ": ", paste(bad, collapse = ", "), "\nValid: ", paste(valid, collapse = ", "), call. = FALSE)
  }
}


# ---- Per-sample proportions, Healthy vs disease ----
# cell_groups: subset of facets (default: all cell groups of the model)
plot_proportions <- function(sc, model, disease, cell_groups = NULL, ncol = 4) {
  check_names(model, names(model_titles), "model")
  check_names(disease, sc$diseases, "disease")
  check_names(cell_groups, sc$cell_groups, "cell group")
  m <- model
  ds <- disease

  prop <- sc$counts |>
    filter(model == m, disease == ds) |>
    group_by(batch) |>
    mutate(prop = abundance / sum(abundance)) |>
    ungroup() |>
    filter(cell_group != "Other_immune", is.null(cell_groups) | cell_group %in% cell_groups) |>
    mutate(cell_group = factor(cell_group, levels = sc$cell_groups),
           DISEASE    = factor(DISEASE, levels = c(sc$control, ds)))
  if (nrow(prop) == 0) stop("No data for ", m, " / ", ds, call. = FALSE)

  n_arm <- prop |> distinct(batch, DISEASE) |> count(DISEASE)

  labels <- sc$results |>
    filter(model == m, disease == ds, sig, cell_group %in% prop$cell_group) |>
    left_join(prop |> group_by(cell_group) |> summarise(ymax = max(prop)), by = "cell_group") |>
    mutate(label = paste(stars, ifelse(c_effect > 0, "up", "down")))

  ggplot(prop, aes(DISEASE, prop)) +
    geom_boxplot(aes(fill = DISEASE), width = 0.6, alpha = 0.5, outlier.shape = NA) +
    geom_point(aes(colour = DATASET), position = position_jitter(width = 0.15, height = 0, seed = 1),
               size = 1.6, alpha = 0.85) +
    geom_text(data = labels, aes(x = 1.5, y = ymax * 1.02, label = label),
              inherit.aes = FALSE, size = 4, vjust = 0) +
    facet_wrap(~ cell_group, scales = "free_y", ncol = ncol) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.20))) +
    labs(title = paste0(ds, " vs paired Healthy\n", model_titles[[m]]),
         subtitle = paste0("Healthy n = ", n_arm$n[n_arm$DISEASE == sc$control],
                           ", ", ds, " n = ", n_arm$n[n_arm$DISEASE == ds], "\n", fdr_note),
         x = NULL, y = "Proportion of cells", fill = NULL) +
    theme_bw(base_size = 16) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank())
}


# ---- Forest plot of the DISEASE effects of one model and disease ----
plot_forest <- function(sc, model, disease, cell_groups = NULL) {
  check_names(model, names(model_titles), "model")
  check_names(disease, sc$diseases, "disease")
  check_names(cell_groups, sc$cell_groups, "cell group")
  m <- model
  ds <- disease
  sig_label <- paste0(" (FDR < ", sc$fdr, ")")

  d <- sc$results |>
    filter(model == m, disease == ds, is.null(cell_groups) | cell_group %in% cell_groups) |>
    mutate(class = factor(paste0(ifelse(c_effect > 0, "higher", "lower"), ifelse(sig, sig_label, " (ns)")),
                          levels = paste0(rep(c("higher", "lower"), each = 2), c(sig_label, " (ns)"))),
           cell_group = factor(cell_group, levels = rev(sc$cell_groups)))
  if (nrow(d) == 0) stop("No results for ", m, " / ", ds, call. = FALSE)

  ggplot(d, aes(c_effect, cell_group)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
    geom_errorbar(aes(xmin = c_lower, xmax = c_upper), orientation = "y", width = 0.25) +
    geom_point(aes(colour = class, size = sig)) +
    scale_colour_manual(values = setNames(c("#B2182B", "grey60", "#2166AC", "grey60"), levels(d$class)),
                        drop = FALSE) +
    scale_size_manual(values = c(`FALSE` = 2.2, `TRUE` = 3.6), guide = "none") +
    labs(title = paste0(ds, " vs paired Healthy\n", model_titles[[m]]),
         subtitle = "Posterior mean with 95% credible interval",
         x = "Effect (logit scale; > 0 = higher in disease)", y = NULL, colour = NULL) +
    theme_bw(base_size = 16) +
    theme(legend.position = "bottom")
}


# ---- Heatmap of effects across diseases ----
# models, diseases, cell_groups: subsets; `diseases` also sets the column order.
# The two models are in separate panels because their denominators differ.
plot_heatmap <- function(sc, models = names(model_titles), diseases = sc$diseases, cell_groups = NULL) {
  check_names(models, names(model_titles), "model")
  check_names(diseases, sc$diseases, "disease")
  check_names(cell_groups, sc$cell_groups, "cell group")

  d <- sc$results |>
    filter(model %in% models, disease %in% diseases, is.null(cell_groups) | cell_group %in% cell_groups) |>
    mutate(disease = factor(disease, levels = diseases),
           model   = factor(model_strips[model], levels = model_strips[models]))
  max_effect <- max(abs(d$c_effect))

  ggplot(d, aes(disease, cell_group, fill = c_effect)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = stars), size = 6, vjust = 0.78) +
    facet_grid(model ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                         limits = c(-max_effect, max_effect), name = "Effect\n(logit)") +
    scale_x_discrete(drop = FALSE) +
    scale_y_discrete(limits = rev) +
    labs(title = "Immune cell composition: each disease vs its paired Healthy",
         subtitle = paste0(fdr_note, " (sccomp)"), x = NULL, y = NULL) +
    theme_bw(base_size = 16) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1),
          strip.text.y = element_text(angle = 0, hjust = 0))
}
