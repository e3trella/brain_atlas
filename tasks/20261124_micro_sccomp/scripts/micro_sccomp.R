# ---- 1. 准备样本 × 亚群计数表 ----
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(sccomp)
})

cell_groups <- sort(unique(tmp$mg_level3))          # 全部 13 个亚群
# 若只保留 5 个下游亚群，把上一行换成：
# cell_groups <- c("C1_Homeo_CX3CR1","C2_Lipid_GPNMB","C3_Inflam_TMEM163","C6_Stress_HSP","C7_Inflam_IL1B")

diseases <- setdiff(sort(unique(tmp$DISEASE)), c("Healthy", "Alcohol", "PTSD"))

sc_all <- tmp |>
  filter(mg_level3 %in% cell_groups) |>
  count(batch, DISEASE, DATASET, mg_level3, name = "abundance") |>
  complete(nesting(batch, DISEASE, DATASET), mg_level3, fill = list(abundance = 0)) |>
  group_by(batch) |> mutate(n_cells = sum(abundance)) |> ungroup() |>
  filter(n_cells >= 50)

# ---- 2. 每个疾病单独拟合（病例 vs 同 DATASET 的 Healthy）----
fit_one <- function(ds) {
  dd <- sc_all |> filter(DISEASE %in% c("Healthy", ds))
  # 只保留同时有病例和 Healthy 的 DATASET，实现“配对健康”
  ok <- dd |> distinct(DATASET, DISEASE) |> count(DATASET) |> filter(n == 2) |> pull(DATASET)
  dd <- dd |> filter(DATASET %in% ok) |>
    mutate(DISEASE = factor(DISEASE, levels = c("Healthy", ds)))

  if (length(ok) == 0 || any(table(dd$DISEASE) < 3)) return(NULL)

  f <- if (length(ok) > 1) ~ DISEASE + (1 | DATASET) else ~ DISEASE

  list(
    data = dd,
    fit  = dd |>
      sccomp_estimate(
        formula_composition = f, sample = "batch", cell_group = "mg_level3",
        abundance = "abundance", cores = 16, inference_method = "pathfinder",
        mcmc_seed = 1, verbose = FALSE,
        output_directory = tempdir()          # 不往仓库里写 draws 文件
      ) |>
      sccomp_remove_outliers(cores = 16, verbose = FALSE) |>
      sccomp_test(test_composition_above_logit_fold_change = 0.1)
  )
}

res <- lapply(diseases, fit_one); names(res) <- diseases
res <- res[!vapply(res, is.null, logical(1))]

# ---- 3. 汇总检验结果 ----
# sccomp_test() 的列名沿用传入的列名：亚群列叫 mg_level3，样本列叫 batch
tab <- dplyr::bind_rows(
  lapply(res, function(x) x$fit |> filter(factor == "DISEASE")),
  .id = "disease"
) |>
  rename(cell_group = mg_level3) |>
  mutate(
    disease   = factor(disease, levels = diseases),
    cell_group = factor(cell_group,
                        levels = { v <- unique(cell_groups)
                                   v[order(as.numeric(sub("^C([0-9]+).*", "\\1", v)))] }),
    direction = ifelse(c_effect > 0, "higher", "lower"),
    sig       = !is.na(c_FDR) & c_FDR < 0.05,
    stars     = as.character(cut(c_FDR, c(-Inf, 0.001, 0.01, 0.05, Inf),
                                 labels = c("***", "**", "*", "")))
  )

cl_lv <- levels(tab$cell_group)

tab |> filter(sig) |> arrange(disease, c_FDR) |>
  select(disease, cell_group, c_effect, c_lower, c_upper, c_FDR) |>
  print(n = Inf)

# ---- 4. 图 A：各亚群细胞比例箱线图（每个疾病一张，带样本点）----
plot_prop <- function(ds) {
  dd <- res[[ds]]$data
  prop <- dd |>
    group_by(batch, DISEASE, DATASET) |>
    mutate(prop = abundance / sum(abundance)) |>
    ungroup() |>
    rename(cell_group = mg_level3) |>
    mutate(cell_group = factor(cell_group, levels = cl_lv),
           DISEASE    = factor(DISEASE, levels = c("Healthy", ds)))

  n_arm <- dd |> distinct(batch, DISEASE) |> count(DISEASE)

  lab <- tab |>
    filter(disease == ds, sig) |>
    left_join(prop |> group_by(cell_group) |> summarise(ymax = max(prop)),
              by = "cell_group") |>
    mutate(label = paste0(stars, ifelse(c_effect > 0, " up", " down")),
           y = ymax * 1.02)

  ggplot(prop, aes(DISEASE, prop)) +
    geom_boxplot(aes(fill = DISEASE), width = .6, alpha = .5, outlier.shape = NA) +
    geom_point(aes(colour = DATASET),
               position = position_jitter(width = .15, height = 0, seed = 1),
               size = 1.6, alpha = .85) +
    geom_text(data = lab, aes(x = 1.5, y = y, label = label),
              inherit.aes = FALSE, size = 4, vjust = 0) +
    facet_wrap(~ cell_group, scales = "free_y", ncol = 4) +
    scale_y_continuous(expand = expansion(mult = c(.02, .20))) +
    labs(title = paste0(ds, " vs paired Healthy"),
         subtitle = paste0("Healthy n=", n_arm$n[n_arm$DISEASE == "Healthy"],
                           ", ", ds, " n=", n_arm$n[n_arm$DISEASE == ds],
                           ";  * FDR<0.05, ** <0.01, *** <0.001"),
         x = NULL, y = "Proportion of cells") +
    theme_bw(base_size = 16) +
    theme(legend.position = "bottom",
          strip.text      = element_text(size = 13),
          axis.text.x     = element_text(size = 13),
          panel.grid.minor = element_blank())
}

plot_prop("AD")     # 逐个 print()，或 for (ds in names(res)) print(plot_prop(ds))

# ---- 5. 图 B：效应森林图（每个疾病一张）----
plot_forest <- function(ds) {
  d <- tab |>
    filter(disease == ds) |>
    mutate(class = factor(
      paste0(direction, ifelse(sig, " (FDR<0.05)", " (ns)")),
      levels = c("higher (FDR<0.05)", "higher (ns)", "lower (FDR<0.05)", "lower (ns)")
    )) |>
    mutate(cell_group = factor(cell_group, levels = rev(cl_lv)))

  ggplot(d, aes(x = c_effect, y = cell_group)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
    geom_errorbar(orientation = "y", aes(xmin = c_lower, xmax = c_upper), width = .25) +
    geom_point(aes(colour = class, size = sig)) +
    scale_colour_manual(values = c("higher (FDR<0.05)" = "#B2182B", "higher (ns)" = "grey60",
                                   "lower (FDR<0.05)"  = "#2166AC", "lower (ns)"  = "grey60")) +
    scale_size_manual(values = c(`FALSE` = 2.2, `TRUE` = 3.6), guide = "none") +
    labs(title = paste0(ds, " vs paired Healthy"),
         subtitle = "posterior mean logit effect with 95% credible interval",
         x = "c_effect (logit scale; >0 = higher in disease)", y = NULL, colour = NULL) +
    theme_bw(base_size = 16) + theme(legend.position = "bottom")
}

plot_forest("AD")

# ---- 6. 图 C：跨疾病总览热图 ----
n_rng <- max(abs(tab$c_effect), na.rm = TRUE)

ggplot(tab, aes(disease, cell_group, fill = c_effect)) +
  geom_tile(colour = "white", linewidth = .4) +
  geom_text(aes(label = ifelse(sig, stars, "")), size = 6, vjust = .78, na.rm = TRUE) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       limits = c(-n_rng, n_rng), oob = scales::squish,
                       na.value = "grey90", name = "c_effect\n(logit)") +
  scale_y_discrete(limits = rev(cl_lv)) +
  labs(title = "Microglia mg_level3 composition: each disease vs its paired Healthy",
       subtitle = "* FDR<0.05, ** <0.01, *** <0.001 (sccomp multi-beta-binomial)",
       x = NULL, y = NULL) +
  theme_bw(base_size = 16) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 14),
        axis.text.y = element_text(size = 13))
