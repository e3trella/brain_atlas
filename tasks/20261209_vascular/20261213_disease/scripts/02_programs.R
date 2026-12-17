# 02_programs.R (bg): EC and pericyte expression, disease vs Healthy across datasets, measured counts (parent rule).
# A. Pseudobulk per sample x population (EC = all unflagged EC; Pericyte).
# B. Program scores (mean z of logCPM over the set genes) ~ stratum + status, with leave-one-dataset-out refits; per-dataset deltas.
# C. Gene-level edgeR QL ~ stratum + status; per-dataset sign agreement of the DE genes.
# D. EC_Unassigned vs EC_Capillary within samples (edgeR ~ batch + group), to describe what Unassigned is.
source("src/io.R")
suppressPackageStartupMessages({ library(Matrix); library(dplyr); library(tidyr); library(readr); library(ggplot2); library(edgeR) })
cfg <- read_config(); td <- task_dir()
source(file.path(td, "scripts/common.R"))
out <- file.path(td, "results/programs"); dir.create(file.path(out, "plots"), recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()
log_msg <- function(...) cat(sprintf("[%6.0fs] ", as.numeric(Sys.time() - t0, units = "secs")), ..., "\n", sep = "")

acfg <- yaml::read_yaml(cfg$annotation_config); lcfg <- yaml::read_yaml(cfg$level2_config)
sets <- c(cfg$extra_sets, acfg$state_sets, lcfg$zonation_sets)
ss <- read_samples(cfg)
pop_of <- setNames(rep(names(cfg$pb_populations), lengths(cfg$pb_populations)), unlist(cfg$pb_populations))
lab <- readRDS(cfg$labels) |>
  filter(vasc_level2 %in% names(pop_of)) |>
  mutate(population = unname(pop_of[as.character(vasc_level2)]), vasc_level2 = as.character(vasc_level2))

# A. Measured counts and pseudobulks ----
h5_cells <- as.character(rhdf5::h5read(cfg$rna_measured, "obs/_index"))
lab <- lab |> mutate(row = match(cell, h5_cells))
log_msg("cells: ", nrow(lab), "; with measured RNA: ", sum(!is.na(lab$row)))
lab <- lab |> filter(!is.na(row)) |> arrange(row)
M <- read_h5ad_rows(cfg$rna_measured, lab$row, lab$cell)
stopifnot(all(M@x == round(M@x)))
log_msg("measured matrix ", nrow(M), " x ", ncol(M))
stopifnot(all(unlist(sets) %in% colnames(M)))

pseudobulk <- function(group, rows = seq_len(nrow(M))) {
  g <- factor(group)
  G <- sparseMatrix(i = seq_along(g), j = as.integer(g), x = 1, dims = c(length(g), nlevels(g)), dimnames = list(NULL, levels(g)))
  as.matrix(t(M[rows, , drop = FALSE]) %*% G)
}
pb <- pseudobulk(paste(lab$batch, lab$population, sep = "|"))
grp <- lab |> count(batch, population, name = "n_cells") |> mutate(id = paste(batch, population, sep = "|")) |>
  filter(n_cells >= cfg$min_cells_pb) |> left_join(ss, by = "batch")
pb <- pb[, grp$id]
saveRDS(list(counts = pb, groups = grp), file.path(out, "pb_population.rds"))
log_msg("pseudobulks: ", paste(names(table(grp$population)), table(grp$population), collapse = ", "))

# B. Program scores ----
lcpm <- cpm(pb, log = TRUE, prior.count = 2)
genes <- unique(unlist(sets))
z <- do.call(cbind, lapply(split(grp$id, grp$population), \(ids) t(scale(t(lcpm[genes, ids, drop = FALSE])))))[, grp$id]
scores <- bind_cols(grp, as_tibble(sapply(sets, \(s) colMeans(z[s, , drop = FALSE], na.rm = TRUE))))
write_csv(scores, file.path(out, "program_scores.csv"))

fit_lm <- function(x, s) {
  co <- summary(lm(strat_formula(s, x), data = x))$coefficients["statusDisease", ]
  tibble(est = co[["Estimate"]], se = co[["Std. Error"]], p = co[["Pr(>|t|)"]])
}
prog_res <- list(); per_ds <- list()
for (pop in names(cfg$programs)) {
  sp <- filter(scores, population == pop)
  cs <- contrast_sets(distinct(sp, batch, DATASET, DISEASE, REGION_L3), cfg)
  write_csv(contrast_table(cs), file.path(out, paste0("contrasts_", pop, ".csv")))
  for (c in Filter(\(c) c$ok, cs)) {
    x <- inner_join(sp, select(c$data, batch, status, stratum), by = "batch")
    for (s in cfg$programs[[pop]]) {
      prog_res[[length(prog_res) + 1]] <- fit_lodo(x, \(y) fit_lm(y, s)) |>
        mutate(population = pop, contrast = c$name, program = s, n_healthy = c$n_healthy, n_disease = c$n_disease, .before = 1)
      # per-dataset estimate (strata of one dataset), where both arms have >= 2 samples
      per_ds[[length(per_ds) + 1]] <- x |>
        filter(min(table(status)) >= 2, .by = DATASET) |>
        (\(y) if (!nrow(y)) NULL else purrr::map_dfr(split(y, y$DATASET), \(yy) fit_lm(yy, s) |>
          mutate(DATASET = yy$DATASET[1], n_healthy = sum(yy$status == "Healthy"), n_disease = sum(yy$status == "Disease"))))() |>
        (\(y) if (is.null(y)) NULL else mutate(y, population = pop, contrast = c$name, program = s, .before = 1))()
    }
  }
}
prog_res <- bind_rows(prog_res) |>
  mutate(fdr = p.adjust(p, "BH"), .by = population) |>
  mutate(robust = fdr < cfg$fdr & lodo_max_p < 0.05 & lodo_sign_flips == 0) |>
  mutate(across(c(est, se), \(x) round(x, 3)), across(c(p, fdr, lodo_max_p), \(x) signif(x, 3)))
write_csv(prog_res, file.path(out, "program_results.csv"))
per_ds <- bind_rows(per_ds) |> mutate(across(c(est, se), \(x) round(x, 3)), p = signif(p, 3))
write_csv(per_ds, file.path(out, "program_by_dataset.csv"))
print(filter(prog_res, fdr < 0.1) |> as.data.frame())

p <- ggplot(prog_res, aes(program, contrast, fill = est)) +
  geom_tile() +
  geom_text(aes(label = case_when(robust ~ "**", fdr < cfg$fdr ~ "*", TRUE ~ "")), size = 3) +
  scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick", limits = c(-1, 1), oob = scales::squish) +
  facet_wrap(~ population, scales = "free_x") +
  labs(x = NULL, y = NULL, fill = "delta (z)",
       caption = "* FDR < 0.05; ** also leave-one-dataset-out P < 0.05 without sign change") +
  theme_minimal(base_size = 8) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(out, "plots/program_heatmap.png"), p, width = 11, height = 4.5, dpi = 150)

# C. Gene-level DE ----
de_all <- list(); de_ds <- list()
for (pop in names(cfg$programs)) {
  gp <- filter(grp, population == pop)
  cs <- contrast_sets(distinct(gp, batch, DATASET, DISEASE, REGION_L3), cfg)
  for (c in Filter(\(c) c$ok, cs)) {
    x <- inner_join(gp, select(c$data, batch, status, stratum), by = "batch")
    design <- model.matrix(strat_formula("", x), data = x)
    y <- DGEList(pb[, x$id])
    keep <- filterByExpr(y, design = design)
    y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
    fit <- glmQLFit(y, design, robust = TRUE)
    tt <- topTags(glmQLFTest(fit, coef = "statusDisease"), n = Inf)$table |>
      tibble::as_tibble(rownames = "gene") |>
      mutate(population = pop, contrast = c$name, .before = 1)
    # per-dataset mean logCPM difference (disease - Healthy) of every tested gene
    l <- cpm(y, log = TRUE, prior.count = 2)
    dsl <- purrr::map_dfr(split(x, x$DATASET), \(xx) {
      a <- xx$id[xx$status == "Disease"]; b <- xx$id[xx$status == "Healthy"]
      tibble(gene = rownames(l), DATASET = xx$DATASET[1], lfc = rowMeans(l[, a, drop = FALSE]) - rowMeans(l[, b, drop = FALSE]))
    })
    agree <- dsl |> left_join(select(tt, gene, logFC), by = "gene") |>
      summarise(n_ds = n(), n_ds_same_sign = sum(sign(lfc) == sign(logFC)), .by = gene)
    de_all[[length(de_all) + 1]] <- left_join(tt, agree, by = "gene")
    de_ds[[length(de_ds) + 1]] <- mutate(dsl, population = pop, contrast = c$name, lfc = round(lfc, 3))
    log_msg("DE ", pop, " ", c$name, ": ", sum(tt$FDR < cfg$fdr & abs(tt$logFC) >= cfg$de_lfc), " genes")
  }
}
de_all <- bind_rows(de_all)
saveRDS(de_all, file.path(out, "de_results.rds"))
write_csv(mutate(de_all, across(c(logFC, logCPM, F), \(x) round(x, 3)), across(c(PValue, FDR), \(x) signif(x, 3))),
          file.path(out, "de_results.csv.gz"))
write_csv(bind_rows(de_ds), file.path(out, "de_lfc_by_dataset.csv.gz"))
de_summary <- de_all |>
  summarise(n_tested = n(), up = sum(FDR < cfg$fdr & logFC >= cfg$de_lfc), down = sum(FDR < cfg$fdr & logFC <= -cfg$de_lfc),
            up_all_ds_agree = sum(FDR < cfg$fdr & logFC >= cfg$de_lfc & n_ds_same_sign == n_ds),
            down_all_ds_agree = sum(FDR < cfg$fdr & logFC <= -cfg$de_lfc & n_ds_same_sign == n_ds),
            frac_p05 = round(mean(PValue < 0.05), 3), .by = c(population, contrast))
write_csv(de_summary, file.path(out, "de_summary.csv")); print(as.data.frame(de_summary))
de_all |> filter(FDR < cfg$fdr, abs(logFC) >= cfg$de_lfc) |>
  arrange(population, contrast, PValue) |>
  slice_head(n = 30, by = c(population, contrast)) |>
  summarise(top_up = paste(gene[logFC > 0], collapse = ", "), top_down = paste(gene[logFC < 0], collapse = ", "),
            .by = c(population, contrast)) |>
  write_csv(file.path(out, "de_top_genes.csv"))

# D. EC_Unassigned vs EC_Capillary within samples ----
ec_rows <- which(lab$vasc_level2 %in% c("EC_Unassigned", "EC_Capillary"))
ec <- lab[ec_rows, ]
pbw <- pseudobulk(paste(ec$batch, ec$vasc_level2, sep = "|"), ec_rows)
gw <- ec |> count(batch, vasc_level2, name = "n_cells") |> mutate(id = paste(batch, vasc_level2, sep = "|")) |>
  filter(n_cells >= cfg$within_min_cells) |> filter(n() == 2, .by = batch) |> left_join(ss, by = "batch") |>
  mutate(group = factor(vasc_level2, c("EC_Capillary", "EC_Unassigned")))
log_msg("within-sample Unassigned vs Capillary: ", n_distinct(gw$batch), " samples, ", n_distinct(gw$DATASET), " datasets")
design <- model.matrix(~ batch + group, data = gw)
y <- DGEList(pbw[, gw$id]); keep <- filterByExpr(y, design = design)
y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
fit <- glmQLFit(y, design, robust = TRUE)
tw <- topTags(glmQLFTest(fit, coef = "groupEC_Unassigned"), n = Inf)$table |> tibble::as_tibble(rownames = "gene")
write_csv(mutate(tw, across(c(logFC, logCPM, F), \(x) round(x, 3)), across(c(PValue, FDR), \(x) signif(x, 3))),
          file.path(out, "unassigned_vs_capillary_de.csv.gz"))
lw <- cpm(y, log = TRUE, prior.count = 2)
sw <- sapply(sets, \(s) { g <- intersect(s, rownames(lw)); colMeans(t(scale(t(lw[g, gw$id, drop = FALSE]))), na.rm = TRUE) })
pair <- bind_cols(select(gw, batch, DATASET, group), as_tibble(sw)) |>
  pivot_longer(all_of(names(sets)), names_to = "program", values_to = "score") |>
  pivot_wider(names_from = group, values_from = score) |>
  filter(!is.na(EC_Unassigned), !is.na(EC_Capillary)) |>   # programs whose genes all failed filterByExpr drop out
  filter(n() >= 3, .by = program) |>
  summarise(n_samples = n(), mean_diff = round(mean(EC_Unassigned - EC_Capillary), 3),
            frac_higher_in_unassigned = round(mean(EC_Unassigned > EC_Capillary), 2),
            p_paired_t = signif(t.test(EC_Unassigned, EC_Capillary, paired = TRUE)$p.value, 3), .by = program) |>
  arrange(desc(mean_diff))
write_csv(pair, file.path(out, "unassigned_vs_capillary_programs.csv")); print(as.data.frame(pair))
log_msg("Unassigned vs Capillary DE: up ", sum(tw$FDR < cfg$fdr & tw$logFC >= 1), ", down ", sum(tw$FDR < cfg$fdr & tw$logFC <= -1),
        " (FDR < ", cfg$fdr, ", |log2FC| >= 1)")
log_msg("done")
