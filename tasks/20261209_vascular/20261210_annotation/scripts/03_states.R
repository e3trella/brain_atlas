# 03_states.R (bg): vascular states (state_sets in config) in Endothelial, Pericyte and SMC.
# A. Cell level (MIDAS x_bc): where the states are, per res 1.0 cluster (mean score, % state-high cells, DotPlot of state genes).
# B. Sample level (measured counts, parent rule): pseudobulk per sample x level1, state score per pseudobulk, disease vs Healthy
#    within each dataset.
source("src/io.R")
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(rhdf5); library(dplyr); library(tidyr); library(readr); library(ggplot2); library(patchwork)
})
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results/states"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()
log_msg <- function(...) cat(sprintf("[%6.0fs] ", as.numeric(Sys.time() - t0, units = "secs")), ..., "\n", sep = "")
states <- names(cfg$state_sets); r <- paste0("wsnn_res.", cfg$level1_map_res)

lab <- readRDS(file.path(td, "results/level1/cell_labels.rds"))
cm <- readRDS(cfg$cell_meta) |>
  select(cell, batch, DATASET, DISEASE, DATA_MODALITY, all_of(cfg$region_col), wnn.umap_1, wnn.umap_2) |>
  left_join(select(lab, cell, cluster = all_of(r), vasc_level1), by = "cell") |>
  left_join(readRDS(file.path(td, "results/cell_scores.rds")) |> select(cell, all_of(states)), by = "cell")
cl <- filter(cm, vasc_level1 %in% cfg$state_levels) |> mutate(vasc_level1 = droplevels(vasc_level1))
log_msg("cells of ", paste(cfg$state_levels, collapse = "/"), ": ", nrow(cl))

# A. Cell level ----
high <- cl |>
  mutate(across(all_of(states), \(x) x > quantile(x, 1 - cfg$state_top_frac)), .by = vasc_level1)
clus <- cl |>
  pivot_longer(all_of(states), names_to = "state", values_to = "score") |>
  summarise(mean_score = round(mean(score), 3), .by = c(vasc_level1, cluster, state)) |>
  left_join(high |> pivot_longer(all_of(states), names_to = "state", values_to = "hi") |>
              summarise(n_cells = n(), pct_high = round(100 * mean(hi), 1), .by = c(vasc_level1, cluster, state)),
            by = c("vasc_level1", "cluster", "state")) |>
  arrange(vasc_level1, state, desc(pct_high))
write_csv(clus, file.path(out, "cluster_state_scores.csv"))
# Where the state-high cells are: dataset and disease of the top cells (descriptive; cells are not independent)
high |>
  pivot_longer(all_of(states), names_to = "state", values_to = "hi") |>
  filter(hi) |>
  summarise(n_high = n(), n_samples = n_distinct(batch),
            top_dataset = names(which.max(table(DATASET))), top_dataset_frac = round(max(table(DATASET)) / n(), 2),
            top_sample = names(which.max(table(batch))), top_sample_frac = round(max(table(batch)) / n(), 2),
            .by = c(vasc_level1, state)) |>
  arrange(vasc_level1, state) |>
  write_csv(file.path(out, "state_high_cells_origin.csv"))

p <- ggplot(clus, aes(state, paste(vasc_level1, cluster), fill = pct_high)) +
  geom_tile() + geom_text(aes(label = round(pct_high)), size = 2.3) +
  scale_fill_gradient(low = "white", high = "firebrick") +
  labs(x = NULL, y = paste("level1 /", r, "cluster"), fill = "% state-high") +
  theme_minimal(base_size = 8) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(out, "cluster_state_pct_high.png"), p, width = 6, height = 5, dpi = 150)
umap_s <- function(s) ggplot(arrange(cl, .data[[s]]), aes(wnn.umap_1, wnn.umap_2, colour = .data[[s]])) +
  geom_point(size = 0.2, stroke = 0) + scale_colour_viridis_c() + labs(title = s, x = NULL, y = NULL, colour = NULL) +
  theme_classic(base_size = 8) + theme(axis.text = element_blank(), axis.ticks = element_blank())
ggsave(file.path(out, "umap_states.png"), wrap_plots(lapply(states, umap_s), ncol = 4), width = 14, height = 7, dpi = 150)

obj <- readRDS(cfg$wnn_object)
DefaultAssay(obj) <- "RNA"
obj <- subset(obj, cells = cl$cell)
obj$grp <- factor(paste(cl$vasc_level1, cl$cluster)[match(colnames(obj), cl$cell)],
                  rev(unique(paste(cl$vasc_level1, cl$cluster)[order(cl$vasc_level1, as.integer(cl$cluster))])))
dp <- DotPlot(obj, features = cfg$state_sets, group.by = "grp") + RotatedAxis() + labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(size = 7), strip.text = element_text(size = 7))
ggsave(file.path(out, "dotplot_state_genes.png"), dp, width = 16, height = 6, dpi = 150)
rm(obj); invisible(gc())
log_msg("cell level done")

# B. Sample level, measured counts ----
path <- cfg$rna_measured
h5_cells <- as.character(h5read(path, "obs/_index"))
cells <- cl |> filter(DATA_MODALITY != "snATAC") |> mutate(row = match(cell, h5_cells))
log_msg("cells with measured RNA: ", sum(!is.na(cells$row)), " / ", nrow(cells))
cells <- cells |> filter(!is.na(row)) |> arrange(row)
feat <- as.character(h5read(path, "var/_index"))
indptr <- h5read(path, "X/indptr", bit64conversion = "double")
rows <- cells$row; run <- cumsum(c(1, diff(rows) != 1))
fid <- H5Fopen(path, flags = "H5F_ACC_RDONLY")
i_l <- list(); j_l <- list(); x_l <- list()
for (k in unique(run)) {
  rr <- rows[run == k]
  a <- indptr[rr[1]]; b <- indptr[rr[length(rr)] + 1]          # 0-based [a, b)
  if (b == a) next
  j_l[[k]] <- h5read(fid, "X/indices", start = a + 1, count = b - a) + 1
  x_l[[k]] <- h5read(fid, "X/data", start = a + 1, count = b - a)
  i_l[[k]] <- rep(match(rr, rows), diff(indptr[c(rr, rr[length(rr)] + 1)]))
}
H5Fclose(fid)
M <- sparseMatrix(i = unlist(i_l), j = as.numeric(unlist(j_l)), x = as.numeric(unlist(x_l)),
                  dims = c(nrow(cells), length(feat)), dimnames = list(cells$cell, feat))
log_msg("measured matrix: ", nrow(M), " x ", ncol(M), ", integer ", all(M@x == round(M@x)))

g <- factor(paste(cells$batch, cells$vasc_level1, sep = "|"))
G <- sparseMatrix(i = seq_len(nrow(cells)), j = as.integer(g), x = 1, dimnames = list(NULL, levels(g)))
pb <- as.matrix(t(M) %*% G)
grp <- cells |> count(batch, vasc_level1, DATASET, DISEASE, region = .data[[cfg$region_col]], name = "n_cells") |>
  mutate(id = paste(batch, vasc_level1, sep = "|")) |>
  filter(n_cells >= cfg$min_cells)
pb <- pb[, grp$id]
saveRDS(list(counts = pb, groups = grp), file.path(out, "pb_measured_level1.rds"))
log_msg("pseudobulks with >= ", cfg$min_cells, " cells: ", nrow(grp), " (", paste(names(table(grp$vasc_level1)), table(grp$vasc_level1), collapse = ", "), ")")

# State score per pseudobulk: mean over the set genes of logCPM z-scored across the pseudobulks of the same level1
lcpm <- edgeR::cpm(pb, log = TRUE, prior.count = 2)
genes <- unlist(cfg$state_sets)
zlist <- lapply(split(grp$id, grp$vasc_level1), \(ids) t(scale(t(lcpm[genes, ids, drop = FALSE]))))
z <- do.call(cbind, zlist)[, grp$id]
pb_scores <- bind_cols(grp, as_tibble(sapply(cfg$state_sets, \(s) colMeans(z[s, , drop = FALSE], na.rm = TRUE))))
write_csv(pb_scores, file.path(out, "pb_state_scores.csv"))

# Contrasts: each disease vs Healthy within dataset and level1; score ~ disease (+ region if > 1 region with both groups)
fit_one <- function(d, s) {
  regs <- d |> distinct(region, DISEASE) |> count(region) |> filter(n == 2) |> pull(region)
  if (length(regs) > 1) d <- filter(d, region %in% regs)
  d$grp <- relevel(factor(d$DISEASE == cfg$reference, c(TRUE, FALSE), c("ref", "dis")), "ref")
  n_ref <- sum(d$grp == "ref"); n_dis <- sum(d$grp == "dis")
  if (n_ref < cfg$min_samples || n_dis < cfg$min_samples) return(NULL)
  f <- if (length(regs) > 1) reformulate(c("region", "grp"), s) else reformulate("grp", s)
  co <- summary(lm(f, data = d))$coefficients["grpdis", ]
  tibble(n_ref = n_ref, n_dis = n_dis, design = deparse(f), delta = co[["Estimate"]], se = co[["Std. Error"]], p = co[["Pr(>|t|)"]])
}
contr <- pb_scores |> filter(DISEASE != cfg$reference) |> distinct(vasc_level1, DATASET, disease = DISEASE)
res <- purrr::pmap(contr, \(vasc_level1, DATASET, disease) {
  d <- pb_scores |> filter(vasc_level1 == !!vasc_level1, DATASET == !!DATASET, DISEASE %in% c(disease, cfg$reference))
  purrr::map(states, \(s) fit_one(d, s) |> (\(x) if (is.null(x)) NULL else mutate(x, state = s))()) |> bind_rows() |>
    (\(x) if (nrow(x)) mutate(x, vasc_level1 = vasc_level1, DATASET = DATASET, disease = disease) else NULL)()
}) |> bind_rows() |>
  mutate(fdr = p.adjust(p, "BH"), .by = c(vasc_level1, state)) |>
  relocate(vasc_level1, DATASET, disease, state) |>
  mutate(across(c(delta, se), \(x) round(x, 3)), across(c(p, fdr), \(x) signif(x, 3))) |>
  arrange(vasc_level1, state, p)
write_csv(res, file.path(out, "state_disease_contrasts.csv"))
log_msg("contrasts tested: ", nrow(distinct(res, vasc_level1, DATASET, disease)), "; FDR < ", cfg$fdr, ": ", sum(res$fdr < cfg$fdr))

# Gene-level differences of the state genes in the tested contrasts (mean logCPM, disease - Healthy)
gl <- distinct(res, vasc_level1, DATASET, disease) |>
  purrr::pmap(\(vasc_level1, DATASET, disease) {
    d <- filter(pb_scores, vasc_level1 == !!vasc_level1, DATASET == !!DATASET)
    a <- d$id[d$DISEASE == disease]; b <- d$id[d$DISEASE == cfg$reference]
    tibble(vasc_level1 = vasc_level1, DATASET = DATASET, disease = disease, gene = genes,
           state = rep(states, lengths(cfg$state_sets)),
           lfc = round(rowMeans(lcpm[genes, a, drop = FALSE]) - rowMeans(lcpm[genes, b, drop = FALSE]), 3))
  }) |> bind_rows()
write_csv(gl, file.path(out, "state_gene_lfc.csv"))

# Heatmap of contrasts x states
hm <- res |> mutate(contrast = paste(DATASET, disease, sep = " | "), sig = ifelse(fdr < cfg$fdr, "*", ""))
p <- ggplot(hm, aes(state, contrast, fill = delta)) +
  geom_tile() + geom_text(aes(label = sig), size = 3) +
  scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick", limits = c(-1.5, 1.5), oob = scales::squish) +
  facet_wrap(~ vasc_level1, nrow = 1) +
  labs(x = NULL, y = NULL, fill = "delta\n(z units)", caption = paste0("* FDR < ", cfg$fdr, " (BH within level1 x state)")) +
  theme_minimal(base_size = 8) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(out, "state_disease_heatmap.png"), p, width = 12, height = 5, dpi = 150)
log_msg("done")
