# 03_plots.R: plots from the tables written by 01_sample_table.R and 02_tests.R
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
cfg <- read_config(); td <- task_dir(); setDTthreads(cfg$threads)
tb <- file.path(td, "results", "tables"); pd <- file.path(td, "results", "plots"); dir.create(pd, showWarnings = FALSE)
sv <- function(p, f, w, h) ggsave(file.path(pd, f), p, width = w, height = h, dpi = 150, limitsize = FALSE)
theme_set(theme_classic(base_size = 10) + theme(strip.background = element_blank()))
div <- function(name, lim) scale_fill_gradient2(low = "#2166ac", mid = "grey95", high = "#b2182b", name = name, limits = lim, na.value = "grey80")
clip <- function(x, k) pmax(pmin(x, k), -k)
star <- function(p, fdr) fifelse(fdr < cfg$fdr, "*", fifelse(p < 0.05, "·", ""))
note <- paste0("* FDR < ", cfg$fdr, "; · p < 0.05 (limma on logit proportions)")

lab <- readRDS(cfg$cell_labels); lev <- lapply(setNames(cfg$label_cols, cfg$label_cols), function(lc) levels(lab[[lc]])); rm(lab)
sm <- readRDS(file.path(tb, "sample_meta.rds")); cnt <- readRDS(file.path(tb, "sample_label_counts.rds"))
d <- merge(cnt, sm[n_cells >= cfg$min_cells_sample], by = "sample")
dis <- fread(file.path(tb, "disease_vs_healthy.csv")); reg <- fread(file.path(tb, "region_one_vs_rest_healthy.csv"))
dlev <- c("Healthy", sort(setdiff(unique(sm$DISEASE), "Healthy")))
rord <- unique(sm[order(REGION_L1, REGION_L2, REGION_L3), unlist(cfg$region_cols), with = FALSE])
bar <- function(x, yv, title) ggplot(x, aes(prop, .data[[yv]])) + geom_col(aes(fill = label), width = 0.85) +
  geom_text(aes(x = 1.01, label = n), data = unique(x[, !c("label", "prop")]), hjust = 0, size = 2.5) +
  scale_x_continuous(expand = expansion(c(0, 0.06)), breaks = seq(0, 1, 0.25)) +
  labs(x = "mean proportion of the sample's astrocytes (right: number of samples)", y = NULL, fill = NULL, title = title) +
  theme(legend.key.size = unit(3, "mm"), legend.text = element_text(size = 7), strip.text.y = element_text(angle = 0, hjust = 0))

# 1. Composition by disease within stratum (DATASET | REGION_L3)
for (b in c("Tel", "Mid")) for (lc in cfg$label_cols) {
  x <- d[astro_region == b & label_col == lc, .(prop = mean(prop), n = .N), by = .(stratum, DISEASE, label)]
  x[, `:=`(label = factor(label, levels = lev[[lc]]), DISEASE = factor(DISEASE, levels = rev(dlev)))]
  p <- bar(x, "DISEASE", paste(b, lc, "composition by disease within dataset | REGION_L3")) + facet_grid(stratum ~ ., scales = "free_y", space = "free_y")
  sv(p, paste0("01_composition_disease_", b, "_", lc, ".png"), 11, 0.22 * nrow(unique(x[, .(stratum, DISEASE)])) + 0.12 * uniqueN(x$stratum) + 1.5)
}

# 2. Composition by region, Healthy samples
h <- d[DISEASE == "Healthy"]
x <- h[label_col == "level1", .(prop = mean(prop), n = .N), by = .(REGION_L1, REGION_L2, REGION_L3, label)]
x[, `:=`(label = factor(label, levels = lev$level1), REGION_L3 = factor(REGION_L3, levels = rev(rord$REGION_L3)))]
sv(bar(x, "REGION_L3", "Healthy samples: level1 composition by REGION_L3") + facet_grid(REGION_L1 + REGION_L2 ~ ., scales = "free_y", space = "free_y"),
   "02_composition_region_healthy_level1.png", 10, 6)
x <- h[label_col == "level2" & astro_region == "Tel", .(prop = mean(prop), n = .N), by = .(REGION_L1, REGION_L2, REGION_L3, label)]
x[, `:=`(label = factor(label, levels = lev$level2), REGION_L3 = factor(REGION_L3, levels = rev(rord$REGION_L3)))]
sv(bar(x, "REGION_L3", "Healthy Tel samples: level2 composition by REGION_L3") + facet_grid(REGION_L1 + REGION_L2 ~ ., scales = "free_y", space = "free_y"),
   "02_composition_region_healthy_Tel_level2.png", 11, 5.5)
x <- h[label_col == "level2" & astro_region == "Tel", .(prop = mean(prop), n = .N), by = .(DATASET, REGION_L3, label)]
x[, `:=`(label = factor(label, levels = lev$level2), stratum = factor(REGION_L3, levels = rord$REGION_L3))]
sv(bar(x, "DATASET", "Healthy Tel samples: level2 composition by dataset within REGION_L3") + facet_grid(stratum ~ ., scales = "free_y", space = "free_y"),
   "02_composition_region_dataset_healthy_Tel_level2.png", 11, 9)

# 3. Disease vs Healthy
dis[, `:=`(comp = paste0(DISEASE, " (", n_group, " vs ", n_other, "; ", n_blocks, " strata)"), lab = star(p, fdr),
           model = factor(model, levels = c("main", "adj"), labels = c("main: ~ disease + stratum", "adj: + AGE + Gender")))]
for (b in c("Tel", "Mid")) for (lc in cfg$label_cols) {
  x <- dis[astro_region == b & label_col == lc][, label := factor(label, levels = lev[[lc]])]
  p <- ggplot(x, aes(label, comp, fill = clip(log2_OR, 4))) + geom_tile(colour = "white") + geom_text(aes(label = lab), size = 4) +
    facet_wrap(~model) + div("log2 odds ratio\ndisease / Healthy", c(-4, 4)) +
    labs(x = NULL, y = NULL, title = paste(b, lc, ": disease vs Healthy within dataset | REGION_L3"), subtitle = note) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  sv(p, paste0("03_disease_vs_healthy_", b, "_", lc, ".png"), 0.6 * uniqueN(x$label) + 5, 0.3 * uniqueN(x$comp) + 2.8)
}

# 4. Per-sample proportions behind the disease hits (FDR in either model)
hit <- unique(dis[fdr < cfg$fdr, .(astro_region, DISEASE, label_col, label)])
x <- rbindlist(lapply(seq_len(nrow(hit)), function(i) {
  y <- d[astro_region == hit$astro_region[i] & label_col == hit$label_col[i] & label == hit$label[i] & DISEASE %in% c(hit$DISEASE[i], "Healthy")]
  y <- y[stratum %in% y[, uniqueN(DISEASE), by = stratum][V1 == 2, stratum]]
  y[, `:=`(panel = paste0(hit$DISEASE[i], ": ", label), group = fifelse(DISEASE == "Healthy", "Healthy", "disease"))]
}))
p <- ggplot(x, aes(stratum, prop, colour = group)) + geom_boxplot(outlier.shape = NA, position = position_dodge(0.8), width = 0.7) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8), size = 0.8, alpha = 0.7) +
  facet_wrap(~panel, scales = "free", ncol = 4) + scale_colour_manual(values = c(Healthy = "grey45", disease = "#b2182b")) +
  labs(x = NULL, y = "proportion of the sample's astrocytes", colour = NULL, title = paste("Disease hits (FDR <", cfg$fdr, "in the main or adj model): per-sample proportions by stratum")) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 6), legend.position = "top")
sv(p, "04_disease_hits_samples.png", 16, 3.6 * ceiling(uniqueN(x$panel) / 4) + 1)

# 5. Regions, Healthy: each region vs all other regions of the same level
reg[, `:=`(lab = star(p, fdr), rl = region,   # sample numbers differ between the two models: see n_group in the table
           model = factor(model, levels = c("unadjusted", "within_dataset"), labels = c("unadjusted: ~ region", "within dataset: ~ region + DATASET")))]
ro <- unique(unlist(lapply(cfg$region_cols, function(rc) unique(rord[[rc]]))))
for (lc in cfg$label_cols) {
  x <- reg[scope == "Tel" & label_col == lc][order(match(region, ro))]
  x[, `:=`(label = factor(label, levels = lev[[lc]]), rl = factor(rl, levels = rev(unique(rl))))]
  p <- ggplot(x, aes(label, rl, fill = clip(log2_OR, 5))) + geom_tile(colour = "white") + geom_text(aes(label = lab), size = 4) +
    facet_grid(region_col ~ model, scales = "free_y", space = "free_y") + div("log2 odds ratio\nregion / other regions", c(-5, 5)) +
    labs(x = NULL, y = NULL, title = paste("Healthy Tel samples,", lc, ": each region vs the other regions"), subtitle = paste0(note, "; blank: not testable")) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  sv(p, paste0("05_region_one_vs_rest_Tel_", lc, ".png"), 1.1 * uniqueN(x$label) + 5, 7.5)
}
x <- reg[scope == "all"][, label := factor(label, levels = lev$level1)]
p <- ggplot(x, aes(label, rl, fill = clip(log2_OR, 5))) + geom_tile(colour = "white") + geom_text(aes(label = lab), size = 4) +
  div("log2 odds ratio\nregion / other regions", c(-5, 5)) +
  labs(x = NULL, y = NULL, title = "Healthy samples, level1: REGION_L1 vs the other regions (unadjusted; regions do not share datasets)", subtitle = note) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
sv(p, "05_region_one_vs_rest_all_level1.png", 9, 3)

# 6. Disease vs Healthy within each dataset, level1
dsd <- fread(file.path(tb, "disease_vs_healthy_by_dataset_level1.csv"))
dsd[, `:=`(comp = paste0(DISEASE, " | ", DATASET, " (", n_group, " vs ", n_other, ")"), lab = star(p, fdr))]
dsd[, astro_region := factor(astro_region, levels = c("Tel", "Mid"))]
x <- copy(dsd)[, label := factor(label, levels = lev$level1)]
p <- ggplot(x, aes(label, comp, fill = clip(log2_OR, 4))) + geom_tile(colour = "white") + geom_text(aes(label = lab), size = 4) +
  facet_grid(astro_region ~ ., scales = "free_y", space = "free_y") + scale_y_discrete(limits = rev) + div("log2 odds ratio\ndisease / Healthy", c(-4, 4)) +
  labs(x = NULL, y = NULL, title = "level1: disease vs Healthy within each dataset",
       subtitle = paste0(note, "\nin brackets: disease vs Healthy samples; FDR across the labels of one row; blank: label not tested\nexcluded: ",
                         paste(c(unlist(cfg$by_dataset_exclude_level1), unlist(cfg$by_dataset_exclude_datasets)), collapse = ", "))) +
  theme(plot.title.position = "plot") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
sv(p, "06_disease_vs_healthy_by_dataset_level1.png", 9, 0.3 * uniqueN(x$comp) + 3)

k <- unique(dsd[, .(DATASET, DISEASE, comp)])
dk <- merge(readRDS(file.path(tb, "sample_label_counts_by_dataset_level1.rds")), sm, by = "sample")   # excluded level1 cells removed
x <- rbindlist(lapply(seq_len(nrow(k)), function(i) {
  y <- dk[DATASET == k$DATASET[i] & DISEASE %in% c(k$DISEASE[i], "Healthy")]
  y <- y[REGION_L3 %in% y[, uniqueN(DISEASE), by = REGION_L3][V1 == 2, REGION_L3]]
  y[, `:=`(comp = k$comp[i], group = factor(fifelse(DISEASE == "Healthy", "Healthy", "disease"), levels = c("Healthy", "disease")))]
}))
x <- merge(x, dsd[, .(comp, label, p, fdr)], by = c("comp", "label"))[, label := factor(label, levels = lev$level1)]
x[, comp := sub(" \\(", "\n(", sub(" \\| ", "\n", comp))]
ptxt <- unique(x[, .(comp, label, txt = paste0("p = ", signif(p, 2), fifelse(fdr < cfg$fdr, " *", "")))])
p <- ggplot(x, aes(group, prop, colour = group)) + geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.15, height = 0, size = 0.9, alpha = 0.7) +
  geom_text(aes(x = 1.5, y = Inf, label = txt), data = ptxt, inherit.aes = FALSE, vjust = 1.3, size = 2.6) +
  facet_grid(comp ~ label, scales = "free_y") + scale_colour_manual(values = c(Healthy = "grey45", disease = "#b2182b")) +
  scale_y_continuous(expand = expansion(c(0.05, 0.25))) +
  labs(x = NULL, y = "proportion of the sample's astrocytes (excluded labels removed)", colour = NULL,
       title = "level1: per-sample proportions, disease vs Healthy within each dataset", subtitle = paste("* FDR <", cfg$fdr)) +
  theme(strip.text.y = element_text(angle = 0, hjust = 0, size = 7), axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "top")
sv(p, "06_disease_vs_healthy_by_dataset_level1_samples.png", 14, 1.25 * uniqueN(x$comp) + 2)
cat("plots written to", pd, "\n")
