# 03_paired_samples.R: per-sample mean expression of the genes in config `violins`, first vs second subtype of each
# entry, as a paired plot (one line per sample). Unit = sample, so the comparison is not inflated by cell numbers.
# Reads results/expr.rds and takes the sample of each cell from the corrected metadata.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
cfg <- read_config(); td <- task_dir()
res <- file.path(td, "results")
for (d in c("tables", "plots")) dir.create(file.path(res, d), showWarnings = FALSE)

ex <- readRDS(file.path(res, "expr.rds"))
md <- as.data.table(readRDS(cfg$meta))[, c("cell", cfg$sample_col), with = FALSE]
setnames(md, cfg$sample_col, "sample")
ex <- md[ex, on = "cell"]
stopifnot(!anyNA(ex$sample))
ex <- ex[!DATA_MODALITY %in% unlist(cfg$exclude_modalities)]

all_mean <- list(); all_stat <- list()
for (nm in names(cfg$violins)) {
  v <- cfg$violins[[nm]]
  x <- ex[subtype %in% v$subtypes]
  # Samples with at least min_cells_per_subtype cells of both subtypes
  nc <- dcast(x[, .N, by = .(sample, subtype)], sample ~ subtype, value.var = "N", fill = 0)
  ok <- nc[get(v$subtypes[1]) >= cfg$min_cells_per_subtype & get(v$subtypes[2]) >= cfg$min_cells_per_subtype, sample]
  cat(nm, ": samples with cells of both subtypes:", sum(nc[[v$subtypes[1]]] > 0 & nc[[v$subtypes[2]]] > 0),
      "| with >=", cfg$min_cells_per_subtype, "of each:", length(ok), "\n")
  x <- x[sample %in% ok]
  print(x[, .(samples = uniqueN(sample)), by = DATASET][order(-samples)])

  # Mean log-normalised expression per sample and subtype
  mm <- melt(x, id.vars = c("sample", "subtype", "DATASET"), measure.vars = v$genes, variable.name = "gene",
             value.name = "expr")[, .(n_cells = .N, mean_expr = mean(expr), pct_expr = 100 * mean(expr > 0)),
                                  by = .(sample, DATASET, subtype, gene)]
  mm[, subtype := factor(subtype, levels = v$subtypes)]
  w <- dcast(mm, sample + gene ~ subtype, value.var = "mean_expr")
  setnames(w, v$subtypes, c("a", "b"))
  # Paired Wilcoxon signed-rank test per gene (second vs first subtype) and number of samples going up
  st <- w[, .(n_samples = .N, n_up = sum(b > a), median_diff = median(b - a),
              p = suppressWarnings(wilcox.test(b, a, paired = TRUE)$p.value)), by = gene]
  st[, `:=`(pair = nm, from = v$subtypes[1], to = v$subtypes[2])]
  all_mean[[nm]] <- mm[, pair := nm]; all_stat[[nm]] <- st
  print(st)

  lab <- setNames(sprintf("%s\nhigher in %s: %d / %d samples\npaired Wilcoxon p = %s", st$gene, sub("_.*", "", v$subtypes[2]),
                          st$n_up, st$n_samples, formatC(st$p, format = "g", digits = 2)), st$gene)
  p <- ggplot(mm, aes(subtype, mean_expr, group = sample)) +
    geom_line(aes(colour = DATASET), alpha = 0.6) +
    geom_point(aes(colour = DATASET, size = n_cells), alpha = 0.8) +
    scale_size_area(max_size = 3) +
    facet_wrap(~ gene, nrow = 1, scales = "free_y", labeller = as_labeller(lab)) +
    labs(x = NULL, y = "Mean log-normalised expression per sample", size = "Cells", colour = "DATASET",
         title = paste(v$subtypes, collapse = " vs "),
         subtitle = sprintf("One line per sample with >= %d cells of each subtype", cfg$min_cells_per_subtype)) +
    theme_bw(base_size = 11) + theme(plot.subtitle = element_text(size = 8), strip.text = element_text(size = 8))
  ggsave(file.path(res, "plots", paste0("paired_", nm, ".png")), p,
         width = 3 + 2.6 * length(v$genes), height = 4.8, dpi = 200)
}
fwrite(rbindlist(all_mean), file.path(res, "tables", "paired_sample_means.csv"))
fwrite(rbindlist(all_stat), file.path(res, "tables", "paired_tests.csv"))
