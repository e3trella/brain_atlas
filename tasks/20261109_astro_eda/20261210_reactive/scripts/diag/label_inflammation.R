# Inflammation / stress genes and module scores per level2 label (printed only; does not load the object).
# Gene % comes from ../20261130_annot_excl_HD_Alc/results/final/label_avg_pct_<branch>.rds (MIDAS-reconstructed RNA, cells pooled across datasets).
suppressPackageStartupMessages(library(tidyverse))
source("src/io.R")
cfg <- yaml::read_yaml(file.path(dirname(task_dir()), "config.yaml"))  # diag/ sits one level below scripts/

genes <- list(
  inflam = c("CHI3L1", "SERPINA3", "C3", "CD44", "OSMR", "SOCS3", "STAT3", "CP", "TIMP1", "LCN2", "CCL2", "CXCL10",
             "GBP1", "GBP2", "IFITM3", "IRF1", "B2M", "HLA-B", "NFKBIA", "TNFAIP3", "ANXA1", "S100A6", "VIM"),
  stress = c("HSPA1A", "HSPB1", "DNAJB1", "FOS", "JUN", "MT2A", "MT1E", "MT1X"),
  homeo  = c("GRM3", "SLC1A2", "WIF1", "GPC5"))

pct <- map(c("Tel", "Mid"), \(b) readRDS(file.path("tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc/results/final",
                                                      paste0("label_avg_pct_", b, ".rds")))$pct) |> do.call(what = cbind)
g <- unlist(genes)
cat("genes missing:", setdiff(g, rownames(pct)), "\n")
g <- intersect(g, rownames(pct))
lev <- qs2::qs_read(cfg$cell_meta) |> distinct(level1, level2) |> mutate(level2 = as.character(level2))
tab <- as_tibble(t(round(100 * pct[g, ])), rownames = "level2") |> inner_join(lev, by = "level2") |>
  relocate(level1) |> arrange(level1, level2)
options(width = 250)
for (s in names(genes)) {
  cat("\n== % cells expressing,", s, "\n")
  print(as.data.frame(tab[, c("level1", "level2", intersect(genes[[s]], g))]), row.names = FALSE)
}

cat("\n== module scores (median per level2) from cell meta\n")
cm <- qs2::qs_read(cfg$cell_meta)
cm |> group_by(level1, level2) |>
  summarise(n = n(), across(c(homeo1, reactive2, Immune_Inflammatory9, ECM_Glial_Scar12, Antioxidant_Neuroprotection11),
                            \(x) round(median(x), 3)), .groups = "drop") |> as.data.frame() |> print(row.names = FALSE)
