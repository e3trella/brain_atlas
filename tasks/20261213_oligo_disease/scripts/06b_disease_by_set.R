# 06b_disease_by_set.R (bg): disease vs Healthy within each DATASET (measured counts, edgeR QL `~ DISEASE`) for different
# sets of Oligo cells: all Oligo, Oligo without the `de$expanded` states, and single states (`de$within_states`).
# If the disease shift of all Oligo comes from the change in state proportions, it shrinks when the expanded states are
# removed and within single states. Summary: over the DE genes of all Oligo, slope and correlation of logFC(set) on
# logFC(all Oligo). (Part B of 06_state_de.R, moved here so that part A need not be rerun.)
source("src/io.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(edgeR) })
cfg <- read_config(); td <- task_dir(); de <- cfg$de
out <- file.path(td, "results", "measured")
pb <- readRDS(file.path(out, "pb_state.rds"))
ss <- readxl::read_excel(cfg$sample_sheet, sheet = 1) |> filter(Enrollment == "Y") |> select(batch, DATASET, DISEASE, REGION_L3)
grp <- pb$groups |> left_join(ss, by = "batch")
has_meas <- unique(grp$batch[grp$group %in% colnames(pb$rna_measured)[colSums(pb$rna_measured) > 0]])
oligo_states <- unique(grp$ol_level2[grp$ol_level1 == "Oligo"])

# genes x samples (all `samples`, zero columns for samples without cells in `states`) and cells per sample
sum_set <- function(m, states, samples) {
  g <- grp |> filter(ol_level2 %in% states, batch %in% samples, group %in% colnames(m))
  G <- Matrix::fac2sparse(factor(g$batch, levels = samples), drop.unused.levels = FALSE)
  list(x = as.matrix(m[, g$group, drop = FALSE] %*% Matrix::t(G)),
       n = tapply(g$n_cells, factor(g$batch, levels = samples), sum) |> replace_na(0))
}
qlf <- function(y, design, coef) {
  keep <- filterByExpr(y, design)
  y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  fit <- glmQLFit(estimateDisp(y, design), design)
  topTags(glmQLFTest(fit, coef = coef), n = Inf, sort.by = "none")$table |> as_tibble(rownames = "gene")
}

sets <- c(list(all_Oligo = oligo_states, Oligo_wo_expanded = setdiff(oligo_states, de$expanded)),
          setNames(as.list(de$within_states), de$within_states))
pairs <- grp |> filter(batch %in% has_meas, DISEASE != "Healthy") |> distinct(DATASET, DISEASE)
resB <- list()
for (k in seq_len(nrow(pairs))) {
  ds <- pairs$DATASET[k]; dz <- pairs$DISEASE[k]
  smp0 <- ss |> filter(DATASET == ds, DISEASE %in% c("Healthy", dz), batch %in% has_meas)
  for (s in names(sets)) {
    S <- sum_set(pb$rna_measured, sets[[s]], smp0$batch)
    keep <- S$n >= de$min_cells_set
    d <- smp0[keep, ] |> mutate(DISEASE = factor(DISEASE, levels = c("Healthy", dz)))
    if (nlevels(droplevels(d$DISEASE)) < 2 || min(table(d$DISEASE)) < 3) next
    resB[[paste(ds, dz, s)]] <- qlf(DGEList(S$x[, keep, drop = FALSE]), model.matrix(~ DISEASE, d), 2) |>
      mutate(DATASET = ds, DISEASE = dz, set = s, n_healthy = sum(d$DISEASE == "Healthy"),
             n_disease = sum(d$DISEASE == dz), .before = 1)
  }
  message("B: ", ds, " ", dz)
}
resB <- bind_rows(resB)
write_csv(resB, file.path(out, "diseaseDE_by_set.csv.gz"))

ref <- resB |> filter(set == "all_Oligo") |> select(DATASET, DISEASE, gene, lfc_all = logFC, fdr_all = FDR)
smry <- resB |> filter(set != "all_Oligo") |> inner_join(ref, by = c("DATASET", "DISEASE", "gene")) |>
  filter(fdr_all < 0.05, abs(lfc_all) > de$lfc) |>
  group_by(DATASET, DISEASE, set) |>
  summarise(n_de_all = n(), slope = unname(coef(lm(logFC ~ 0 + lfc_all))[1]), r = cor(logFC, lfc_all), .groups = "drop") |>
  left_join(resB |> group_by(DATASET, DISEASE, set) |>
              summarise(n_de_set = sum(FDR < 0.05 & abs(logFC) > de$lfc), n_h = first(n_healthy), n_d = first(n_disease),
                        .groups = "drop"),
            by = c("DATASET", "DISEASE", "set"))
write_csv(smry, file.path(out, "diseaseDE_set_summary.csv"))
print(smry, n = Inf, width = Inf)
