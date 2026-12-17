# diag_merge2.R: for selected cluster pairs, depth-matched genes at relaxed thresholds (AUC >= 0.6, pct_diff >= 10).
# Prints counts per direction and the top genes by AUC. Prints only.
source("src/io.R")
suppressPackageStartupMessages({ library(dplyr); library(readr) })
td <- task_dir()
g <- read_csv(file.path(td, "results", "merge_eval", "pairwise_genes_depthmatched.csv.gz"), show_col_types = FALSE) |>
  mutate(across(c(a, b, up_in), \(x) sub("^(Oligo|OPC)_", "", x)))
sel <- list(c("LRP2", "SLC5A11"), c("LRP2", "ST18"), c("SLC5A11", "ST18"), c("RBFOX1", "ST18"), c("RBFOX1", "SLC5A11"),
            c("CRYAB", "OPALIN"), c("CRYAB", "PCDH9"), c("OPALIN", "PCDH9"), c("CRYAB", "HSP"), c("GLUL", "OPALIN"),
            c("GLUL", "PCDH9"), c("CRYAB", "ERBB4"), c("ERBB4", "PCDH9"), c("lowfeature", "PLP1hi"), c("DST", "PLP1hi"),
            c("LHFPL3", "SOX5"), c("LHFPL3", "PDZD2"), c("ATRNL1", "SOX5"), c("HSP", "SOX5"))
for (p in sel) {
  x <- g |> filter((a == p[1] & b == p[2]) | (a == p[2] & b == p[1]), auc >= 0.6, pct_diff >= 10)
  for (u in p) {
    y <- x |> filter(up_in == u) |> arrange(desc(auc))
    cat(sprintf("%s>%s n=%d: %s\n", u, setdiff(p, u), nrow(y),
                paste(sprintf("%s(%.2f,%+.0f)", head(y$gene, 12), head(y$auc, 12), head(y$pct_diff, 12)), collapse = " ")))
  }
  cat("\n")
}
