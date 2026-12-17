# diag_merge.R: prints the depth-matched top genes of selected cluster pairs (from 10b_merge_depth.R). Prints only.
# Run: Rscript tasks/20261213_oligo_disease/scripts/diag_merge.R [max_n_sum]
source("src/io.R")
suppressPackageStartupMessages({ library(dplyr); library(readr) })
td <- task_dir(); a <- commandArgs(TRUE); nmax <- if (length(a)) as.numeric(a[1]) else 45
p <- read_csv(file.path(td, "results", "merge_eval", "pairwise_de_depthmatched.csv"), show_col_types = FALSE) |>
  filter(n_sum <= nmax | grepl("PLP1hi|ERBB4|GLUL", paste(a, b))) |> arrange(class, n_sum) |>
  mutate(a = sub("^(Oligo|OPC)_", "", a), b = sub("^(Oligo|OPC)_", "", b))
cat(sprintf("%s %s(%d): %s || %s(%d): %s\n", p$class, p$a, p$n_up_a, p$top_a, p$b, p$n_up_b, p$top_b), sep = "")
