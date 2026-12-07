# Top DE genes per contrast with >= 1 DE gene, and the neuronal-gene share among up genes (printed only)
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
base <- if (identical(a[1], "measured")) "tasks/20261109_astro_eda/20261202_pb_de_disease/results/measured" else "tasks/20261109_astro_eda/20261202_pb_de_disease/results"
de <- readRDS(file.path(base, "tables", "de_results.rds"))
neur <- c("SYT1", "SNAP25", "RBFOX3", "NRGN", "NRXN3", "SCG5", "KCNH7", "GAD1", "SLC17A7", "MEG3", "KCNIP4", "CALM1", "STMN2", "SYN2")
x <- de[sig == TRUE][order(PValue)]
x[, dir := ifelse(logFC > 0, "up", "down")]
s <- x[, .(n = .N, neuronal = sum(gene %in% neur), top = paste(head(sprintf("%s(%.1f)", gene, logFC), 15), collapse = " ")),
       by = .(population, DATASET, DISEASE, dir)]
for (i in seq_len(nrow(s))) with(s[i], cat(sprintf("%-11s %-16s %-5s %-4s n=%-3d neur=%d: %s\n", population, DATASET, DISEASE, dir, n, neuronal, top)))
