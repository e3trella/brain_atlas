# 02_slingshot.R: slingshot on each embedding (start cluster fixed, no end clusters); pseudotime and curve weights
# per cell and lineage, and agreement of the lineages between embeddings.
source("src/io.R")
suppressPackageStartupMessages({ library(slingshot); library(data.table) })
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results"); dir.create(file.path(out, "tables"), showWarnings = FALSE)
setDTthreads(cfg$threads); set.seed(cfg$seed)
e <- readRDS(file.path(out, "embeddings.rds"))
cells <- e$cells

sds <- list(); pt <- list(); lin <- list()
for (nm in cfg$embeddings) {
  X <- e[[nm]]
  stopifnot(identical(rownames(X), cells$cell))
  colnames(X) <- c("UMAP_1", "UMAP_2")
  s <- slingshot(X, clusterLabels = cells$cluster, start.clus = cfg$start_clus, approx_points = cfg$approx_points)
  sds[[nm]] <- s
  p <- slingPseudotime(s, na = TRUE); w <- slingCurveWeights(s)   # pseudotime NA: cell not on the lineage
  pt[[nm]] <- rbindlist(lapply(colnames(p), function(l)
    data.table(embedding = nm, lineage = l, cell = cells$cell, pseudotime = p[, l], weight = w[, l])))
  lin[[nm]] <- data.table(embedding = nm, lineage = names(slingLineages(s)),
                          path = sapply(slingLineages(s), paste, collapse = " > "),
                          n_cells = colSums(!is.na(p)))
  cat("==", nm, "==\n"); print(lin[[nm]])
}
pt <- rbindlist(pt); lin <- rbindlist(lin)
saveRDS(sds, file.path(out, "slingshot.rds"))
fwrite(pt, file.path(out, "pseudotime.csv.gz"))
fwrite(lin, file.path(out, "tables", "lineages.csv"))

# Median pseudotime per cluster and lineage (cells on the lineage)
pt <- merge(pt, cells[, .(cell, cluster)], by = "cell")
med <- pt[!is.na(pseudotime), .(n_cells = .N, median_pseudotime = median(pseudotime)),
          by = .(embedding, lineage, cluster)][order(embedding, lineage, median_pseudotime)]
fwrite(med, file.path(out, "tables", "cluster_median_pseudotime.csv"))
print(med)

# Agreement between embeddings: Spearman correlation of pseudotime for every pair of lineages, on shared cells
if (length(cfg$embeddings) == 2) {
  w <- dcast(pt, cell ~ embedding + lineage, value.var = "pseudotime", sep = "|")
  a <- grep(paste0("^", cfg$embeddings[1], "\\|"), names(w), value = TRUE)
  b <- grep(paste0("^", cfg$embeddings[2], "\\|"), names(w), value = TRUE)
  agr <- CJ(x = a, y = b)[, {
    ok <- !is.na(w[[x]]) & !is.na(w[[y]])
    .(n_shared = sum(ok), spearman = if (sum(ok) > 2) cor(w[[x]][ok], w[[y]][ok], method = "spearman") else NA_real_)
  }, by = .(x, y)]
  fwrite(agr, file.path(out, "tables", "lineage_agreement.csv"))
  print(agr)
}
writeLines(capture.output(sessionInfo()), file.path(out, "session_info_02.txt"))
cat("done\n")
