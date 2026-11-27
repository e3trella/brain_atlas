# Candidate genes for the DotPlot, from the tables of 01_compute.R (the object is not loaded).
#   tables/candidate_markers.csv   per subtype, the top data-driven markers that pass the filters below
#   tables/genes_checked.csv       statistics of the required and literature genes in every subtype
# Filters for a data-driven marker of subtype k: padj < 0.05, logFC > 0.25, pct_in >= 20%, highest mean expression in
# k among the 12 subtypes, higher in k than in the rest in >= 80% of the datasets checked. Ranked by
# pct_in - pct_out (detection specificity), then AUC.
#
# Run: Rscript tasks/20261124_micro_manuscript/20261125_dotplot/scripts/02_candidate_genes.R

suppressPackageStartupMessages(library(data.table))
source("src/io.R")

cfg <- read_config()
tab_dir <- file.path(task_dir(), "results", "tables")
subtypes <- names(cfg$subtypes)

st <- fread(file.path(tab_dir, "subtype_gene_stats.csv.gz"))
mk <- fread(file.path(tab_dir, "markers.csv.gz"))

# Subtype with the highest mean expression of each gene, and the highest % expressing outside subtype k
top_st <- st[, .(max_subtype = subtype[which.max(avg_exp)]), by = gene]
mk <- top_st[mk, on = "gene"]
mk[, `:=`(spec = pct_in - pct_out, is_max = max_subtype == subtype)]

cand <- mk[padj < 0.05 & logFC > 0.25 & pct_in >= 20 & is_max & frac_datasets_up >= 0.8]
cand <- cand[order(match(subtype, subtypes), -spec, -auc)][, rank := seq_len(.N), by = subtype]
fwrite(cand[rank <= 30, .(subtype, rank, gene, logFC, auc, pct_in, pct_out, spec, n_datasets, frac_datasets_up)],
       file.path(tab_dir, "candidate_markers.csv"))

options(width = 200)
for (k in subtypes) {
  cat("\n==", k, "\n")
  print(cand[subtype == k & rank <= 20, .(gene, lfc = round(logFC, 2), auc = round(auc, 2), pin = round(pct_in),
                                          pout = round(pct_out), nds = n_datasets, fup = round(frac_datasets_up, 2))])
}

# Required and literature genes: % expressing and scaled expression in every subtype, and where they peak
lit <- unique(c(cfg$required_genes, unlist(cfg$literature_genes)))
cat("\nLiterature genes missing from the RNA assay:", setdiff(lit, st$gene), "\n")
chk <- st[gene %in% lit][, z := as.numeric(scale(log1p(avg_exp))), by = gene]
chk <- merge(chk, mk[, .(gene, subtype, logFC, pct_out, frac_datasets_up)], by = c("gene", "subtype"), all.x = TRUE)
fwrite(chk, file.path(tab_dir, "genes_checked.csv"))
w <- dcast(chk, gene ~ factor(subtype, subtypes), value.var = "pct_exp")
w2 <- chk[, .(peak = sub("_.*", "", subtype[which.max(avg_exp)]), zmax = round(max(z), 1)), by = gene]
w <- w2[w, on = "gene"][order(match(gene, lit))]
setnames(w, subtypes, sub("_.*", "", subtypes))
cat("\n% expressing per subtype (peak = subtype with highest mean; zmax = its scaled expression):\n")
print(w[, lapply(.SD, function(x) if (is.numeric(x)) round(x) else x)], nrows = 500)
