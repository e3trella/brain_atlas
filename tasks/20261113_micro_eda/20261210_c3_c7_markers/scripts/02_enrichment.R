# Enrichment of the FindMarkers results of 01: ORA of the up markers (clusterProfiler::enricher) and GSEA of all
# tested genes ranked by avg_log2FC (fgsea), with MSigDB Hallmark, GO BP, Reactome and KEGG legacy.
suppressPackageStartupMessages({
  library(tidyverse)
  library(clusterProfiler)
  library(fgsea)
})
source("src/io.R")
cfg <- read_config()
set.seed(cfg$seed)
out <- file.path(task_dir(), "results")
dir.create(file.path(out, "tables", "enrich"), recursive = TRUE, showWarnings = FALSE)

markers <- readRDS(file.path(out, "markers.rds"))
gmt <- imap(cfg$genesets, \(f, coll) read.gmt(file.path(task_dir(), f)) |> mutate(term = as.character(term), collection = coll))
walk2(gmt, names(gmt), \(g, n) cat(n, ":", n_distinct(g$term), "gene sets\n"))

enrich_one <- function(res, name) {
  universe <- res$gene
  up <- res$gene[res$marker]
  stats <- res |> distinct(gene, .keep_all = TRUE) |> with(set_names(avg_log2FC, gene))
  imap(gmt, \(g, coll) {
    ora <- enricher(up, universe = universe, TERM2GENE = g |> select(term, gene), pvalueCutoff = 1, qvalueCutoff = 1,
                    minGSSize = cfg$gs_min_size, maxGSSize = cfg$gs_max_size, pAdjustMethod = "BH")
    ora <- if (is.null(ora)) tibble() else as_tibble(ora@result) |>
      transmute(term = ID, set_size = as.integer(str_remove(BgRatio, "/.*")), overlap = Count, GeneRatio,
                ora_p = pvalue, ora_padj = p.adjust, ora_genes = geneID)
    gs <- split(g$gene, g$term)
    gsea <- fgsea(gs, stats, minSize = cfg$gs_min_size, maxSize = cfg$gs_max_size, nproc = 1) |>
      as_tibble() |>
      transmute(term = pathway, gsea_size = size, NES, gsea_p = pval, gsea_padj = padj,
                leading_edge = map_chr(leadingEdge, \(x) paste(head(x, 30), collapse = "/")))
    full_join(gsea, ora, by = "term") |> mutate(comparison = name, collection = coll, .before = 1)
  }) |> bind_rows() |>
    mutate(inflam = str_detect(term, regex(cfg$inflam_regex, ignore_case = TRUE)))
}

enr <- imap(markers, \(res, name) {
  cat(name, ": ", sum(res$marker), " up markers of ", nrow(res), " tested genes\n", sep = "")
  e <- enrich_one(res, name)
  write_csv(e |> arrange(collection, gsea_p), file.path(out, "tables", "enrich", paste0("enrich_", name, ".csv")))
  e
}) |> bind_rows()
saveRDS(enr, file.path(out, "enrichment.rds"))

summary <- enr |> group_by(comparison, collection) |>
  summarise(sets = n(), ora_sig = sum(ora_padj < cfg$enrich_padj, na.rm = TRUE),
            gsea_up = sum(gsea_padj < cfg$enrich_padj & NES > 0, na.rm = TRUE),
            gsea_down = sum(gsea_padj < cfg$enrich_padj & NES < 0, na.rm = TRUE),
            inflam_sets = sum(inflam), inflam_gsea_up = sum(inflam & gsea_padj < cfg$enrich_padj & NES > 0, na.rm = TRUE),
            inflam_ora_sig = sum(inflam & ora_padj < cfg$enrich_padj, na.rm = TRUE), .groups = "drop")
write_csv(summary, file.path(out, "tables", "enrich_summary.csv"))
print(summary, n = Inf)

# Inflammation-related gene sets: all comparisons side by side
inflam <- enr |> filter(inflam) |>
  select(comparison, collection, term, NES, gsea_padj, ora_padj, overlap, set_size, leading_edge) |>
  arrange(collection, term, comparison)
write_csv(inflam, file.path(out, "tables", "enrich_inflammation.csv"))

# Top hits per comparison and collection
for (nm in unique(enr$comparison)) {
  cat("\n=====", nm, "=====\n")
  e <- enr |> filter(comparison == nm)
  cat("-- GSEA, positive NES, top 8 per collection\n")
  e |> filter(NES > 0) |> group_by(collection) |> slice_min(gsea_p, n = 8, with_ties = FALSE) |>
    transmute(term = str_trunc(term, 60), NES = round(NES, 2), padj = signif(gsea_padj, 2)) |> print(n = Inf)
  cat("-- ORA of up markers, top 8 per collection\n")
  e |> filter(!is.na(ora_p)) |> group_by(collection) |> slice_min(ora_p, n = 8, with_ties = FALSE) |>
    transmute(term = str_trunc(term, 60), overlap, padj = signif(ora_padj, 2)) |> print(n = Inf)
  cat("-- Hallmark inflammation sets\n")
  e |> filter(collection == "Hallmark", inflam) |>
    transmute(term, NES = round(NES, 2), gsea_padj = signif(gsea_padj, 2), ora_padj = signif(ora_padj, 2), overlap) |>
    arrange(desc(NES)) |> print(n = Inf)
}
