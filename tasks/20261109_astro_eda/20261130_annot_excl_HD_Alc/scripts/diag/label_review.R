# diag/label_review.R: numbers behind the label review (2026-12-01): region identity scores, region composition,
# percent expressing of selected genes per branch cluster. Reads results/joint/ only.
suppressPackageStartupMessages({ library(data.table); library(Matrix) })
options(width = 250)
td <- "tasks/20261109_astro_eda/20261130_annot_excl_HD_Alc"; jd <- file.path(td, "results", "joint")
ca <- readRDS(file.path(jd, "marker_check", "cluster_avg_pct.rds")); lab <- ca$labels
pb <- readRDS(file.path(jd, "pb_sample_cluster_res0.5.rds")); gm <- copy(pb$groups)[, rc := paste0(astro_region, "_", cluster)]
tm <- fread(file.path(jd, "marker_check", "tel_vs_mid_genes.csv"))
ord <- lab[order(astro_region != "Tel", as.integer(cluster)), rc]

# 1. Region identity: mean percent expressing of the Tel and Mid region markers (separate all datasets)
rs <- data.table(rc = ord, n_cells = ca$n_cells[ord],
                 pct_Tel_markers = colMeans(ca$pct[tm[region_marker == "Tel", gene], ord]),
                 pct_Mid_markers = colMeans(ca$pct[tm[region_marker == "Mid", gene], ord]))
rs <- merge(rs, lab[, .(rc, level2)], by = "rc")[match(ord, rc)]
cat("region markers: Tel", tm[region_marker == "Tel", .N], "Mid", tm[region_marker == "Mid", .N], "\n"); print(rs, digits = 2)
fwrite(rs, file.path(jd, "marker_check", "region_identity_by_cluster.csv"))

# 2. Composition: REGION_L3 and DATA_MODALITY (top 3 levels per cluster)
for (col in c("REGION_L3", "DATA_MODALITY", "DATASET")) {
  x <- gm[, .(N = sum(n_cells)), by = .(rc, level = get(col))][, f := N / sum(N), by = rc][order(rc, -f)]
  x <- x[, .(top = paste(sprintf("%s %.0f%%", head(level, 3), 100 * head(f, 3)), collapse = "; ")), by = rc]
  cat("\n", col, "\n"); print(x[match(ord, rc)])
}

# 3. Percent expressing of selected genes
g <- c("GFAP", "AQP4", "ID3", "CD44", "SERPINA3", "CHI3L1", "C3", "VIM", "TNC", "SLC1A2", "GPC5", "GRM3", "WIF1", "SLC6A11",
       "TRPM3", "SLC14A1", "FGFR3", "RFX4", "ADGRV1", "LHX2", "FOXG1", "EMX2", "HOXC5", "CLU", "APOE", "MALAT1", "MT2A", "MT1G",
       "HSPA1A", "HSPH1", "FOS", "NR4A1", "ANGPTL4", "HILPDA", "HGF", "TH", "SLC6A3", "SNAP25", "MBP", "CFAP54")
g <- intersect(g, rownames(ca$pct))
pt <- data.table(rc = ord, round(t(ca$pct[g, ord]) * 100))
print(pt)
