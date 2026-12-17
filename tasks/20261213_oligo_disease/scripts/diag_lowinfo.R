# diag_lowinfo.R: what are the LowInfo cells? Per ol_level2 label: global labels (supercluster_consensus, scANVI label and
# score, MIDAS leiden), modality, depth (x_bc and measured RNA), module scores; and measured-RNA pseudobulk CPM of lineage
# and other cell-type markers (results/measured/pb_state.rds, all samples pooled). Printed only.
source("src/io.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })
cfg <- read_config(); td <- task_dir()
options(width = 250, pillar.width = 250)
show <- c("LowInfo_1", "LowInfo_2", "Oligo_CRYAB", "Oligo_PCDH9", "Oligo_OPALIN", "Oligo_SLC5A11", "Oligo_DST",
          "Oligo_PLP1hi", "COP", "OPC_LHFPL3", "Doublet_Neuron")

md <- readRDS(file.path(td, "results", "cell_meta.rds"))
lab <- read_csv(file.path(td, "results", "labels", "cell_labels.csv.gz"), show_col_types = FALSE)
sc <- readRDS(file.path(td, "results", "cell_scores.rds"))
ann <- data.table::fread(cfg$annotation, select = c("V1", "supercluster_scanvi")) |> tibble::as_tibble() |>
  rename(cell = V1) |> mutate(cell = gsub('""', '"', cell, fixed = TRUE))
d <- md |> select(-batch, -lineage) |> inner_join(lab, by = "cell") |> left_join(sc, by = "cell") |>
  left_join(ann |> rename(scanvi_label = supercluster_scanvi), by = "cell")

cat("\n== global labels, modality, depth ==\n")
d |> filter(ol_level2 %in% show) |> group_by(ol_level2) |>
  summarise(cells = n(), OPC = mean(lineage == "OPC"), COP = mean(lineage == "COP"), Oligo = mean(lineage == "Oligo"),
            scanvi_top = names(which.max(table(scanvi_label))), scanvi_top_frac = max(table(scanvi_label)) / n(),
            scanvi_score = median(scanvi_score), leiden_top = names(which.max(table(midas_leiden))),
            snRNA = mean(DATA_MODALITY == "snRNA"), multiome = mean(DATA_MODALITY == "snRNA_snATAC"),
            snATAC = mean(DATA_MODALITY == "snATAC"), xbc_UMI = median(nCount_RNA), xbc_genes = median(nFeature_RNA),
            ATAC_peaks = median(nFeature_ATAC), RNA_w = median(RNA.weight), .groups = "drop") |>
  mutate(across(where(is.double), ~ round(.x, 2))) |> print(n = Inf, width = Inf)

cat("\n== scANVI labels of LowInfo cells ==\n")
d |> filter(grepl("LowInfo", ol_level2)) |> count(ol_level2, scanvi_label) |> group_by(ol_level2) |>
  mutate(frac = round(n / sum(n), 3)) |> slice_max(n, n = 6) |> print(n = Inf)

cat("\n== module scores (mean) ==\n")
d |> filter(ol_level2 %in% show) |> group_by(ol_level2) |>
  summarise(across(c(OPC, COP_NFOL, MatureOL, Neuron, Astrocyte, Microglia, Vascular, HSP, IEG), \(x) round(mean(x), 2)),
            .groups = "drop") |> print(n = Inf, width = Inf)

cat("\n== measured RNA: UMI per cell (median over samples with >= 10 cells) and pooled CPM of markers ==\n")
pb <- readRDS(file.path(td, "results", "measured", "pb_state.rds"))
m <- pb$rna_measured; g <- pb$groups |> filter(group %in% colnames(m))
per <- tibble(group = colnames(m), umi = colSums(m)) |> inner_join(g, by = "group") |> filter(umi > 0, n_cells >= 10) |>
  group_by(ol_level2) |> summarise(samples = n(), meas_UMI_per_cell = round(median(umi / n_cells)))
genes <- c("PLP1", "MBP", "MOBP", "ST18", "SOX10", "OLIG1", "OLIG2", "BCAS1", "GPR17", "PDGFRA", "VCAN", "GFAP", "AQP4",
           "SNAP25", "SYT1", "P2RY12", "CLDN5", "MALAT1", "MT-CO1", "MT-ND3", "HES3", "CD1C", "CLDN11")
genes <- intersect(genes, rownames(m))
cpm <- sapply(show, \(l) { k <- g$group[g$ol_level2 == l]; s <- rowSums(m[, k, drop = FALSE]); s[genes] / sum(s) * 1e6 })
print(per |> filter(ol_level2 %in% show), n = Inf)
print(round(cpm))
