# Donor-level pseudobulk check of the ligand/receptor genes behind the disease CellChat changes.
# Sum raw counts per donor (batch) x mg_level3 (>= min_cells cells), TMM log2CPM within dataset x subtype,
# Wilcoxon test disease vs Healthy donors, boxplots.
task_dir <- "tasks/20261104_TandMicro_cellchat"
obj_path <- "data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds"
tab_dir  <- file.path(task_dir, "results", "tables", "pseudobulk")
fig_dir  <- file.path(task_dir, "results", "figures", "pseudobulk")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

Sys.setenv(OMP_NUM_THREADS = 4)
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(edgeR)
  library(dplyr); library(tidyr); library(ggplot2) })

comps <- data.frame(dataset = c("PD_RNA_MN", "Drug_RNA_NC_1", "AD_Multi_SA"), disease = c("PD", "Drug", "AD"))
min_cells  <- 5
min_donors <- 3
T_grp    <- "C5_T_NK_CD8"
mg_grps  <- c("C0_Homeo_LowFeature", "C1_Homeo_CX3CR1", "C2_Lipid_GPNMB", "C3_Inflam_TMEM163", "C4_Ribo_MHC", "C6_Stress_HSP")
mg_genes <- c("HLA-A", "HLA-B", "HLA-C", "HLA-E", "LGALS9", "CD86", "SPP1")
T_genes  <- c("CD3E", "NKG7", "CD8A", "CD8B", "KLRC1", "KLRC2", "KLRK1", "KLRB1", "CD28", "CD44",
              "HAVCR2", "APP", "PTPRC", "TGFB1", "TGFBR1", "TGFBR2")

obj <- readRDS(obj_path)
md  <- obj@meta.data
md$cell <- rownames(md)
md  <- md[md$DATA_MODALITY != "snATAC" & md$mg_level3 %in% c(T_grp, mg_grps), ]
md  <- bind_rows(lapply(seq_len(nrow(comps)), function(i)
  md[md$DATASET == comps$dataset[i] & md$DISEASE %in% c(comps$disease[i], "Healthy"), ]))
md$mg_level3 <- as.character(md$mg_level3)
counts <- GetAssayData(obj, assay = "RNA", layer = "counts")[, md$cell]
rm(obj); gc()
cat("Missing genes:", setdiff(c(mg_genes, T_genes), rownames(counts)), "\n")

# ---- pseudobulk: donor x subtype with >= min_cells cells ----
md$pb <- paste(md$DATASET, md$batch, md$mg_level3, sep = "|")
pb_info <- md %>% group_by(pb, dataset = DATASET, donor = batch, subtype = mg_level3, disease = DISEASE) %>%
  summarise(n_cells = n(), .groups = "drop") %>% filter(n_cells >= min_cells)
md <- md[md$pb %in% pb_info$pb, ]
ind <- sparse.model.matrix(~ 0 + pb, data.frame(pb = factor(md$pb, levels = pb_info$pb)))
colnames(ind) <- pb_info$pb
pb_counts <- counts[, md$cell] %*% ind

genes <- intersect(c(mg_genes, T_genes), rownames(pb_counts))
expr <- bind_rows(lapply(split(pb_info, list(pb_info$dataset, pb_info$subtype), drop = TRUE), function(info) {
  y <- calcNormFactors(DGEList(as.matrix(pb_counts[, info$pb, drop = FALSE])))
  lc <- cpm(y, log = TRUE, prior.count = 1)[genes, , drop = FALSE]
  data.frame(pb = rep(colnames(lc), each = length(genes)), gene = rep(genes, ncol(lc)), log2CPM = as.vector(lc))
})) %>% left_join(pb_info, by = "pb") %>%
  mutate(arm = ifelse(disease == "Healthy", "Healthy", "Disease"),
         comparison = comps$disease[match(dataset, comps$dataset)])
expr <- expr %>% filter((subtype == T_grp & gene %in% T_genes) | (subtype %in% mg_grps & gene %in% mg_genes))
write.csv(expr, file.path(tab_dir, "pseudobulk_log2CPM_per_donor.csv"), row.names = FALSE)

# ---- Wilcoxon disease vs Healthy per dataset x subtype x gene ----
stats <- expr %>% group_by(comparison, subtype, gene) %>%
  summarise(n_healthy = sum(arm == "Healthy"), n_disease = sum(arm == "Disease"),
            median_healthy = median(log2CPM[arm == "Healthy"]), median_disease = median(log2CPM[arm == "Disease"]),
            p = if (min(n_healthy, n_disease) >= min_donors)
                  wilcox.test(log2CPM[arm == "Disease"], log2CPM[arm == "Healthy"], exact = FALSE)$p.value else NA_real_,
            .groups = "drop") %>%
  mutate(delta_median = median_disease - median_healthy, side = ifelse(subtype == T_grp, "T", "microglia")) %>%
  group_by(comparison, side) %>% mutate(padj = p.adjust(p, "BH")) %>% ungroup() %>%
  arrange(side, comparison, p)
write.csv(stats, file.path(tab_dir, "pseudobulk_wilcoxon.csv"), row.names = FALSE)
options(width = 200)
print(as.data.frame(stats %>% filter(!is.na(p)) %>% mutate(across(where(is.numeric), ~signif(.x, 3)))))

# ---- figures ----
cols <- c(Healthy = "#a3a29c", Disease = "#e34948")
theme_set(theme_classic(base_size = 10) + theme(strip.background = element_blank(),
                                                strip.text = element_text(face = "bold"), legend.position = "top"))
lab_p <- function(s) s %>% mutate(label = ifelse(is.na(p), "n<3", sprintf("p=%.2g\nq=%.2g", p, padj)))
box <- function(d, s, x, fvar, facet, title, file, w, h) {
  d <- d %>% mutate(arm = factor(arm, c("Healthy", "Disease")))
  ypos <- d %>% group_by(across(all_of(c(x, fvar)))) %>% summarise(y = max(log2CPM) + 0.4, .groups = "drop")
  s <- lab_p(s) %>% inner_join(ypos, by = intersect(names(ypos), names(s)))
  p <- ggplot(d, aes(.data[[x]], log2CPM, fill = arm)) +
    geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.3, position = position_dodge(0.7)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.7), size = 0.8, alpha = 0.7) +
    geom_text(data = s, aes(.data[[x]], y, label = label), inherit.aes = FALSE, size = 2.3, vjust = 0) +
    scale_fill_manual(values = cols, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
    facet +
    labs(x = NULL, y = "Pseudobulk log2CPM (TMM)", title = title,
         caption = sprintf("One point = one donor (>= %d cells). Wilcoxon disease vs Healthy; q = BH within comparison and side", min_cells)) +
    theme(axis.text.x = element_text(angle = 40, hjust = 1))
  ggsave(file, p, width = w, height = h, limitsize = FALSE)
}

# microglia genes: one page per comparison, genes x subtypes
for (cmp in comps$disease) {
  d <- expr %>% filter(comparison == cmp, subtype %in% mg_grps) %>%
    mutate(subtype = factor(subtype, mg_grps), gene = factor(gene, mg_genes))
  s <- stats %>% filter(comparison == cmp, side == "microglia") %>%
    mutate(subtype = factor(subtype, mg_grps), gene = factor(gene, mg_genes))
  box(d, s, "subtype", "gene", facet_grid(gene ~ ., scales = "free_y"), sprintf("%s vs Healthy: microglia ligand genes", cmp),
      file.path(fig_dir, sprintf("fig7_microglia_genes_%s.pdf", cmp)), 9, 14)
}
# T genes: comparisons on x, one panel per gene
d <- expr %>% filter(subtype == T_grp) %>% mutate(comparison = factor(comparison, comps$disease), gene = factor(gene, T_genes))
s <- stats %>% filter(side == "T") %>% mutate(comparison = factor(comparison, comps$disease), gene = factor(gene, T_genes))
box(d, s, "comparison", "gene", facet_wrap(~ gene, ncol = 4, scales = "free_y"), "T (C5_T_NK_CD8) receptor / ligand genes, disease vs Healthy",
    file.path(fig_dir, "fig8_T_genes.pdf"), 12, 10)
cat("done\n")
