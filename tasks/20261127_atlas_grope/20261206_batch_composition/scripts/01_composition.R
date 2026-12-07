# Cell counts and proportions of each supercluster_consensus label per batch (sample), from the annotation table.
# Proportion = cells of the label / all cells of the batch (all labels). Summary per DATASET x DISEASE: median, Q1 and Q3
# of the per-batch proportions. Stacked bar plot of the per-batch proportions of the broad classes in config.yaml.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(readxl); library(ggplot2) })
cfg <- read_config(); td <- task_dir()
setDTthreads(cfg$threads)
tab <- file.path(td, "results", "tables"); pdir <- file.path(td, "results", "plots")
dir.create(tab, recursive = TRUE, showWarnings = FALSE); dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
lab <- cfg$label_col; scols <- unlist(cfg$sample_cols)

ann <- fread(cfg$annotation, select = c("batch", lab))
setnames(ann, c("batch", "label"))

broad <- rbindlist(lapply(names(cfg$broad_class), function(k) data.table(label = unlist(cfg$broad_class[[k]]), broad_class = k)))
stopifnot(!anyDuplicated(broad$label), setequal(broad$label, unique(ann$label)))

xl <- as.data.table(read_excel(cfg$sample_sheet, sheet = 1))[Enrollment == "Y", c("batch", scols), with = FALSE]
stopifnot(!anyDuplicated(xl$batch), setequal(xl$batch, unique(ann$batch)))

# One row per batch x label, labels with no cell in a batch kept as 0
long <- ann[, .(n_cells = .N), by = .(batch, label)][CJ(batch = unique(ann$batch), label = broad$label), on = .(batch, label)]
long[is.na(n_cells), n_cells := 0L]
long[, n_batch := sum(n_cells), by = batch]
long[, frac := n_cells / n_batch]
long <- merge(merge(long, broad, by = "label"), xl, by = "batch")
long[, label := factor(label, levels = broad$label)]
setcolorder(long, c("batch", scols, "n_batch", "label", "broad_class", "n_cells", "frac"))
setorderv(long, c("DATASET", "DISEASE", "batch", "label"))
stopifnot(nrow(long) == uniqueN(ann$batch) * nrow(broad), long[, sum(n_cells)] == nrow(ann),
          long[, abs(sum(frac) - 1) < 1e-9, by = batch]$V1)

out <- copy(long); setnames(out, "label", lab)
fwrite(out, file.path(tab, "counts_long.csv"))
wide <- function(v) dcast(long, as.formula(paste(paste(c("batch", scols, "n_batch"), collapse = " + "), "~ label")), value.var = v)
fwrite(wide("n_cells"), file.path(tab, "counts_wide.csv"))
fwrite(wide("frac"), file.path(tab, "frac_wide.csv"))

summ <- long[, .(n_batches = .N, frac_median = median(frac), frac_q1 = quantile(frac, 0.25), frac_q3 = quantile(frac, 0.75)),
             by = .(DATASET, DISEASE, label, broad_class)]
setnames(summ, "label", lab)
fwrite(summ, file.path(tab, "summary_dataset_disease.csv"))

cat("batches:", uniqueN(long$batch), " labels:", nrow(broad), " cells:", long[, sum(n_cells)],
    " DATASET x DISEASE groups:", uniqueN(summ[, .(DATASET, DISEASE)]), "\n")

# ---- Stacked bar plot: broad classes per batch, one panel per DISEASE, batches ordered by DATASET, REGION_L3, batch ----
cls <- names(cfg$broad_class)
# Reference categorical palette in slot order; "Other neuron" (Splatter, Miscellaneous) in neutral gray
cols <- setNames(c("#257de0", "#f47230", "#9c9c9c", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"), cls)
stopifnot(identical(names(cols), cls))

pb <- long[, .(frac = sum(frac)), by = c("batch", scols, "broad_class")]
pb[, broad_class := factor(broad_class, levels = cls)]

# Panels nested REGION_L3 > DATASET > DISEASE (Mike, 2026-12-06). Each DATASET is kept whole under its most frequent REGION_L3;
# DATASETs with batches from more than one REGION_L3 are marked with *. REGION_L3 ordered by REGION_L1, then alphabetically;
# DATASETs alphabetically; Healthy first, then diseases alphabetically; within a DATASET x DISEASE, batches by Immune
# proportion, increasing.
l1 <- c("Pallium", "Subpallium", "Mesencephalon", "Choroid plexus")
bt <- unique(pb[, .(batch, DATASET, DISEASE, REGION_L1, REGION_L3)])
reg <- bt[, .N, by = .(DATASET, REGION_L1, REGION_L3)][order(DATASET, -N)]
stopifnot(reg[, sum(N == max(N)) == 1, by = DATASET]$V1, reg$REGION_L1 %in% l1)  # no tie for the most frequent REGION_L3
main <- reg[, .(region_l1 = REGION_L1[1], region = REGION_L3[1], n_regions = .N), by = DATASET]
main[, ds_lab := ifelse(n_regions > 1, paste0(DATASET, "*"), DATASET)]
bt <- merge(merge(bt, main, by = "DATASET"), pb[broad_class == "Immune", .(batch, immune = frac)], by = "batch")
bt[, region := factor(region, levels = unique(main[order(match(region_l1, l1), region)]$region))]
bt[, ds_lab := factor(ds_lab, levels = main[order(DATASET)]$ds_lab)]
bt[, DISEASE := factor(DISEASE, levels = c("Healthy", sort(setdiff(unique(DISEASE), "Healthy"))))]
setorder(bt, region, ds_lab, DISEASE, immune, batch)
pb <- merge(pb[, !"DISEASE"], bt[, .(batch, region, ds_lab, DISEASE)], by = "batch")
pb[, batch := factor(batch, levels = bt$batch)]
cat("\nDATASETs placed under their most frequent REGION_L3:\n")
print(main[order(match(region_l1, l1), region, DATASET), .(region, DATASET, n_regions)], nrows = 50)

p <- ggplot(pb, aes(batch, frac, fill = broad_class)) +
  geom_col(width = 1) +
  ggh4x::facet_nested(~ region + ds_lab + DISEASE, scales = "free_x", space = "free_x",
                      nest_line = element_line(colour = "#c2c2c2"),
                      strip = ggh4x::strip_nested(size = "variable", clip = "off")) +  # strip height per layer; 1-batch panels
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 1, 0.25)) +
  scale_fill_manual(values = cols, name = NULL) +
  labs(x = NULL, y = "Proportion of cells in batch",
       title = sprintf("Cell type composition of %d batches (%s, %d labels in %d broad classes)",
                       uniqueN(pb$batch), lab, nrow(broad), length(cls)),
       subtitle = paste("Panels: REGION_L3 > DATASET > Healthy / disease. Each DATASET is placed under its most frequent REGION_L3",
                        "(* = DATASET also has batches from other REGION_L3).",
                        "One bar per batch; within a panel, bars ordered by Immune proportion, increasing.")) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.y = element_text(colour = "#666666"), axis.title = element_text(colour = "#666666"),
        axis.line = element_line(colour = "#c2c2c2"),
        strip.background = element_blank(), strip.text.x = element_text(angle = 90, hjust = 0, size = 8, colour = "#191919"),
        panel.spacing.x = unit(3, "pt"), legend.position = "bottom", plot.subtitle = element_text(colour = "#666666"))
ggsave(file.path(pdir, "01_composition_broad.png"), p, width = 24, height = 11, dpi = 200, bg = "white")
