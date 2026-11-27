# Standard UMAP figure and a palette preview, drawn with the functions of plot_umap.R.
#   plots/umap_subtypes.pdf/png    UMAP + grouped legend
#   plots/palette_preview.png      subtype palette next to the shared disease palette
#
# Run (needs the table of 01): Rscript tasks/20261124_micro_manuscript/20261125_umap/scripts/02_plot_umap.R

source("src/io.R")
source(file.path(task_dir(), "scripts", "plot_umap.R"))
plot_dir <- file.path(task_dir(), "results", "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

size <- unlist(umap_cfg$size_mm)
save_umap(plot_umap(), file.path(plot_dir, "umap_subtypes"), size[1], size[2])

# Palette preview: subtype colours (top) and disease colours (bottom)
pal <- rbind(
  data.table(set = "Subtypes", name = umap_num(names(umap_pal)), col = unname(umap_pal)),
  data.table(set = "Diseases", name = names(umap_cfg$disease_colors), col = unname(unlist(umap_cfg$disease_colors)))
)
pal[, x := seq_len(.N), by = set][, set := factor(set, c("Subtypes", "Diseases"))]
pp <- ggplot(pal, aes(x, set, fill = I(col))) +
  geom_tile(width = 0.95, height = 0.9) +
  geom_text(aes(label = name, colour = I(umap_text_col(col))), size = 6 / .pt, family = umap_cfg$font) +
  scale_y_discrete(limits = rev) +
  theme_void(base_family = umap_cfg$font) +
  theme(axis.text.y = element_text(size = 7, hjust = 1, margin = margin(r = 2, unit = "mm")))
ggsave(file.path(plot_dir, "palette_preview.png"), pp, width = 120, height = 20, units = "mm", dpi = 300,
       device = ragg::agg_png, bg = "white")
