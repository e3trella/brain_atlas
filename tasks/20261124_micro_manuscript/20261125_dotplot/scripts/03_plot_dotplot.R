# Standard DotPlot figures, drawn with the functions of plot_dotplot.R, and the plotted values as a table.
#   plots/dotplot_horizontal.pdf/png   genes on x (double column)
#   plots/dotplot_vertical.pdf/png     genes on y (single column)
#   tables/dotplot_values.csv          gene, block, subtype, % expressing, average and scaled expression
#
# Run (needs the tables of 01): Rscript tasks/20261124_micro_manuscript/20261125_dotplot/scripts/03_plot_dotplot.R

source("src/io.R")
source(file.path(task_dir(), "scripts", "plot_dotplot.R"))
plot_dir <- file.path(task_dir(), "results", "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

p <- plot_dotplot("horizontal")
size <- unlist(dot_cfg$size_horizontal_mm)
save_dotplot(p, file.path(plot_dir, "dotplot_horizontal"), size[1], size[2])

size <- unlist(dot_cfg$size_vertical_mm)
save_dotplot(plot_dotplot("vertical"), file.path(plot_dir, "dotplot_vertical"), size[1], size[2])

v <- as.data.table(p$data)[, .(block, gene, subtype, n_cells, pct_exp, avg_exp, scaled_exp = z)]
fwrite(v[order(match(block, names(dot_cfg$gene_blocks)), match(gene, unlist(dot_cfg$gene_blocks)),
               match(subtype, dot_subtypes))],
       file.path(task_dir(), "results", "tables", "dotplot_values.csv"))
