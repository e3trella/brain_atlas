# Proportion box plots, drawn from the tables written by 01_prop_boxplot.R (sample_proportions.csv,
# kruskal_wallis.csv). The p-values are those of 01 (Kruskal-Wallis over all 14 groups, BH over the 12 subtypes);
# they do not change with the subtypes or the size chosen here.
# A subtype can be given by its full mg_level3 name (C2_Lipid_GPNMB) or its cluster number (C2).
# Sourcing this file only loads the tables and defines the functions; nothing is written to disk.
#
# In RStudio, with the working directory at the repository root (all paths are relative to it):
#   source("tasks/20261124_micro_manuscript/20261124_prop_boxplot/scripts/plot_prop.R")
#   prop_subtypes()                                      # available subtypes
#   p <- plot_prop("C2")                                 # one subtype; a ggplot object
#   p                                                    # show it in the Plots pane
#   p <- plot_prop(c("C9", "C10", "C6"), ncol = 3)       # several subtypes in one figure
#   p <- plot_prop("C2", text_size = 7, point_size = 0.8, box_width = 0.5)   # see plot_prop() for all options
#   p + theme(...)                                       # any further ggplot change
# Optional, to write a file yourself at an exact size (mm), with the font embedded in the PDF:
#   save_prop(p, "path/to/C2_main", width = 89, height = 62)   # writes C2_main.pdf and C2_main.png

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

# Relative to the repository root, which must be the working directory
prop_task_dir <- "tasks/20261124_micro_manuscript/20261124_prop_boxplot"
prop_cfg <- yaml::read_yaml(file.path(prop_task_dir, "config.yaml"))
prop_data <- fread(file.path(prop_task_dir, "results", "tables", "sample_proportions.csv"))
prop_stats <- fread(file.path(prop_task_dir, "results", "tables", "kruskal_wallis.csv"))

prop_pal <- c(unlist(prop_cfg$disease_colors), unlist(prop_cfg$healthy_age_colors))
prop_y_breaks <- as.numeric(unlist(prop_cfg$y_breaks))
# Square-root y axis that also accepts the small negative lower limit used as padding below 0
prop_sqrt_signed <- scales::new_transform("sqrt_signed", function(x) sign(x) * sqrt(abs(x)), function(x) sign(x) * x^2)
prop_lw <- function(pt) pt * 96 / 72.27 / .pt   # line width in pt -> ggplot linewidth

prop_subtypes <- function() names(prop_cfg$subtypes)

# Full mg_level3 names for full names or cluster numbers ("C2")
prop_resolve <- function(query) {
  all <- prop_subtypes()
  hit <- vapply(query, function(q) {
    h <- all[all == q | sub("_.*", "", all) == q]
    if (length(h) != 1) stop("Unknown subtype: ", q, "\nAvailable: ", paste(all, collapse = ", "), call. = FALSE)
    h
  }, "")
  unname(hit)
}

# Adjusted p-value as a plotmath label: 2 significant digits, a x 10^b below 0.001
prop_p_label <- function(p) {
  if (p >= 0.001) return(sprintf("italic(P)[adj]=='%s'", formatC(signif(p, 2), format = "fg", digits = 2)))
  e <- floor(log10(p)); b <- round(p / 10^e, 1)
  if (b >= 10) { b <- b / 10; e <- e + 1 }
  # literal multiplication sign: plotmath %*% is drawn from the Symbol font, not the figure font
  sprintf("italic(P)[adj]=='%s × '*10^%d", formatC(b, format = "f", digits = 1), e)
}

# One panel per subtype; several subtypes are combined with patchwork in `ncol` columns.
#   text_size    axis text, axis titles and p-value (pt); title_size: panel title (pt)
#   line_pt      axis lines, ticks, box outlines and dashed line (pt)
#   point_size   point diameter (ggplot size units); point_alpha, box_alpha: opacity
#   box_width, jitter_width: in units of the distance between x-axis groups
#   top_pad      space above the highest point, as a fraction of the square-root axis (room for the p-value)
#   show_title, show_p, show_ylab: set FALSE to leave out these elements
#   x_order      "median": Healthy age groups left, diseases by increasing median in each panel;
#                "fixed": group_order of config.yaml in every panel
plot_prop <- function(subtypes, ncol = min(3, length(subtypes)), x_order = c("median", "fixed"),
                      text_size = 6, title_size = 7, line_pt = 0.4,
                      point_size = 0.6, point_alpha = 0.85, box_width = 0.65, box_alpha = 0.35, jitter_width = 0.2,
                      top_pad = 0.18, show_title = TRUE, show_p = TRUE, show_ylab = TRUE) {
  subtypes <- prop_resolve(subtypes)
  x_order <- match.arg(x_order)
  lw <- prop_lw(line_pt)

  one <- function(st) {
    d <- prop_data[mg_level3 == st]
    s <- prop_stats[mg_level3 == st]
    if (x_order == "median") {
      # Healthy age groups on the left in age order; diseases by increasing median within this panel
      healthy <- unique(unname(unlist(prop_cfg$healthy_age_groups)))
      dis <- d[!group %in% healthy, .(med = median(prop)), by = group][order(med), group]
      d[, group := factor(group, levels = c(healthy, dis))]
    } else {
      d[, group := factor(group, levels = prop_cfg$group_order)]
    }
    ttl <- prop_cfg$subtypes[[st]]
    title <- if (!show_title) NULL else if (ttl[2] == "") ttl[1] else bquote(.(ttl[1]) ~ italic(.(ttl[2])))
    # y range: 3% padding below 0 and top_pad above the maximum, on the square-root scale
    top <- max(d$prop)
    ylim <- c(-0.03^2 * top, (1 + top_pad)^2 * top)
    brk <- prop_y_breaks[seq_len(which(prop_y_breaks >= top)[1])]

    p <- ggplot(d, aes(group, prop, colour = group, fill = group)) +
      geom_hline(yintercept = s$ref_median, linetype = "dashed", linewidth = lw, colour = "black") +
      geom_boxplot(width = box_width, alpha = box_alpha, outlier.shape = NA, linewidth = lw) +
      geom_point(position = position_jitter(width = jitter_width, height = 0, seed = prop_cfg$seed),
                 size = point_size, stroke = 0, alpha = point_alpha) +
      scale_colour_manual(values = prop_pal, guide = "none") +
      scale_fill_manual(values = prop_pal, guide = "none") +
      # Square-root y axis, applied after the box statistics, which stay on the raw proportions
      scale_y_continuous(breaks = brk, labels = as.character, expand = c(0, 0)) +   # padding is set by ylim
      coord_transform(y = prop_sqrt_signed, ylim = ylim) +
      labs(x = NULL, y = if (show_ylab) paste("Proportion of", s$population) else NULL, title = title) +
      theme_classic(base_size = text_size, base_family = prop_cfg$font, base_line_size = lw) +
      theme(axis.text = element_text(size = text_size, colour = "black"),
            axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
            axis.title = element_text(size = text_size, colour = "black"),
            axis.line = element_line(linewidth = lw, colour = "black"),
            axis.ticks = element_line(linewidth = lw, colour = "black"),
            axis.ticks.length = unit(0.8, "mm"),
            plot.title = element_text(size = title_size, hjust = 0.5, margin = margin(b = 1.5, unit = "mm")),
            plot.margin = margin(1.5, 1.5, 1.5, 1.5, "mm"))
    if (show_p) p <- p + annotate("text", x = 0.6, y = Inf, label = prop_p_label(s$padj), parse = TRUE,
                                  hjust = 0, vjust = 1.3, size = text_size / .pt, family = prop_cfg$font)
    p
  }

  plots <- lapply(subtypes, one)
  if (length(plots) == 1) plots[[1]] else wrap_plots(plots, ncol = ncol)
}

# Optional: PDF and PNG of `p` at width x height mm, written to <stem>.pdf and <stem>.png. Only runs when called.
# The PDF uses cairo_pdf with the figure font as the device default; plotmath labels otherwise embed DejaVu Sans.
save_prop <- function(p, stem, width, height) {
  ggsave(paste0(stem, ".pdf"), p, width = width, height = height, units = "mm", device = cairo_pdf,
         family = prop_cfg$font)
  ggsave(paste0(stem, ".png"), p, width = width, height = height, units = "mm", dpi = prop_cfg$png_dpi,
         device = ragg::agg_png, bg = "white")
  invisible(stem)
}
