# UMAP of the immune subtypes (mg_level3), drawn from results/tables/umap_cells.csv.gz written by 01_extract_umap.R.
# Layout after the pan-cancer CD8 T-cell UMAP: cluster numbers on the UMAP, short arrows for the UMAP axes, cell count
# in a corner, and a legend on the right with numbered colour boxes grouped under headings (legend_groups of config.yaml).
# Sourcing this file only loads the table and defines the functions; nothing is written to disk.
#
# In RStudio, with the working directory at the repository root (all paths are relative to it):
#   source("tasks/20261124_micro_manuscript/20261125_umap/scripts/plot_umap.R")
#   p <- plot_umap()                                   # UMAP + legend; a patchwork object
#   p <- plot_umap(point_size = 0.15, label_size = 8)  # see plot_umap() for all options
#   p <- plot_umap(show_legend = FALSE)                # UMAP only
#   save_umap(p, "path/to/umap_main", width = 120, height = 52)   # optional: PDF + PNG at a size in mm

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

# Relative to the repository root, which must be the working directory
umap_task_dir <- "tasks/20261124_micro_manuscript/20261125_umap"
umap_cfg <- yaml::read_yaml(file.path(umap_task_dir, "config.yaml"))
umap_data <- fread(file.path(umap_task_dir, "results", "tables", "umap_cells.csv.gz"))

umap_pal <- unlist(umap_cfg$subtype_colors)
umap_lw <- function(pt) pt * 96 / 72.27 / .pt   # line width in pt -> ggplot linewidth
umap_num <- function(st) sub("^C([0-9]+)_.*", "\\1", st)   # C10_Homeo_GPR183 -> "10"

# Display name as a plotmath label: name, then the marker gene in italics
umap_name_label <- function(st) {
  ttl <- umap_cfg$subtypes[[st]]
  name <- gsub("'", "\\\\'", ttl[1])
  if (ttl[2] == "") sprintf("'%s'", name) else sprintf("'%s'~italic('%s')", name, ttl[2])
}

# Black or white text, whichever reads better on `col`
umap_text_col <- function(col) {
  rgb <- col2rgb(col) / 255
  ifelse(0.2126 * rgb[1, ] + 0.7152 * rgb[2, ] + 0.0722 * rgb[3, ] > 0.45, "black", "white")
}

# UMAP panel.
#   point_size   point diameter (ggplot size units); point_alpha: opacity
#   label_size   cluster numbers on the UMAP (pt); text_size: axis arrow labels and cell count (pt)
#   line_pt      axis arrows (pt); arrow_frac: arrow length as a fraction of the UMAP_1 range
#   n_pos        cell count position: "bottomright", "topright", "bottomleft" or "topleft" (NULL = not shown)
#   label_halo   white outline around the cluster numbers; label_repel: let ggrepel move overlapping numbers
umap_panel <- function(point_size = 0.1, point_alpha = 1, label_size = 7, text_size = 6, line_pt = 0.4,
                       arrow_frac = 0.1, n_pos = "bottomright", label_halo = TRUE, label_repel = TRUE) {
  set.seed(umap_cfg$seed)
  d <- umap_data[sample(.N)]   # random drawing order, so no subtype is always on top
  lw <- umap_lw(line_pt)

  # Cluster numbers at the cell closest to the median coordinates of each subtype (always inside the cluster)
  lab <- d[, {
    i <- which.min((UMAP_1 - median(UMAP_1))^2 + (UMAP_2 - median(UMAP_2))^2)
    .(UMAP_1 = UMAP_1[i], UMAP_2 = UMAP_2[i])
  }, by = mg_level3][, label := umap_num(mg_level3)]

  rx <- range(d$UMAP_1); ry <- range(d$UMAP_2)
  len <- arrow_frac * diff(rx)
  x0 <- rx[1] - 0.02 * diff(rx); y0 <- ry[1] - 0.02 * diff(rx)

  p <- ggplot(d, aes(UMAP_1, UMAP_2)) +
    ggrastr::geom_point_rast(aes(colour = mg_level3), size = point_size, stroke = 0, alpha = point_alpha,
                             raster.dpi = umap_cfg$raster_dpi) +
    scale_colour_manual(values = umap_pal, guide = "none") +
    annotate("segment", x = x0, y = y0, xend = x0 + len, yend = y0, linewidth = lw,
             arrow = arrow(length = unit(1.2, "mm"), type = "closed")) +
    annotate("segment", x = x0, y = y0, xend = x0, yend = y0 + len, linewidth = lw,
             arrow = arrow(length = unit(1.2, "mm"), type = "closed")) +
    annotate("text", x = x0, y = y0, label = "UMAP 1", hjust = 0, vjust = 1.6,
             size = text_size / .pt, family = umap_cfg$font) +
    annotate("text", x = x0, y = y0, label = "UMAP 2", hjust = 0, vjust = -0.6, angle = 90,
             size = text_size / .pt, family = umap_cfg$font) +
    coord_equal(clip = "off") +
    theme_void(base_family = umap_cfg$font) +
    theme(plot.margin = margin(1, 1, 3, 3, "mm"))

  halo <- if (label_halo) "white" else NA
  p <- p + ggrepel::geom_text_repel(
    data = lab, aes(label = label), size = label_size / .pt, family = umap_cfg$font,
    bg.color = halo, bg.r = 0.12, seed = umap_cfg$seed, min.segment.length = Inf, max.overlaps = Inf,
    force = if (label_repel) 1 else 0, force_pull = if (label_repel) 1 else 0, box.padding = 0.1, point.size = NA)

  if (!is.null(n_pos)) {
    right <- grepl("right", n_pos); top <- grepl("top", n_pos)
    p <- p + annotate("text", x = if (right) rx[2] else rx[1], y = if (top) ry[2] else ry[1],
                      label = sprintf("%s\n(n = %s)", umap_cfg$cell_label, format(nrow(d), big.mark = ",")),
                      hjust = as.numeric(right), vjust = as.numeric(top), lineheight = 0.95,
                      size = text_size / .pt, family = umap_cfg$font)
  }
  p
}

# Legend panel, drawn in mm (1 coordinate unit = 1 mm at the intended size).
#   text_size    subtype names and group headings (pt); box_text_size: numbers in the boxes (pt)
#   row_mm, box_mm, gap_mm: row height, box side and extra space between groups (mm)
#   head_mm      width reserved for the group headings (mm); label_mm: width reserved for the subtype names (mm)
umap_legend <- function(text_size = 6, box_text_size = 5, row_mm = 3.2, box_mm = 2.6, gap_mm = 1.4,
                        head_mm = 15, label_mm = 30) {
  grp <- umap_cfg$legend_groups
  stopifnot(setequal(unlist(grp), names(umap_cfg$subtypes)))
  rows <- rbindlist(lapply(seq_along(grp), function(i) data.table(group = names(grp)[i], gi = i, mg_level3 = grp[[i]])))
  rows[, y := -((seq_len(.N) - 1) * row_mm + (gi - 1) * gap_mm)]
  rows[, `:=`(num = umap_num(mg_level3), fill = umap_pal[mg_level3],
              label = vapply(mg_level3, umap_name_label, ""))]
  rows[, num_col := umap_text_col(fill)]
  heads <- rows[, .(y = mean(y)), by = group]
  x_box <- head_mm + box_mm / 2

  ggplot(rows) +
    geom_tile(aes(x_box, y, fill = I(fill)), width = box_mm, height = box_mm) +
    geom_text(aes(x_box, y, label = num, colour = I(num_col)), size = box_text_size / .pt, family = umap_cfg$font) +
    geom_text(aes(x_box + box_mm / 2 + 1, y, label = label), parse = TRUE, hjust = 0,
              size = text_size / .pt, family = umap_cfg$font) +
    geom_text(data = heads, aes(head_mm - 1.2, y, label = group), hjust = 1,
              size = text_size / .pt, family = umap_cfg$font) +
    scale_x_continuous(limits = c(0, head_mm + box_mm + 1 + label_mm), expand = c(0, 0)) +
    scale_y_continuous(limits = c(min(rows$y) - row_mm / 2, row_mm / 2), expand = c(0, 0)) +
    coord_fixed(clip = "off") +
    theme_void(base_family = umap_cfg$font) +
    theme(plot.margin = margin(0, 0, 0, 0, "mm"))
}

# UMAP and legend side by side. Arguments of umap_panel() and umap_legend() can be passed in `...`;
# legend_frac is the share of the figure width given to the legend.
plot_umap <- function(show_legend = TRUE, legend_frac = 0.4, ...) {
  args <- list(...)
  pa <- args[intersect(names(args), names(formals(umap_panel)))]
  la <- args[intersect(names(args), names(formals(umap_legend)))]
  unused <- setdiff(names(args), c(names(pa), names(la)))
  if (length(unused)) stop("Unknown argument(s): ", paste(unused, collapse = ", "), call. = FALSE)
  p <- do.call(umap_panel, pa)
  if (!show_legend) return(p)
  p + do.call(umap_legend, la) + plot_layout(widths = c(1 - legend_frac, legend_frac))
}

# Optional: PDF and PNG of `p` at width x height mm, written to <stem>.pdf and <stem>.png. Only runs when called.
# The PDF uses cairo_pdf with the figure font as the device default; plotmath labels otherwise embed DejaVu Sans.
# The point layer is rasterised (raster_dpi of config.yaml); text, arrows and legend stay vector.
save_umap <- function(p, stem, width, height) {
  ggsave(paste0(stem, ".pdf"), p, width = width, height = height, units = "mm", device = cairo_pdf,
         family = umap_cfg$font)
  ggsave(paste0(stem, ".png"), p, width = width, height = height, units = "mm", dpi = umap_cfg$png_dpi,
         device = ragg::agg_png, bg = "white")
  invisible(stem)
}
