# DotPlot of the immune subtypes (mg_level3), drawn from results/tables/subtype_gene_stats.csv.gz of 01_compute.R.
# Genes are grouped in blocks (gene_blocks of config.yaml); each block has a header in the colour of its subtype, and
# each subtype row/column has a numbered colour box, as in the UMAP legend of ../20261125_umap.
# Sourcing this file only loads the table and defines the functions; nothing is written to disk.
#
# In RStudio, with the working directory at the repository root (all paths are relative to it):
#   source("tasks/20261124_micro_manuscript/20261125_dotplot/scripts/plot_dotplot.R")
#   p <- plot_dotplot()                               # genes on x; a ggplot object
#   p <- plot_dotplot("vertical")                     # genes on y
#   p <- plot_dotplot(text_size = 6, dot_max = 2.2)   # see plot_dotplot() for all options
#   p <- plot_dotplot(aspect = 1.3)                   # rows 1.3x taller than the gene spacing
#   p <- plot_dotplot(aspect = NULL)                  # no fixed shape: fills the figure size
#   preview_dotplot(p, width = 183, height = 70)      # view at the final size in mm (RStudio Viewer)
#   save_dotplot(p, "path/to/stem", width = 183, height = 70)   # optional: PDF + PNG at a size in mm

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# Relative to the repository root, which must be the working directory
dot_task_dir <- "tasks/20261124_micro_manuscript/20261125_dotplot"
dot_cfg <- yaml::read_yaml(file.path(dot_task_dir, "config.yaml"))
dot_umap_cfg <- yaml::read_yaml(dot_cfg$umap_config)
dot_stats <- fread(file.path(dot_task_dir, "results", "tables", "subtype_gene_stats.csv.gz"))

dot_pal <- unlist(dot_cfg$subtype_colors)
dot_subtypes <- names(dot_cfg$subtypes)
stopifnot(setequal(names(dot_pal), dot_subtypes), all(names(dot_cfg$gene_blocks) %in% dot_subtypes))
dot_num <- function(st) sub("^C([0-9]+)_.*", "\\1", st)   # C10_Homeo_GPR183 -> "10"

# Display name as a plotmath label: name, then the marker gene in italics (as in the UMAP legend)
dot_name_label <- function(st) {
  ttl <- dot_umap_cfg$subtypes[[st]]
  name <- gsub("'", "\\\\'", ttl[1])
  if (ttl[2] == "") sprintf("'%s'", name) else sprintf("'%s'~italic('%s')", name, ttl[2])
}

# Black or white text, whichever reads better on `col`
dot_text_col <- function(col) {
  rgb <- col2rgb(col) / 255
  ifelse(0.2126 * rgb[1, ] + 0.7152 * rgb[2, ] + 0.0722 * rgb[3, ] > 0.45, "black", "white")
}

# Genes with their block and position along the gene axis (gap between blocks in gene units)
dot_genes <- function(gap = 0.5) {
  blk <- dot_cfg$gene_blocks
  g <- rbindlist(lapply(seq_along(blk), function(i) data.table(block = names(blk)[i], bi = i, gene = blk[[i]])))
  stopifnot(!anyDuplicated(g$gene), all(g$gene %in% dot_stats$gene))
  g[, pos := seq_len(.N) + (bi - 1) * gap]
}

# DotPlot.
#   orientation  "horizontal" (genes on x, subtypes on y) or "vertical" (genes on y, subtypes on x)
#   text_size    gene and subtype labels (pt); box_text_size: numbers in the colour boxes and block headers (pt)
#   legend_text_size: legend text (pt)
#   dot_max      dot size at 100% expressing (ggplot size units; dot area is proportional to %)
#   gap          space between gene blocks (gene units)
#   scale_max    colour scale limits +-scale_max (scaled expression is clipped there)
#   show_names   subtype names next to the colour boxes (FALSE: boxes with numbers only)
#   aspect       grid shape: length of one step on the y axis / one step on the x axis. 1 = square grid;
#                > 1 = steps taller than wide; < 1 = flatter. The panel keeps this shape at any figure size, so
#                extra width or height becomes white margin. NULL = no fixed shape: the panel stretches to fill
#                the figure size given to save_dotplot() / preview_dotplot(). Dots stay round in all cases.
plot_dotplot <- function(orientation = c("horizontal", "vertical"), text_size = 6, box_text_size = 5,
                         legend_text_size = 5.5, dot_max = 2.4, gap = 0.5, scale_max = dot_cfg$scale_max,
                         show_names = TRUE, aspect = 1) {
  orientation <- match.arg(orientation)
  hor <- orientation == "horizontal"
  font <- dot_cfg$font
  g <- dot_genes(gap)
  ns <- length(dot_subtypes)

  # Statistics; z-score of log1p(average expression) per gene across subtypes, clipped
  d <- dot_stats[gene %in% g$gene & subtype %in% dot_subtypes]
  d[, z := as.numeric(scale(log1p(avg_exp))), by = gene]
  d[, z := pmin(pmax(z, -scale_max), scale_max)]
  d <- g[d, on = "gene"][, si := match(subtype, dot_subtypes)]

  # Gene axis g (pos), subtype axis s (si). Horizontal: x = pos, y = ns - si + 1. Vertical: x = si, y = -pos.
  gx <- function(pos) if (hor) pos else -pos
  sx <- function(si) if (hor) ns - si + 1 else si
  d[, `:=`(gpos = gx(pos), spos = sx(si))]
  if (hor) d[, `:=`(x = gpos, y = spos)] else d[, `:=`(x = spos, y = gpos)]

  # Block headers: bar across each block, beyond the last subtype (above in horizontal, right in vertical)
  hd <- g[, .(lo = min(pos) - 0.45, hi = max(pos) + 0.45, mid = mean(pos)), by = .(block, bi)]
  hd[, fill := dot_pal[block]]
  hd[, `:=`(num = dot_num(block), num_col = dot_text_col(fill))]
  hs <- if (hor) ns + 1 else ns + 1   # subtype-axis coordinate of the headers
  # Subtype boxes: one per subtype, before the first gene
  bx <- data.table(subtype = dot_subtypes, si = seq_len(ns))
  bx[, `:=`(spos = sx(si), fill = dot_pal[subtype], num = dot_num(subtype))][, num_col := dot_text_col(fill)]
  bpos <- gx(min(g$pos) - 1)

  p <- ggplot(d) +
    geom_point(aes(x, y, size = pct_exp, colour = z), stroke = 0) +
    scale_size_area(max_size = dot_max, limits = c(0, 100), breaks = unlist(dot_cfg$size_breaks),
                    name = "Cells expressing (%)") +
    scale_colour_gradientn(colours = unlist(dot_cfg$expr_colors), limits = c(-scale_max, scale_max),
                           breaks = c(-scale_max, 0, scale_max), name = "Scaled expression")

  # Block header bars and subtype boxes
  if (hor) {
    p <- p +
      geom_rect(data = hd, aes(xmin = lo, xmax = hi, ymin = hs - 0.4, ymax = hs + 0.4, fill = I(fill))) +
      geom_text(data = hd, aes(mid, hs, label = num, colour = I(num_col)), size = box_text_size / .pt, family = font) +
      geom_tile(data = bx, aes(bpos, spos, fill = I(fill)), width = 0.8, height = 0.8) +
      geom_text(data = bx, aes(bpos, spos, label = num, colour = I(num_col)), size = box_text_size / .pt, family = font)
  } else {
    p <- p +
      geom_rect(data = hd, aes(xmin = hs - 0.5, xmax = hs + 0.5, ymin = -hi, ymax = -lo, fill = I(fill))) +
      geom_text(data = hd, aes(hs, -mid, label = num, colour = I(num_col)), size = box_text_size / .pt, family = font) +
      geom_tile(data = bx, aes(spos, bpos, fill = I(fill)), width = 0.92, height = 0.8) +
      geom_text(data = bx, aes(spos, bpos, label = num, colour = I(num_col)), size = box_text_size / .pt, family = font)
  }

  # Axes: genes in italics; subtype names (plotmath) next to the boxes
  sub_lab <- if (show_names) parse(text = vapply(dot_subtypes, dot_name_label, "")) else rep("", ns)
  gene_breaks <- gx(g$pos)
  if (hor) {
    p <- p +
      scale_x_continuous(breaks = gene_breaks, labels = g$gene, expand = expansion(add = 0.5)) +
      scale_y_continuous(breaks = sx(seq_len(ns)), labels = sub_lab, expand = expansion(add = 0.5))
    gene_axis <- "x"
  } else {
    p <- p +
      scale_y_continuous(breaks = gene_breaks, labels = g$gene, expand = expansion(add = 0.5)) +
      scale_x_continuous(breaks = sx(seq_len(ns)), labels = sub_lab, expand = expansion(add = 0.5), position = "top")
    gene_axis <- "y"
  }

  gene_txt <- function(...) element_text(size = text_size, face = "italic", colour = "black", family = font, ...)
  sub_txt <- function(...) element_text(size = text_size, colour = "black", family = font, ...)
  # Legends: below the plot (horizontal) or right of it (vertical)
  leg_pos <- if (hor) "bottom" else "right"
  bar <- if (hor) list(w = 14, h = 1.6, dir = "horizontal") else list(w = 1.6, h = 12, dir = "vertical")
  coord <- if (is.null(aspect)) coord_cartesian(clip = "off") else coord_fixed(ratio = aspect, clip = "off")
  p + coord +
    guides(colour = guide_colourbar(order = 1, title.position = "top", direction = bar$dir,
                                    theme = theme(legend.key.width = unit(bar$w, "mm"),
                                                  legend.key.height = unit(bar$h, "mm"),
                                                  legend.ticks = element_line(colour = "white", linewidth = 0.2))),
           size = guide_legend(order = 2, title.position = "top", direction = bar$dir,
                               override.aes = list(colour = "grey35"),
                               theme = theme(legend.key.width = unit(2.6, "mm"), legend.key.height = unit(2.6, "mm"),
                                             legend.key.spacing.x = unit(1.5, "mm"),
                                             legend.key.spacing.y = unit(0.3, "mm"),
                                             legend.text = element_text(size = legend_text_size, family = font,
                                                                        margin = margin(l = 0.6, unit = "mm"))))) +
    theme_void(base_family = font) +
    theme(
      axis.text.x = if (gene_axis == "x") gene_txt(angle = 90, hjust = 1, vjust = 0.5, margin = margin(t = 1, unit = "mm"))
                    else sub_txt(angle = 90, hjust = 0, vjust = 0.5, margin = margin(b = 1, unit = "mm")),
      axis.text.y = if (gene_axis == "y") gene_txt(hjust = 1, margin = margin(r = 1, unit = "mm"))
                    else sub_txt(hjust = 1, margin = margin(r = 0.5, unit = "mm")),
      legend.position = leg_pos,
      legend.justification = if (hor) "right" else "top",
      legend.box = if (hor) "horizontal" else "vertical",
      legend.box.just = "left",
      legend.spacing.x = unit(5, "mm"),
      legend.spacing.y = unit(3, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.spacing = unit(if (hor) 1 else 2, "mm"),
      legend.title = element_text(size = legend_text_size, family = font, margin = margin(b = 0.8, unit = "mm")),
      legend.text = element_text(size = legend_text_size, family = font),
      plot.margin = margin(1, 1, 1, 1, "mm")
    )
}

# Optional: PDF and PNG of `p` at width x height mm, written to <stem>.pdf and <stem>.png. Only runs when called.
# The PDF uses cairo_pdf with the figure font as the device default; plotmath labels otherwise embed DejaVu Sans.
save_dotplot <- function(p, stem, width, height) {
  ggsave(paste0(stem, ".pdf"), p, width = width, height = height, units = "mm", device = cairo_pdf,
         family = dot_cfg$font)
  ggsave(paste0(stem, ".png"), p, width = width, height = height, units = "mm", dpi = dot_cfg$png_dpi,
         device = ragg::agg_png, bg = "white")
  invisible(stem)
}

# Preview `p` at its final size (width x height mm) in the RStudio Viewer, without writing to the task folder.
# Text sizes are in pt, so only a preview at the final size shows the real proportions; the Plots pane does not.
# The image is a temporary PNG, shown with a 1 mm grey frame at the figure border (not part of the figure).
preview_dotplot <- function(p, width, height, dpi = 300) {
  png <- tempfile("dotplot_", fileext = ".png")
  ggsave(png, p, width = width, height = height, units = "mm", dpi = dpi, device = ragg::agg_png, bg = "white")
  html <- sub("\\.png$", ".html", png)
  writeLines(sprintf('<html><body style="margin:8px;background:#f4f4f4">
<div style="font:12px sans-serif;margin-bottom:6px">%g x %g mm</div>
<img src="%s" style="max-width:100%%;border:1px solid #999;background:white"></body></html>',
                     width, height, basename(png)), html)
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) rstudioapi::viewer(html)
  else utils::browseURL(html)
  invisible(png)
}
