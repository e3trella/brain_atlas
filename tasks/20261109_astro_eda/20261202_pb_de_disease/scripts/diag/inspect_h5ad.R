# Structure of the measured RNA h5ad, read with rhdf5 (no matrix is loaded); printed only
suppressPackageStartupMessages({ library(rhdf5); library(data.table) })
f <- "data/processed/Atlas_20260721/merged_rna.h5ad"
ls <- as.data.table(h5ls(f, recursive = 2))
print(ls[!grepl("^/(obs|var)/", group) | otype != "H5I_DATASET" | name %in% c("_index", "categories", "codes")], nrows = 200)

for (side in c("obs", "var")) {
  a <- h5readAttributes(f, side)
  idx <- a[["_index"]]
  nm <- h5read(f, paste0(side, "/", idx))
  cat(sprintf("\n== %s: n = %d, index '%s', head: %s\n", side, length(nm), idx, paste(head(nm, 3), collapse = " | ")))
  cols <- setdiff(h5ls(f, recursive = FALSE, datasetinfo = FALSE)$name, NULL)
  for (cl in setdiff(a[["column-order"]], idx)) {
    p <- paste0(side, "/", cl)
    info <- h5ls(f)[h5ls(f)$group == paste0("/", side) & h5ls(f)$name == cl, ]
    if (info$otype == "H5I_GROUP") {
      cats <- h5read(f, paste0(p, "/categories"))
      cat(sprintf("  %s: categorical, %d levels, e.g. %s\n", cl, length(cats), paste(head(cats, 6), collapse = ", ")))
    } else {
      v <- h5read(f, p)
      if (is.character(v)) cat(sprintf("  %s: chr, %d unique, e.g. %s\n", cl, uniqueN(v), paste(head(unique(v), 4), collapse = ", ")))
      else cat(sprintf("  %s: %s range %s\n", cl, class(v)[1], paste(signif(range(v, na.rm = TRUE), 4), collapse = " - ")))
    }
  }
}
print(h5readAttributes(f, "X"))
d <- h5read(f, "X/data", index = list(1:200000))
cat("X/data first 2e5: range", range(d), " integer-valued:", all(d == round(d)), "\n")
