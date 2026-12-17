# Helpers shared by the scripts of this subtask.

# Sample-level variables from the sample sheet (Enrollment == Y), joined by batch.
read_samples <- function(cfg) {
  readxl::read_excel(cfg$sample_sheet, sheet = 1) |>
    dplyr::filter(Enrollment == "Y") |>
    dplyr::select(batch, DATASET, DISEASE, REGION_L3)
}

# Contrasts from a one-row-per-sample table (DATASET, DISEASE, REGION_L3): one per disease plus "Any" (all diseases pooled).
# status = Healthy / Disease; stratum = DATASET | REGION_L3; strata without both groups are dropped.
contrast_sets <- function(d, cfg) {
  diseases <- sort(setdiff(unique(d$DISEASE), cfg$control))
  sets <- c(setNames(as.list(diseases), diseases), list(Any = diseases))
  purrr::imap(sets, \(dis, nm) {
    x <- d |>
      dplyr::filter(DISEASE %in% c(cfg$control, dis)) |>
      dplyr::mutate(status = factor(ifelse(DISEASE == cfg$control, "Healthy", "Disease"), c("Healthy", "Disease")),
                    stratum = paste(DATASET, REGION_L3, sep = "|")) |>
      dplyr::filter(dplyr::n_distinct(status) == 2, .by = stratum)
    n <- table(x$status)
    list(name = nm, data = x, n_healthy = n[["Healthy"]], n_disease = n[["Disease"]],
         datasets = sort(unique(x$DATASET)), ok = min(n) >= cfg$min_samples_per_arm)
  })
}

contrast_table <- function(cs) {
  purrr::map_dfr(cs, \(c) tibble::tibble(contrast = c$name, n_healthy = c$n_healthy, n_disease = c$n_disease,
                                         n_datasets = length(c$datasets), datasets = paste(c$datasets, collapse = ";"),
                                         tested = c$ok))
}

# Main fit plus leave-one-dataset-out (LODO) refits. fit_fun(data) returns a one-row tibble with est, se, p.
fit_lodo <- function(x, fit_fun) {
  main <- fit_fun(x)
  ds <- unique(x$DATASET)
  lodo <- NULL
  if (length(ds) > 1) {
    lodo <- purrr::map_dfr(ds, \(dd) {
      y <- dplyr::filter(x, DATASET != dd)
      if (min(table(y$status)) < 2) return(NULL)
      tryCatch(fit_fun(y), error = function(e) NULL)
    })
  }
  has <- !is.null(lodo) && nrow(lodo) > 0
  dplyr::mutate(main, n_datasets = length(ds),
                lodo_max_p = if (has) max(lodo$p) else NA_real_,
                lodo_sign_flips = if (has) sum(sign(lodo$est) != sign(main$est)) else NA_integer_)
}

# Formula with the stratum term only when there is more than one stratum.
strat_formula <- function(lhs, x, extra = NULL) {
  rhs <- c(if (dplyr::n_distinct(x$stratum) > 1) "stratum", extra, "status")
  as.formula(paste(lhs, "~", paste(rhs, collapse = " + ")), env = parent.frame())
}

# Rows of a CSR h5ad (cells) -> cells x genes dgCMatrix; runs of consecutive rows are read in one call.
read_h5ad_rows <- function(path, rows, cell_names) {
  feat <- as.character(rhdf5::h5read(path, "var/_index"))
  indptr <- rhdf5::h5read(path, "X/indptr", bit64conversion = "double")
  run <- cumsum(c(1, diff(rows) != 1))
  fid <- rhdf5::H5Fopen(path, flags = "H5F_ACC_RDONLY"); on.exit(rhdf5::H5Fclose(fid))
  i_l <- list(); j_l <- list(); x_l <- list()
  for (k in unique(run)) {
    rr <- rows[run == k]
    a <- indptr[rr[1]]; b <- indptr[rr[length(rr)] + 1]
    if (b == a) next
    j_l[[k]] <- rhdf5::h5read(fid, "X/indices", start = a + 1, count = b - a) + 1
    x_l[[k]] <- rhdf5::h5read(fid, "X/data", start = a + 1, count = b - a)
    i_l[[k]] <- rep(match(rr, rows), diff(indptr[c(rr, rr[length(rr)] + 1)]))
  }
  Matrix::sparseMatrix(i = unlist(i_l), j = as.numeric(unlist(j_l)), x = as.numeric(unlist(x_l)),
                       dims = c(length(rows), length(feat)), dimnames = list(cell_names, feat))
}
