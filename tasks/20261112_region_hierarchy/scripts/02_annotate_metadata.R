# Add REGION_L1-L4 from results/region_map.tsv to the sample sheet, for enrolled samples only.
# Run after 01_region_map.R: Rscript tasks/20261112_region_hierarchy/scripts/02_annotate_metadata.R
suppressMessages(library(dplyr))
source("src/io.R")

cfg <- read_config()
out_dir <- file.path(task_dir(), "results")
region_cols <- paste0("REGION_L", 1:4)

meta <- readxl::read_excel(cfg$metadata, sheet = cfg$sheet, guess_max = 10000)
map <- readr::read_tsv(file.path(out_dir, "region_map.tsv"), show_col_types = FALSE)

# Rows that are not enrolled keep NA in the new columns: the mapping was defined on enrolled samples only
enrolled <- !is.na(meta[[cfg$enroll_col]]) & meta[[cfg$enroll_col]] == cfg$enroll_value
idx <- match(meta[[cfg$source_col]], map$SUB_REGION_PRECISE)
idx[!enrolled] <- NA
stopifnot(!anyNA(idx[enrolled]))

out <- bind_cols(meta, map[idx, region_cols]) |>
  relocate(all_of(region_cols), .after = all_of(cfg$source_col))

stem <- sub("\\.xlsx$", "_region", basename(cfg$metadata))
readr::write_tsv(out, file.path(out_dir, paste0(stem, ".tsv")), na = "")

# The xlsx copy keeps the other sheets of the workbook; written only if writexl is installed
if (requireNamespace("writexl", quietly = TRUE)) {
  sheets <- readxl::excel_sheets(cfg$metadata)
  book <- lapply(setNames(sheets, sheets), function(s) readxl::read_excel(cfg$metadata, sheet = s, guess_max = 10000))
  book[[cfg$sheet]] <- out
  writexl::write_xlsx(book, file.path(out_dir, paste0(stem, ".xlsx")))
} else {
  message("writexl is not installed: wrote the TSV only")
}

cat("rows:", nrow(out), " enrolled:", sum(enrolled), " columns:", ncol(out), "\n")
print(as.data.frame(count(out[enrolled, ], REGION_L1, REGION_L2)), right = FALSE)
cat("non-enrolled rows with a region:", sum(!is.na(out$REGION_L1[!enrolled])), "\n")
