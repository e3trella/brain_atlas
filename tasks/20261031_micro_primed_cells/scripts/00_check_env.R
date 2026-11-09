# 00_check_env.R: plan section 2.1, check required packages and record versions
source("tasks/20261031_micro_primed_cells/scripts/utils.R")
dir.create(res_path("logs"), recursive = TRUE, showWarnings = FALSE)

pkgs <- c("Seurat", "SeuratObject", "presto", "Signac", "chromVAR", "BSgenome.Hsapiens.UCSC.hg38",
          "EnsDb.Hsapiens.v86", "UCell", "edgeR", "limma", "splines", "data.table", "ggplot2", "patchwork")
ok <- vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
ver <- vapply(pkgs, function(p) if (ok[[p]]) as.character(packageVersion(p)) else NA_character_, character(1))
tab <- data.frame(package = pkgs, installed = ok, version = ver)
print(tab, row.names = FALSE)
cat(if (all(ok)) "\nAll required packages are installed\n" else paste("\nMISSING:", pkgs[!ok], "\n"))

sink(res_path("session_info.txt"))
print(tab, row.names = FALSE)
cat("\n")
print(sessionInfo())
sink()
