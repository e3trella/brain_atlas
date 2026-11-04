# 00_check_env.R: check required packages and record versions
task_dir <- "tasks/micro_primed_cells"
dir.create(file.path(task_dir, "results", "logs"), recursive = TRUE, showWarnings = FALSE)

pkgs <- c("Seurat", "SeuratObject", "Signac", "chromVAR", "motifmatchr", "JASPAR2020", "JASPAR2022",
          "TFBSTools", "BSgenome.Hsapiens.UCSC.hg38", "EnsDb.Hsapiens.v86", "UCell", "edgeR", "limma",
          "splines", "data.table", "ggplot2", "patchwork", "lme4", "SummarizedExperiment",
          "GenomicRanges", "Matrix", "RANN", "BiocParallel")
ok <- vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
ver <- vapply(pkgs, function(p) if (ok[[p]]) as.character(packageVersion(p)) else NA_character_, character(1))
print(data.frame(package = pkgs, installed = ok, version = ver), row.names = FALSE)

# Only one JASPAR release is needed
missing <- setdiff(pkgs[!ok], if (any(ok[c("JASPAR2020", "JASPAR2022")])) c("JASPAR2020", "JASPAR2022"))
if (length(missing)) cat("\nMISSING:", missing, "\n") else cat("\nAll required packages are installed\n")

sink(file.path(task_dir, "results", "session_info.txt"))
cat("Package check:\n")
print(data.frame(package = pkgs, installed = ok, version = ver), row.names = FALSE)
cat("\n")
print(sessionInfo())
sink()
