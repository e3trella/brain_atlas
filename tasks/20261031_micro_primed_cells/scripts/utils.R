# utils.R: helpers shared by the analysis scripts
task_dir <- "tasks/micro_primed_cells"
C2 <- "C2_Lipid_GPNMB"
C1 <- "C1_Homeo_CX3CR1"
HOMEO <- c("C1_Homeo_CX3CR1", "C0_Homeo_LowFeature")

# Plan 2.3: at most n cells per sample x state, all C2 cells kept
downsample_cells <- function(md, n = 200, seed = 20261102) {
  set.seed(seed)
  idx <- split(rownames(md), paste(md$batch, md$mg_level3))
  unlist(lapply(idx, function(x) {
    if (md[x[1], "mg_level3"] == C2 || length(x) <= n) x else sample(x, n)
  }), use.names = FALSE)
}

res_path <- function(...) file.path(task_dir, "results", ...)
