# Print the recorded Seurat commands (and their key parameters) of the astrocyte object, plus region tables
suppressPackageStartupMessages({ library(Seurat); library(data.table) })
obj <- readRDS(yaml::read_yaml("tasks/20261109_astro_eda/20261109_annotation/config.yaml")$obj)
for (nm in names(obj@commands)) {
  cmd <- obj@commands[[nm]]; p <- cmd@params
  p <- p[!sapply(p, function(x) is.null(x) || length(x) > 20)]
  cat("\n##", nm, "|", format(cmd@time.stamp), "| assay:", cmd@assay.used, "\n")
  cat(paste(names(p), sapply(p, function(x) paste(format(x), collapse = ",")), sep = "=", collapse = "; "), "\n")
}
cat("\nFOXG1 in RNA:", "FOXG1" %in% rownames(obj[["RNA"]]), "| EN1/EN2/OTX2/IRX2/IRX3/PAX3:",
    intersect(c("EN1", "EN2", "OTX2", "IRX2", "IRX3", "PAX3", "LHX2", "EMX2"), rownames(obj[["RNA"]])), "\n")
md <- as.data.table(obj@meta.data)
print(md[, .N, by = .(RL_2, RL_3)])
print(dcast(md[, .N, by = .(RL_2, DISEASE)], DISEASE ~ RL_2, value.var = "N", fill = 0))
print(dcast(md[, .N, by = .(RL_2, DATASET)], DATASET ~ RL_2, value.var = "N", fill = 0))
cat("samples with >1 RL_2:", md[, uniqueN(RL_2), by = batch][V1 > 1, .N], "\n")
