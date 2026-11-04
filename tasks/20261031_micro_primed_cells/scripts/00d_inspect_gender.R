# 00d_inspect_gender.R: locate samples whose Gender is the string "NA"
md <- readRDS("data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds")@meta.data
cat("Gender class:", class(md$Gender), "| true NA:", sum(is.na(md$Gender)), "| string 'NA':", sum(md$Gender == "NA", na.rm = TRUE), "\n")
s <- unique(md[, c("batch", "DATASET", "DISEASE", "Gender")])
cat("\nSamples by DATASET x Gender:\n"); print(as.data.frame.matrix(table(s$DATASET, s$Gender)))
cat("\nSamples with Gender 'NA' by DATASET x DISEASE:\n"); print(table(s$DATASET[s$Gender == "NA"], s$DISEASE[s$Gender == "NA"]))
cat("\nSUB_REGION_PRECISE samples per DATASET:\n")
r <- unique(md[, c("batch", "DATASET", "SUB_REGION_PRECISE")])
cat("Batches with >1 region:", sum(table(r$batch) > 1), "\n")
print(tapply(r$SUB_REGION_PRECISE, r$DATASET, function(x) paste(names(table(x)), table(x), sep = ":", collapse = ", ")))
