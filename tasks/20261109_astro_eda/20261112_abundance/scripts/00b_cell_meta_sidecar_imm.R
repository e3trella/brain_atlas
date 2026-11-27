# 00b_cell_meta_sidecar_imm.R [overwrite]: complete corrected meta.data of the microglia + T object, saved next to it
# (Mike, 2026-11-13). Same rules as 00_cell_meta_sidecar.R: sample-level columns from the sample sheet, the RL columns,
# SUB_REGION_PRECISE, PATH and TITLE dropped, all other columns of the object's meta.data kept (from 00a_imm_meta_extract.R).
# GROUP is recomputed because it is derived from DISEASE: AGE_GROUP for Healthy samples, DISEASE otherwise.
source("src/io.R")
suppressPackageStartupMessages(library(data.table))
cfg <- read_config(); td <- task_dir(); setDTthreads(cfg$threads)
if (file.exists(cfg$imm_cell_meta_sidecar) && !identical(commandArgs(TRUE)[1], "overwrite")) stop("already exists; pass 'overwrite' to replace: ", cfg$imm_cell_meta_sidecar)

sample_cols <- c("DATASET", "PUBLICATION", "DATA_MODALITY", "CELL_SORTING", "CELL_COUNT", "Enrollment", "DISEASE", "AGE", "Gender", "WG_TYPE",
                 "REGION_L1", "REGION_L2", "REGION_L3", "REGION_L4")
drop_cols <- c("RL_4", "RL3_2", "RL3_1", "RL_3", "RL_2", "SUB_REGION_PRECISE", "PATH", "TITLE")

xs <- as.data.table(readxl::read_excel(cfg$sample_sheet, sheet = 1, guess_max = 5000))[Enrollment == "Y"]
stopifnot(!anyDuplicated(xs$DONOR_ID))
xs[, AGE := as.numeric(AGE)]
md <- readRDS(file.path(td, "results", "imm_meta_raw.rds"))   # cells in the order of the object
stopifnot(!anyDuplicated(md$cell), all(md$batch %in% xs$DONOR_ID), all(drop_cols %in% names(md)))
dlev <- intersect(levels(md$DISEASE), xs$DISEASE)             # order of the object, without levels that no longer exist (TDP)
glev <- c(levels(md$AGE_GROUP), setdiff(dlev, "Healthy"))
stopifnot(all(md$GROUP == fifelse(md$DISEASE == "Healthy", as.character(md$AGE_GROUP), as.character(md$DISEASE))))  # rule holds in the object

out <- cbind(md[, !c(sample_cols, drop_cols, "GROUP"), with = FALSE], xs[match(md$batch, DONOR_ID), ..sample_cols])
stopifnot(!anyNA(out[, ..sample_cols]), all(out$AGE == md$AGE), all(out$DISEASE %in% dlev))
out[, DISEASE := factor(DISEASE, levels = dlev)]
out[, GROUP := factor(fifelse(DISEASE == "Healthy", as.character(AGE_GROUP), as.character(DISEASE)), levels = glev)]
stopifnot(!anyNA(out$GROUP))
saveRDS(out, cfg$imm_cell_meta_sidecar)
cat(nrow(out), "cells,", uniqueN(out$batch), "samples,", ncol(out), "columns ->", cfg$imm_cell_meta_sidecar, "\n"); print(names(out))
cat("samples with a changed GROUP:\n")
print(unique(data.table(batch = md$batch, GROUP_old = md$GROUP, GROUP_new = out$GROUP)[as.character(GROUP_old) != as.character(GROUP_new)]))
print(out[, .(samples = uniqueN(batch), cells = .N), by = DISEASE][order(DISEASE)])
