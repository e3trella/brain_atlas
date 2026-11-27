# 05b_update_annotation.R: write Mike's decisions of 2026-11-10 into final_level1 / final_level2 and flags
# of the res 0.5 annotation tables (draft columns level1 / level2 are left as they were)
source("src/io.R")
suppressPackageStartupMessages(library(data.table))
td <- task_dir()
noise <- "markers KRT25 HOXC9 HES3 OLIG3 RLN3 CD1C etc. are noise genes (detected in 63% of all cells), not biology"
upd <- list(
  Tel = list(
    final = c("1" = "Homeostatic|Tel_Homeo_GRM3", "7" = "GFAP-high|Tel_GFAPhigh_ID3", "8" = "Stress|Tel_Stress_MT_HGF",
              "12" = "Stress|Tel_Stress_Striatal_MT", "16" = "Homeostatic|Tel_Homeo_NonTelLike",
              "17" = "Reactive|Tel_Reactive_NonTelLike_SERPINA3"),
    flag = c("1" = paste("merged into 0_1_4_6: lower depth than 0 in 141/141 shared samples;", noise),
             "5" = paste("low-depth cells of 3 and 7;", noise),
             "9" = "single dataset; markers NPIPB/NBPF/PHOX2B/OMP are HD_RNA_NC-wide",
             "10" = "highest ribosomal fraction, low depth, neuron/oligo outliers 8%/6%: possibly low quality (kept as GFAP-high, Mike)",
             "13" = "82% snATAC cells (predicted RNA); FOXG1 detected in 17-22%",
             "14" = "single sample: 57% from 12_078_chronic_active_MS_lesion_edge",
             "16" = "single sample: 92% from NIH06 (hippocampus); FOXG1 9%, LHX2 2%; other 4 hippocampal samples are in Tel 3/4/0; check dissection",
             "17" = "single sample: 93% from NIH03 (hippocampus); FOXG1 5%, LHX2 2%; check dissection",
             "18" = "single sample: 45% from 201025_FTLD_234_snRNA-C6 (80% of its astrocytes)",
             "19" = "single sample: 57% from C5227Cd (Healthy caudate, 89% of its astrocytes)")),
  Mid = list(
    final = c("1" = "Homeostatic|Mid_Homeo_TRPM3", "2" = "Homeostatic|Mid_Homeo_TRPM3", "5" = "GFAP-high|Mid_GFAPhigh_DCLK1",
              "7" = "Reactive|Mid_Reactive_ANGPTL4"),
    flag = c("0" = "merged 0_1_2: 0 has lower depth than 1 and 2 in every shared sample",
             "1" = "merged 0_1_2: PD_RNA_MN part; PHOX2B CD1A are dataset-wide genes",
             "2" = "merged 0_1_2: Drug_RNA_NC_1 part",
             "3" = "merged 3_5",
             "5" = "merged 3_5: Drug_RNA_NC_1 part, deeper than 3 in 91% of shared samples",
             "4" = paste("low-depth cells of 0 and 3;", noise),
             "7" = "two samples hold 61% (s_0111, s_0142); hypoxia genes ANGPTL4 HILPDA",
             "9" = "single sample: 97% from GSM7792150_s_0159 (Healthy); disease comparison not informative",
             "10" = "telencephalic cells in the midbrain dissection: FOXG1/LHX2/EMX2 55-64%; 45% and 31% of the astrocytes of M15_control and M11_control (kept as Homeostatic, Mike)",
             "11" = "single sample: 89% from GSM7698212_M17_Opioid")))
for (b in names(upd)) {
  f <- file.path(td, "results", b, "evidence_res0.5", sprintf("annotation_%s_res0.5.csv", b))
  a <- fread(f, colClasses = list(character = "cluster"))
  u <- upd[[b]]
  stopifnot(all(names(u$final) %in% a$cluster), all(names(u$flag) %in% a$cluster))
  i <- match(names(u$final), a$cluster)
  a[i, `:=`(final_level1 = sub("[|].*", "", u$final), final_level2 = sub(".*[|]", "", u$final))]
  a[match(names(u$flag), cluster), flags := u$flag]
  fwrite(a, f)
  print(a[, .(cluster, n_cells, final_level1, final_level2)])
}
