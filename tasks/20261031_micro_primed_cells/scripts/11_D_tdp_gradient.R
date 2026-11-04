# 11_D_tdp_gradient.R: plan section 6.1, primed proportion across pTDP-43 groups in ALS_Multi_PNAS_1
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
source("tasks/micro_primed_cells/scripts/utils.R")
source("tasks/micro_primed_cells/scripts/models.R")
out_dir <- res_path("D_tests"); fig_dir <- file.path(task_dir, "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE); dir.create(fig_dir, showWarnings = FALSE)

sp <- fread(res_path("B_scores", "sample_primed_all.csv"))[variant == "main"]
res <- rbindlist(lapply(c("homeo", "homeo_far"), function(l) cbind(layer = l, run_tdp_test(sp[layer == l]))))
print(res)
fwrite(res, file.path(out_dir, "tdp_gradient.csv"))

d <- tdp_groups(sp[layer %in% c("homeo", "homeo_far") & n_cells >= 30])
long <- melt(d, id.vars = c("batch", "layer", "tdp"), measure.vars = c("primed_prop", "C2_prop"),
             variable.name = "measure", value.name = "proportion")
g <- ggplot(long, aes(tdp, proportion)) + geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 1.8) + facet_grid(measure ~ layer, scales = "free_y") +
  labs(x = "pTDP-43 group", y = "proportion") + theme_bw()
ggsave(file.path(fig_dir, "D_tdp_gradient.pdf"), g, width = 7, height = 6)
