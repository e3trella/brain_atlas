# Summarise T (C5_T_NK_CD8) <-> microglia communication across the 3 downsampling seeds:
# total strength ranking, pathway contributions, consensus L-R pairs, tables and figures.
task_dir <- "tasks/20261104_TandMicro_cellchat"
cc_dir   <- file.path(task_dir, "data", "cellchat")
tab_dir  <- file.path(task_dir, "results", "tables")
fig_dir  <- file.path(task_dir, "results", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

Sys.setenv(OMP_NUM_THREADS = 2)
suppressPackageStartupMessages({ library(CellChat); library(dplyr); library(tidyr); library(ggplot2) })

seeds  <- c(1, 2, 3)
T_grp  <- "C5_T_NK_CD8"
BAM    <- "C8_BAM_LYVE1"
dirs   <- c("T -> microglia", "microglia -> T")
blue   <- "#2a78d6"; gray <- "#a3a29c"; seq_hi <- "#0d366b"
theme_set(theme_classic(base_size = 11) + theme(strip.background = element_blank(),
                                                strip.text = element_text(face = "bold")))

ccs <- lapply(seeds, function(s) readRDS(file.path(cc_dir, sprintf("cellchat_seed%d.rds", s))))
names(ccs) <- seeds
partners <- setdiff(levels(ccs[[1]]@idents), T_grp)

# ---- 1. total count / strength per partner ----
net <- bind_rows(lapply(seeds, function(s) {
  n <- ccs[[as.character(s)]]@net
  bind_rows(
    data.frame(seed = s, direction = dirs[1], partner = partners,
               count = n$count[T_grp, partners], weight = n$weight[T_grp, partners]),
    data.frame(seed = s, direction = dirs[2], partner = partners,
               count = n$count[partners, T_grp], weight = n$weight[partners, T_grp]))
}))
net_sum <- net %>% group_by(direction, partner) %>%
  summarise(count_mean = mean(count), count_sd = sd(count),
            weight_mean = mean(weight), weight_sd = sd(weight), .groups = "drop") %>%
  group_by(direction) %>% mutate(rank_weight = rank(-weight_mean)) %>% ungroup() %>%
  mutate(is_BAM = partner == BAM) %>% arrange(direction, rank_weight)
write.csv(net, file.path(tab_dir, "T_mg_strength_per_seed.csv"), row.names = FALSE)
write.csv(net_sum, file.path(tab_dir, "T_mg_strength_summary.csv"), row.names = FALSE)
print(as.data.frame(net_sum))

plot_rank <- function(df, val, sdv, xlab, file) {
  df <- df %>% mutate(direction = factor(direction, dirs),
                      partner = tidytext_reorder(partner, .data[[val]], direction))
  p <- ggplot(df, aes(.data[[val]], partner, fill = is_BAM)) +
    geom_col(width = 0.7) +
    geom_errorbar(aes(xmin = pmax(.data[[val]] - .data[[sdv]], 0), xmax = .data[[val]] + .data[[sdv]]),
                  width = 0.25, orientation = "y", colour = "#52514e") +
    scale_fill_manual(values = c(`FALSE` = blue, `TRUE` = gray), labels = c("Microglia", "BAM"), name = NULL) +
    scale_y_discrete(labels = function(x) sub("___.*$", "", x)) +
    facet_wrap(~direction, scales = "free") +
    labs(x = xlab, y = NULL, caption = "Bars: mean of 3 downsampling seeds; error bars: SD") +
    theme(legend.position = "top")
  ggsave(file, p, width = 9, height = 4.5)
}
tidytext_reorder <- function(x, by, within) {   # order bars within each facet
  f <- paste(x, within, sep = "___"); factor(f, levels = unique(f[order(by)]))
}
plot_rank(net_sum, "weight_mean", "weight_sd", "Total interaction strength (sum of communication probability)",
          file.path(fig_dir, "fig1a_strength_rank.pdf"))
plot_rank(net_sum, "count_mean", "count_sd", "Number of significant L-R interactions",
          file.path(fig_dir, "fig1b_count_rank.pdf"))

# CellChat circle plots (seed 1) of T-centred strength
cc1 <- ccs[["1"]]
gs  <- as.numeric(table(cc1@idents))
pdf(file.path(fig_dir, "fig1c_circle_seed1.pdf"), width = 12, height = 6)
par(mfrow = c(1, 2), xpd = TRUE)
netVisual_circle(cc1@net$weight, vertex.weight = gs, weight.scale = TRUE, label.edge = FALSE,
                 sources.use = T_grp, targets.use = partners, title.name = "T -> microglia (strength)")
netVisual_circle(cc1@net$weight, vertex.weight = gs, weight.scale = TRUE, label.edge = FALSE,
                 sources.use = partners, targets.use = T_grp, title.name = "microglia -> T (strength)")
dev.off()

# ---- 2. pathway contributions ----
pw <- bind_rows(lapply(seeds, function(s) {
  pr <- ccs[[as.character(s)]]@netP$prob
  bind_rows(lapply(partners, function(p) bind_rows(
    data.frame(seed = s, direction = dirs[1], partner = p, pathway = dimnames(pr)[[3]], prob = pr[T_grp, p, ]),
    data.frame(seed = s, direction = dirs[2], partner = p, pathway = dimnames(pr)[[3]], prob = pr[p, T_grp, ]))))
}))
pw_sum <- pw %>% group_by(direction, partner, pathway) %>%
  summarise(prob_mean = sum(prob) / length(seeds), n_seeds = sum(prob > 0), .groups = "drop") %>%
  filter(prob_mean > 0) %>% arrange(direction, partner, desc(prob_mean))
write.csv(pw_sum, file.path(tab_dir, "T_mg_pathway_summary.csv"), row.names = FALSE)

top_pw <- pw_sum %>% group_by(pathway) %>% summarise(tot = sum(prob_mean)) %>%
  slice_max(tot, n = 25) %>% pull(pathway)
hm <- pw_sum %>% filter(pathway %in% top_pw) %>%
  complete(direction, partner = partners, pathway = top_pw, fill = list(prob_mean = 0)) %>%
  mutate(direction = factor(direction, dirs), pathway = factor(pathway, rev(top_pw)),
         partner = factor(partner, partners))
p <- ggplot(hm, aes(partner, pathway, fill = prob_mean)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  scale_fill_gradient(low = "#f4f8fd", high = seq_hi, name = "Mean\nprobability") +
  facet_wrap(~direction) +
  labs(x = NULL, y = NULL, title = "Top 25 pathways in T <-> microglia communication") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(fig_dir, "fig2_pathway_heatmap.pdf"), p, width = 10, height = 7)

# ---- 3. L-R pairs ----
lr <- bind_rows(lapply(seeds, function(s) {
  subsetCommunication(ccs[[as.character(s)]]) %>%
    filter(xor(source == T_grp, target == T_grp)) %>% mutate(seed = s)
}))
lr_sum <- lr %>%
  mutate(direction = ifelse(source == T_grp, dirs[1], dirs[2]),
         partner = ifelse(source == T_grp, as.character(target), as.character(source))) %>%
  group_by(direction, partner, source, target, interaction_name_2, ligand, receptor, pathway_name, annotation) %>%
  summarise(prob_mean = sum(prob) / length(seeds), pval_max = max(pval), n_seeds = n(), .groups = "drop") %>%
  arrange(direction, partner, desc(prob_mean))
write.csv(lr_sum, file.path(tab_dir, "T_mg_LR_pairs.csv"), row.names = FALSE)

for (d in dirs) {
  top_lr <- lr_sum %>% filter(direction == d, n_seeds == length(seeds)) %>%
    group_by(interaction_name_2) %>% summarise(tot = sum(prob_mean)) %>%
    slice_max(tot, n = 30) %>% pull(interaction_name_2)
  df <- lr_sum %>% filter(direction == d, n_seeds == length(seeds), interaction_name_2 %in% top_lr) %>%
    mutate(interaction_name_2 = factor(interaction_name_2, rev(top_lr)), partner = factor(partner, partners))
  p <- ggplot(df, aes(partner, interaction_name_2, colour = prob_mean)) +
    geom_point(size = 3.5) +
    scale_colour_gradient(low = "#86b6ef", high = seq_hi, name = "Mean\nprobability") +
    scale_x_discrete(drop = FALSE) +
    labs(x = NULL, y = NULL, title = paste0(d, ": top 30 L-R pairs"),
         caption = "Only pairs significant (p < 0.05) in all 3 seeds") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major = element_line(colour = "#ecebe7"))
  ggsave(file.path(fig_dir, sprintf("fig3_LR_bubble_%s.pdf", ifelse(d == dirs[1], "T_to_mg", "mg_to_T"))),
         p, width = 8, height = 8)
}
cat("done\n")
