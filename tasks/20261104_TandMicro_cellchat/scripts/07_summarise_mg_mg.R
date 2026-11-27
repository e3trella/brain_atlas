# Communication among the 11 microglia subtypes + BAM (C8), extracted from the 3 downsampling seeds of
# 02_run_cellchat.R (all mg_level3 groups incl. T were in that run; T is dropped here, no re-run).
# Outputs: strength/count matrices, sender/receiver roles, pathway roles, consensus L-R pairs.
task_dir <- "tasks/20261104_TandMicro_cellchat"
cc_dir   <- file.path(task_dir, "data", "cellchat")
tab_dir  <- file.path(task_dir, "results", "tables", "mg_mg")
fig_dir  <- file.path(task_dir, "results", "figures", "mg_mg")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

Sys.setenv(OMP_NUM_THREADS = 2)
suppressPackageStartupMessages({ library(CellChat); library(dplyr); library(tidyr); library(ggplot2) })

seeds  <- c(1, 2, 3)
groups <- c("C0_Homeo_LowFeature", "C1_Homeo_CX3CR1", "C9_Homeo_PCDH9", "C10_Homeo_GPR183",
            "C2_Lipid_GPNMB", "C3_Inflam_TMEM163", "C7_Inflam_IL1B", "C4_Ribo_MHC", "C6_Stress_HSP",
            "C11_IRF4_striatum", "C12_Prolif_MKI67", "C8_BAM_LYVE1")
roles  <- c("Outgoing (sender)", "Incoming (receiver)")
seq_lo <- "#f4f8fd"; seq_hi <- "#0d366b"; blue <- "#2a78d6"; gray <- "#a3a29c"
theme_set(theme_classic(base_size = 11) + theme(strip.background = element_blank(),
                                                strip.text = element_text(face = "bold")))

ccs <- lapply(seeds, function(s) readRDS(file.path(cc_dir, sprintf("cellchat_seed%d.rds", s))))
names(ccs) <- seeds
stopifnot(all(groups %in% levels(ccs[[1]]@idents)))

# ---- 1. strength / count between groups ----
mat_long <- function(m, s) as.data.frame(as.table(m[groups, groups])) %>%
  setNames(c("source", "target", "value")) %>% mutate(seed = s)
net <- bind_rows(lapply(seeds, function(s) {
  n <- ccs[[as.character(s)]]@net
  full_join(mat_long(n$weight, s) %>% rename(weight = value),
            mat_long(n$count, s) %>% rename(count = value), by = c("source", "target", "seed"))
}))
net_sum <- net %>% group_by(source, target) %>%
  summarise(weight_mean = mean(weight), weight_sd = sd(weight),
            count_mean = mean(count), count_sd = sd(count), .groups = "drop") %>%
  mutate(source = factor(source, groups), target = factor(target, groups)) %>% arrange(desc(weight_mean))
write.csv(net_sum, file.path(tab_dir, "mg_strength_pairs.csv"), row.names = FALSE)

heat <- function(df, val, lab_fmt, name, title, file) {
  p <- ggplot(df, aes(target, source, fill = .data[[val]])) +
    geom_tile(colour = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf(lab_fmt, .data[[val]]),
                  colour = .data[[val]] > 0.6 * max(.data[[val]])), size = 2.6, show.legend = FALSE) +
    scale_colour_manual(values = c(`FALSE` = "#0b0b0b", `TRUE` = "white")) +
    scale_fill_gradient(low = seq_lo, high = seq_hi, name = name) +
    scale_y_discrete(limits = rev(groups)) + scale_x_discrete(limits = groups) +
    labs(x = "Target (receiver)", y = "Source (sender)", title = title,
         caption = "Mean of 3 downsampling seeds (<= 3000 cells per group)") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file, p, width = 8.5, height = 7)
}
heat(net_sum, "weight_mean", "%.2f", "Interaction\nstrength", "Interaction strength between microglia subtypes and BAM",
     file.path(fig_dir, "mg_fig1a_strength_heatmap.pdf"))
heat(net_sum, "count_mean", "%.0f", "Number of\nL-R pairs", "Number of significant L-R pairs",
     file.path(fig_dir, "mg_fig1b_count_heatmap.pdf"))

# circle plot, seed 1
cc1 <- ccs[["1"]]
w1  <- cc1@net$weight[groups, groups]
pdf(file.path(fig_dir, "mg_fig1c_circle_seed1.pdf"), width = 8, height = 8)
netVisual_circle(w1, vertex.weight = as.numeric(table(cc1@idents)[groups]), weight.scale = TRUE,
                 label.edge = FALSE, title.name = "Interaction strength (seed 1)")
dev.off()

# ---- 2. sender / receiver role of each group ----
role <- bind_rows(
  net %>% group_by(seed, group = source) %>%
    summarise(total = sum(weight), non_self = sum(weight[source != target]), .groups = "drop") %>% mutate(role = roles[1]),
  net %>% group_by(seed, group = target) %>%
    summarise(total = sum(weight), non_self = sum(weight[source != target]), .groups = "drop") %>% mutate(role = roles[2])) %>%
  group_by(role, group) %>%
  summarise(total_mean = mean(total), total_sd = sd(total), non_self_mean = mean(non_self), .groups = "drop") %>%
  mutate(self = total_mean - non_self_mean)
write.csv(role, file.path(tab_dir, "mg_sender_receiver_role.csv"), row.names = FALSE)
print(as.data.frame(role %>% arrange(role, desc(total_mean)) %>% mutate(across(where(is.numeric), ~round(.x, 3)))))

rd <- role %>% select(role, group, total_mean, total_sd, `Other groups` = non_self_mean, `Self (autocrine)` = self) %>%
  pivot_longer(c(`Other groups`, `Self (autocrine)`), names_to = "part", values_to = "w") %>%
  mutate(role = factor(role, roles), group = factor(group, rev(groups)),
         part = factor(part, c("Self (autocrine)", "Other groups")))
p <- ggplot(rd, aes(w, group, fill = part)) +
  geom_col(width = 0.7) +
  geom_errorbar(data = distinct(rd, role, group, total_mean, total_sd),
                aes(y = group, xmin =pmax(total_mean - total_sd, 0), xmax = total_mean + total_sd),
                inherit.aes = FALSE, width = 0.25, orientation = "y", colour = "#52514e") +
  scale_fill_manual(values = c(`Other groups` = blue, `Self (autocrine)` = gray), name = NULL) +
  facet_wrap(~role, scales = "free_x") +
  labs(x = "Total interaction strength", y = NULL,
       caption = "Bars: mean of 3 seeds; error bars: SD of the total") +
  theme(legend.position = "top")
ggsave(file.path(fig_dir, "mg_fig2_sender_receiver.pdf"), p, width = 9, height = 5)

# ---- 3. pathways: outgoing / incoming probability per group ----
pw <- bind_rows(lapply(seeds, function(s) {
  pr <- ccs[[as.character(s)]]@netP$prob[groups, groups, , drop = FALSE]
  as.data.frame(as.table(pr)) %>% setNames(c("source", "target", "pathway", "prob")) %>%
    filter(prob > 0) %>% mutate(seed = s)
}))
pw_pair <- pw %>% group_by(source, target, pathway) %>%
  summarise(prob_mean = sum(prob) / length(seeds), n_seeds = n(), .groups = "drop") %>% arrange(desc(prob_mean))
write.csv(pw_pair, file.path(tab_dir, "mg_pathway_pairs.csv"), row.names = FALSE)
pw_role <- bind_rows(
  pw_pair %>% group_by(group = source, pathway) %>% summarise(prob = sum(prob_mean), .groups = "drop") %>% mutate(role = roles[1]),
  pw_pair %>% group_by(group = target, pathway) %>% summarise(prob = sum(prob_mean), .groups = "drop") %>% mutate(role = roles[2]))
write.csv(pw_role, file.path(tab_dir, "mg_pathway_role.csv"), row.names = FALSE)

top_pw <- pw_pair %>% group_by(pathway) %>% summarise(tot = sum(prob_mean)) %>%
  slice_max(tot, n = 25) %>% pull(pathway) %>% as.character()
hm <- pw_role %>% filter(pathway %in% top_pw) %>%
  complete(role = roles, group = groups, pathway = top_pw, fill = list(prob = 0)) %>%
  group_by(role, pathway) %>% mutate(rel = if (max(prob) > 0) prob / max(prob) else 0) %>% ungroup() %>%
  mutate(role = factor(role, roles), group = factor(group, groups), pathway = factor(pathway, rev(top_pw)))
p <- ggplot(hm, aes(group, pathway, fill = rel)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  scale_fill_gradient(low = seq_lo, high = seq_hi, name = "Relative\nstrength") +
  facet_wrap(~role) +
  labs(x = NULL, y = NULL, title = "Top 25 pathways among microglia subtypes and BAM",
       caption = "Pathways ordered by total probability; each row scaled to its maximum within the panel") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(fig_dir, "mg_fig3_pathway_role_heatmap.pdf"), p, width = 11, height = 7.5)

# ---- 4. L-R pairs (consensus: significant in all 3 seeds) ----
lr <- bind_rows(lapply(seeds, function(s) subsetCommunication(ccs[[as.character(s)]]) %>%
                         filter(source %in% groups, target %in% groups) %>% mutate(seed = s)))
lr_sum <- lr %>%
  group_by(source, target, interaction_name_2, ligand, receptor, pathway_name, annotation) %>%
  summarise(prob_mean = sum(prob) / length(seeds), pval_max = max(pval), n_seeds = n(), .groups = "drop") %>%
  arrange(desc(prob_mean))
write.csv(lr_sum, file.path(tab_dir, "mg_LR_pairs.csv"), row.names = FALSE)
cat("L-R x group-pair rows:", nrow(lr_sum), "| significant in all seeds:", sum(lr_sum$n_seeds == length(seeds)), "\n")

lr_c <- lr_sum %>% filter(n_seeds == length(seeds))
top_lr <- lr_c %>% group_by(interaction_name_2) %>% summarise(tot = sum(prob_mean)) %>%
  slice_max(tot, n = 30, with_ties = FALSE) %>% pull(interaction_name_2) %>% as.character()
lr_role <- bind_rows(
  lr_c %>% group_by(group = source, interaction_name_2) %>% summarise(prob = sum(prob_mean), .groups = "drop") %>% mutate(role = roles[1]),
  lr_c %>% group_by(group = target, interaction_name_2) %>% summarise(prob = sum(prob_mean), .groups = "drop") %>% mutate(role = roles[2]))
d <- lr_role %>% filter(interaction_name_2 %in% top_lr) %>%
  complete(role = roles, group = groups, interaction_name_2 = top_lr, fill = list(prob = 0)) %>%
  group_by(role, interaction_name_2) %>% mutate(rel = if (max(prob) > 0) prob / max(prob) else 0) %>% ungroup() %>%
  mutate(role = factor(role, roles), group = factor(group, groups), interaction_name_2 = factor(interaction_name_2, rev(top_lr)))
p <- ggplot(d, aes(group, interaction_name_2, fill = rel)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  scale_fill_gradient(low = seq_lo, high = seq_hi, name = "Relative\nstrength") +
  facet_wrap(~role) +
  labs(x = NULL, y = NULL, title = "Top 30 L-R pairs among microglia subtypes and BAM",
       caption = paste("Pairs significant (p < 0.05) in all 3 seeds. Outgoing: summed over targets; incoming: summed over sources.",
                       "Each row scaled to its maximum within the panel", sep = "\n")) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(fig_dir, "mg_fig4_LR_role_heatmap.pdf"), p, width = 11, height = 8.5)
cat("done\n")
