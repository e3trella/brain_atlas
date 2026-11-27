# Compare T (C5_T_NK_CD8) <-> microglia communication between disease and Healthy within each dataset:
# strength change per partner, pathway changes, L-R changes. Tables + figures.
task_dir <- "tasks/20261104_TandMicro_cellchat"
cc_dir   <- file.path(task_dir, "data", "cellchat_disease")
tab_dir  <- file.path(task_dir, "results", "tables", "disease")
fig_dir  <- file.path(task_dir, "results", "figures", "disease")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

Sys.setenv(OMP_NUM_THREADS = 2)
suppressPackageStartupMessages({ library(CellChat); library(dplyr); library(tidyr); library(ggplot2) })

comps <- data.frame(dataset = c("PD_RNA_MN", "Drug_RNA_NC_1", "AD_Multi_SA"), disease = c("PD", "Drug", "AD"))
comps$label <- sprintf("%s (%s)", comps$disease, comps$dataset)
T_grp <- "C5_T_NK_CD8"
dirs  <- c("T -> microglia", "microglia -> T")
blue <- "#2a78d6"; red <- "#e34948"; mid <- "#f0efec"
theme_set(theme_classic(base_size = 11) + theme(strip.background = element_blank(),
                                                strip.text = element_text(face = "bold")))
div_fill <- function(lim, name) scale_fill_gradient2(low = blue, mid = mid, high = red, midpoint = 0,
                                                     limits = c(-lim, lim), name = name)
div_col  <- function(lim, name) scale_colour_gradient2(low = blue, mid = mid, high = red, midpoint = 0,
                                                       limits = c(-lim, lim), name = name)

t_edges <- function(cc, arm) {   # T-centred strength/count per partner
  p <- setdiff(levels(cc@idents), T_grp); n <- cc@net
  bind_rows(data.frame(direction = dirs[1], partner = p, count = n$count[T_grp, p], weight = n$weight[T_grp, p]),
            data.frame(direction = dirs[2], partner = p, count = n$count[p, T_grp], weight = n$weight[p, T_grp])) %>%
    mutate(arm = arm)
}
t_pathways <- function(cc, arm) {
  pr <- cc@netP$prob; p <- setdiff(levels(cc@idents), T_grp)
  bind_rows(lapply(p, function(x) bind_rows(
    data.frame(direction = dirs[1], partner = x, pathway = dimnames(pr)[[3]], prob = pr[T_grp, x, ]),
    data.frame(direction = dirs[2], partner = x, pathway = dimnames(pr)[[3]], prob = pr[x, T_grp, ])))) %>%
    mutate(arm = arm)
}
t_lr <- function(cc, arm) {
  subsetCommunication(cc) %>% filter(xor(source == T_grp, target == T_grp)) %>%
    mutate(direction = ifelse(source == T_grp, dirs[1], dirs[2]),
           partner = ifelse(source == T_grp, as.character(target), as.character(source)), arm = arm) %>%
    select(direction, partner, interaction_name_2, pathway_name, prob, pval, arm)
}

net_all <- list(); pw_all <- list(); lr_all <- list()
for (i in seq_len(nrow(comps))) {
  ds <- comps$dataset[i]; dz <- comps$disease[i]
  cc_h <- readRDS(file.path(cc_dir, sprintf("%s_%s_arm-Healthy.rds", ds, dz)))
  cc_d <- readRDS(file.path(cc_dir, sprintf("%s_%s_arm-%s.rds", ds, dz, dz)))
  arms <- list(Healthy = cc_h, Disease = cc_d)

  net_all[[i]] <- bind_rows(lapply(names(arms), function(a) t_edges(arms[[a]], a))) %>%
    pivot_wider(names_from = arm, values_from = c(count, weight)) %>%
    mutate(weight_diff = weight_Disease - weight_Healthy,
           weight_log2FC = log2((weight_Disease + 0.01) / (weight_Healthy + 0.01)),
           count_diff = count_Disease - count_Healthy, comparison = comps$label[i])

  pw_all[[i]] <- bind_rows(lapply(names(arms), function(a) t_pathways(arms[[a]], a))) %>%
    pivot_wider(names_from = arm, values_from = prob, values_fill = 0) %>%
    filter(Healthy > 0 | Disease > 0) %>%
    mutate(diff = Disease - Healthy, comparison = comps$label[i])

  lr_all[[i]] <- bind_rows(lapply(names(arms), function(a) t_lr(arms[[a]], a))) %>%
    select(-pval) %>%
    pivot_wider(names_from = arm, values_from = prob, values_fill = 0) %>%
    mutate(diff = Disease - Healthy,
           status = case_when(Healthy == 0 ~ "gained in disease", Disease == 0 ~ "lost in disease", TRUE ~ "both"),
           comparison = comps$label[i])
}
net_all <- bind_rows(net_all) %>% arrange(comparison, direction, desc(abs(weight_diff)))
pw_all  <- bind_rows(pw_all)  %>% arrange(comparison, direction, desc(abs(diff)))
lr_all  <- bind_rows(lr_all)  %>% arrange(comparison, direction, desc(abs(diff)))
write.csv(net_all, file.path(tab_dir, "disease_strength_change.csv"), row.names = FALSE)
write.csv(pw_all,  file.path(tab_dir, "disease_pathway_change.csv"),  row.names = FALSE)
write.csv(lr_all,  file.path(tab_dir, "disease_LR_change.csv"),       row.names = FALSE)
print(as.data.frame(net_all %>% select(comparison, direction, partner, weight_Healthy, weight_Disease,
                                       weight_diff, weight_log2FC) %>% mutate(across(where(is.numeric), ~round(.x, 3)))))

# ---- fig4a: strength change heatmap (partner x comparison) ----
partners <- sort(unique(net_all$partner))
d <- net_all %>% mutate(direction = factor(direction, dirs), comparison = factor(comparison, comps$label))
lim <- max(abs(d$weight_diff))
p <- ggplot(d, aes(comparison, partner, fill = weight_diff)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%+.2f", weight_diff)), size = 3, colour = "#0b0b0b") +
  div_fill(lim, "Strength\nDisease - Healthy") +
  facet_wrap(~direction) +
  labs(x = NULL, y = NULL, title = "Change in T <-> microglia interaction strength",
       caption = "Blank = subtype had < 20 cells in one arm of that dataset") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(fig_dir, "fig4a_strength_change_heatmap.pdf"), p, width = 9, height = 5.5)

# ---- fig4b: Healthy vs Disease dumbbell ----
dd <- d %>% select(comparison, direction, partner, Healthy = weight_Healthy, Disease = weight_Disease) %>%
  pivot_longer(c(Healthy, Disease), names_to = "arm", values_to = "weight")
p <- ggplot(dd, aes(weight, partner)) +
  geom_line(aes(group = partner), colour = "#c3c2b7", linewidth = 1) +
  geom_point(aes(colour = arm), size = 2.8) +
  scale_colour_manual(values = c(Healthy = "#52514e", Disease = red), name = NULL) +
  facet_grid(comparison ~ direction, scales = "free_x") +
  labs(x = "Total interaction strength", y = NULL) +
  theme(legend.position = "top", strip.text.y = element_text(angle = 0))
ggsave(file.path(fig_dir, "fig4b_strength_dumbbell.pdf"), p, width = 10, height = 10)

# ---- fig5: pathway changes (one page per comparison) ----
pdf(file.path(fig_dir, "fig5_pathway_change.pdf"), width = 10, height = 7)
for (cmp in comps$label) {
  x <- pw_all %>% filter(comparison == cmp)
  top <- x %>% group_by(pathway) %>% summarise(s = sum(abs(diff))) %>% slice_max(s, n = 20) %>% pull(pathway)
  x <- x %>% filter(pathway %in% top) %>%
    complete(direction = dirs, partner = unique(net_all$partner[net_all$comparison == cmp]),
             pathway = top, fill = list(diff = 0)) %>%
    mutate(direction = factor(direction, dirs), pathway = factor(pathway, rev(top)))
  lim <- max(abs(x$diff))
  print(ggplot(x, aes(partner, pathway, fill = diff)) +
          geom_tile(colour = "white", linewidth = 0.5) + div_fill(lim, "Probability\nDisease - Healthy") +
          facet_wrap(~direction) + labs(x = NULL, y = NULL, title = paste0(cmp, ": top 20 changed pathways")) +
          theme(axis.text.x = element_text(angle = 45, hjust = 1)))
}
dev.off()

# ---- fig6: L-R changes (one page per comparison and direction) ----
pdf(file.path(fig_dir, "fig6_LR_change.pdf"), width = 9, height = 8)
for (cmp in comps$label) for (dr in dirs) {
  x <- lr_all %>% filter(comparison == cmp, direction == dr)
  top <- x %>% group_by(interaction_name_2) %>% summarise(s = sum(abs(diff))) %>%
    slice_max(s, n = 25, with_ties = FALSE) %>% pull(interaction_name_2)
  x <- x %>% filter(interaction_name_2 %in% top) %>% mutate(interaction_name_2 = factor(interaction_name_2, rev(top)))
  lim <- max(abs(x$diff))
  print(ggplot(x, aes(partner, interaction_name_2, colour = diff, shape = status)) +
          geom_point(size = 3.5) + div_col(lim, "Probability\nDisease - Healthy") +
          scale_shape_manual(values = c(both = 16, `gained in disease` = 17, `lost in disease` = 6), name = NULL) +
          labs(x = NULL, y = NULL, title = sprintf("%s, %s: top 25 changed L-R pairs", cmp, dr)) +
          theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major = element_line(colour = "#ecebe7")))
}
dev.off()
cat("done\n")
