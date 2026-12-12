### Corresponding section: "The addition of novel TFBSs re-wires hAT-Tip100 function by enhancing CRE activity" ###

library(tidyverse)
library(ggridges)
library(cowplot)

setwd('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/z_Figures/Figure_AncRec_LinearModelling2/AncRec2')

#### Re-wiring ####
rew_11 <- read.table('11_TRAIT_REWIRING/AncRec_Rewiring_11_TFs_MrBayes_200trees_x10reps_results_df.txt', header = T)
rew_21 <- read.table('21_TRAIT_REWIRING/AncRec_Rewiring_21_TFBSs_MrBayes_200trees_x10reps_results_df.txt', header = T)

plot_enrichment <- function(df, title) {
  df <- df %>%
    mutate(enrichment = num_upstream_gain_nodes / (total_gains - num_upstream_gain_nodes + 1)) %>%
    group_by(trait, tree_id) %>%
    summarise(enrichment = mean(enrichment), .groups = "drop")
  
  trait_order <- df %>%
    group_by(trait) %>%
    summarise(lower = quantile(enrichment, 0.1)) %>%
    arrange(lower) %>%
    pull(trait)
  
  ggplot(df, aes(x = enrichment, y = factor(trait, levels = trait_order))) +
    geom_density_ridges(fill = "firebrick", alpha = 0.6, scale = 0.9,
                        quantile_lines = TRUE, quantiles = 2, bandwidth = 0.2) +
    labs(x = "CRE-associated enrichment (CRE-associated gains / other gains)",
         y = "TFBS Trait", title = title) +
    theme_minimal(base_size = 13)
}

p1 <- plot_enrichment(rew_11, "11 TFs")
p2 <- plot_enrichment(rew_21, "21 TFBSs")

plot_grid(p1, p2, nrow = 1)

#### Un-wiring ####
fill_cols <- c("SVSP_CRE" = "firebrick", "SVSP_nonCRE" = "steelblue", "nonSVSP" = "grey60")

unw <- read.table("13_TRAIT_UNWIRING/AncRec_Unwiring_13_TFBSs_3group_lossrate_BLcorrected_MrBayes_200trees_x10reps_results_df.txt", header = T)
unw_null <- read.table("13_TRAIT_UNWIRING_NULLNEUTRAL/AncRec_Unwiring_13_TFBSs_3group_NEUTRALNULL_lossrate_BLcorrected_MrBayes_200trees_x10reps_results_df.txt", header = T)

# mean loss rate per tree (across the 10 maps)
unw <- unw %>% group_by(trait, tree_id, group) %>% summarise(loss_rate = mean(loss_rate), .groups = "drop")
unw_null <- unw_null %>% group_by(trait, tree_id, group) %>% summarise(loss_rate = mean(loss_rate), .groups = "drop")

# order by SVSP_CRE / SVSP_nonCRE loss rate (strongest CRE retention at the top)
trait_order <- unw %>%
  group_by(trait, group) %>%
  summarise(med = median(loss_rate), .groups = "drop") %>%
  pivot_wider(names_from = group, values_from = med) %>%
  mutate(ratio = SVSP_CRE / SVSP_nonCRE) %>%
  arrange(desc(ratio)) %>%
  pull(trait)

plot_lossrate <- function(df, title) {
  ggplot(df, aes(x = loss_rate, y = factor(trait, levels = trait_order),
                 fill = factor(group, levels = c("nonSVSP", "SVSP_CRE", "SVSP_nonCRE")))) +
    geom_density_ridges(alpha = 0.6, scale = 0.9, color = "black") +
    scale_fill_manual(values = fill_cols, breaks = names(fill_cols)) +
    labs(x = "Loss rate (per unit branch length)", y = "TFBS Trait", fill = "Group", title = title) +
    theme_minimal(base_size = 13)
}

p3 <- plot_lossrate(unw_null, "Neutral null")
p4 <- plot_lossrate(unw, "Observed")

plot_grid(p3, p4, nrow = 1)

#### Pre-wiring ####
maps <- read.table("30_TRAIT_PREWIRING/AncRec_Prewired_30_TFBSs_rootASR_simmap_MrBayes_200trees_x10reps_per_map.txt", header = T)

# P(root present) for each tree = fraction of its 10 maps with state 1 at the root
per_tree <- maps %>%
  group_by(trait, tree_id) %>%
  summarise(p = mean(root_state == 1), .groups = "drop")

overall <- per_tree %>%
  group_by(trait) %>%
  summarise(p = mean(p)) %>%
  mutate(TF = sub("\\..*$", "", trait)) %>%
  arrange(TF, p)

per_tree$trait <- factor(per_tree$trait, levels = overall$trait)
overall$trait  <- factor(overall$trait,  levels = overall$trait)

ggplot(per_tree, aes(x = p, y = trait)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey50") +
  geom_jitter(height = 0.2, width = 0.01, size = 0.6, alpha = 0.3, colour = "grey40") +
  geom_point(data = overall, size = 2.5, colour = "red") +
  scale_x_continuous(limits = c(-0.02, 1.02)) +
  labs(x = "Probability TFBS was present at the hAT-Tip100 MRCA\n(proportion of 10 simulations per tree)",
       y = "Pre-wired TFBS") +
  theme_minimal(base_size = 13) +
  theme(plot.subtitle = element_text(size = 9))
