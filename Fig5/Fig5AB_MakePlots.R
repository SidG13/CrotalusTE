#### Figure: model comparison (A) + unadjusted vs adjusted odds ratios (B) ####
library(tidyverse)
library(phylolm)
library(cowplot)

setwd('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/z_Figures/Figure_AncRec_LinearModelling2/LinearModelling4_PRU_Model')

models <- readRDS("phyloglm_models_v2.rds")
or_df  <- read.delim("PRU_odds_ratios_unadjusted_and_adjusted_bootCI1000.txt")

step_cols   <- c(P = "#8DD3C7", PR = "#F4EFA0", PRU = "#D4A97A")
step_labels <- c(P = "P", PR = "P+R", PRU = "P+R+U")

#### A1: delta-AIC ####
fit_df <- tibble(model  = names(models),
                 logLik = map_dbl(models, ~ .x$logLik),
                 k      = map_int(models, ~ length(coef(.x))),
                 AIC    = map_dbl(models, AIC)) %>%
  filter(model != "Null") %>%
  mutate(series   = factor(if_else(grepl("_seq", model), "Sequence-only", "Occupancy"),
                           levels = c("Sequence-only", "Occupancy")),
         step     = factor(sub("_seq", "", model), levels = names(step_cols)),
         deltaAIC = AIC - min(AIC))
print(fit_df)

p_aic <- ggplot(fit_df, aes(step, deltaAIC, fill = step)) +
  geom_col(colour = "grey30", width = 0.7, show.legend = F) +
  geom_text(aes(label = round(deltaAIC, 1)), vjust = -0.4, size = 3.5) +
  facet_wrap(~ series) +
  scale_fill_manual(values = step_cols) +
  scale_x_discrete(labels = step_labels) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "ΔAIC (relative to best)", title = "Relative model fit") +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, size = 12))

#### A2: likelihood ratio tests (P vs P+R, P+R vs P+R+U) ####
lrt_df <- fit_df %>%
  arrange(series, step) %>%
  group_by(series) %>%
  mutate(LR = 2 * (logLik - lag(logLik)),
         df = k - lag(k),
         p  = pchisq(LR, df, lower.tail = F),
         comparison = paste(step_labels[as.character(lag(step))], "vs", step_labels[as.character(step)])) %>%
  ungroup() %>%
  filter(!is.na(LR)) %>%
  mutate(comparison = factor(comparison, levels = c("P vs P+R", "P+R vs P+R+U")))
print(lrt_df %>% select(series, comparison, LR, df, p))

p_lrt <- ggplot(lrt_df, aes(comparison, -log10(p), fill = step)) +
  geom_col(colour = "grey30", width = 0.7, show.legend = F) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "red") +
  facet_wrap(~ series) +
  scale_fill_manual(values = step_cols) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = NULL, y = "-log10(p-value)", title = "Likelihood ratio test", caption = "dashed line: p = 0.05") +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, size = 12),
        axis.text.x = element_text(angle = 30, hjust = 1))

p1 <- plot_grid(p_aic, p_lrt, nrow = 1)

#### B: odds ratios ####
term_key <- tribble(
  ~term,                       ~mode, ~label,
  "any_pioneer_bound",         "P",   "Pioneer TFBS bound",
  "PRE_SUM",                   "P",   "Pre-wired TFBS count",
  "any_tissuespecific_bound",  "R",   "Tissue-specific TFBS bound",
  "RE_SUM",                    "R",   "Re-wired TFBS count",
  "co_binding_count",          "R",   "Pre-/re- co-binding count",
  "hub_lost",                  "U",   "Hub TFBS lost",
  "pre_wired_losses",          "U",   "Pre-wired TFBS loss count"
)

or_df <- or_df %>%
  transmute(fit, term, OR, lo = OR_boot_lo95, hi = OR_boot_hi95) %>%
  inner_join(term_key, by = "term") %>%
  mutate(fit   = factor(fit, levels = c("Unadjusted", "Adjusted (P+R+U)"),
                        labels = c("Unadjusted (single feature)", "Adjusted (P+R+U model)")),
         excl1 = if_else(lo > 1 | hi < 1, "95% CI excludes 1", "95% CI includes 1"),
         label = factor(label, levels = rev(term_key$label)))
print(or_df)

p2 <- ggplot(or_df, aes(label, OR, colour = excl1, shape = fit)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.3, position = position_dodge(0.6)) +
  geom_point(size = 3, stroke = 1, position = position_dodge(0.6)) +
  scale_x_discrete(position = "top") +
  scale_y_log10() +
  scale_colour_manual(values = c("95% CI excludes 1" = "#C62127", "95% CI includes 1" = "grey50"), name = NULL) +
  scale_shape_manual(values = c(16, 15), name = NULL) +
  facet_grid(. ~ mode, scales = "free_x", space = "free_x", switch = "x") +
  labs(x = NULL, y = "Odds ratio (log scale; bootstrap 95% CI)") +
  guides(colour = guide_legend(order = 1, nrow = 1), shape = guide_legend(order = 2, nrow = 1)) +
  theme_bw(base_size = 12) +
  theme(strip.text.x = element_text(face = "bold.italic", size = 13),
        strip.placement = "outside",
        axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0),
        legend.position = "bottom", legend.box = "vertical")

plot_grid(p1, p2)
