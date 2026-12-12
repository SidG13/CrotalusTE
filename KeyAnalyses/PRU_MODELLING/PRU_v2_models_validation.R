### Corresponding section: "All three inferred trajectories jointly explain the regulatory outcomes of TEs" ###
#### Extended Data Fig. 10 (revised): P+R+U decision boundary + in-sample vs leave-one-out performance ####
## P+R+U phyloglm model: in-sample vs leave-one-out performance, decision boundary (PCA) and ROC

library(tidyverse)
library(ape)
library(phylolm)
library(parallel)
library(cowplot)
library(ggnewscale)

setwd('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/z_Figures/Figure_AncRec_LinearModelling2/LinearModelling4_PRU_Model')

RNGkind("L'Ecuyer-CMRG")
set.seed(1234)

feat <- read.table("FeatureSet_PRU_occupancy_and_sequence_SVSP_v2.txt", header = T) %>% column_to_rownames("Tip100")
tree <- keep.tip(read.tree("../All_Cat1_and_Cv1_hAT-Tip100.nwk"), rownames(feat))
tree$edge.length[tree$edge.length == 0] <- 0.01
feat <- feat[tree$tip.label, ]
y <- feat$type_bin

terms <- c("PRE_SUM", "any_pioneer_bound", "RE_SUM", "any_tissuespecific_bound",
           "co_binding_count", "pre_wired_losses", "hub_lost")
f <- as.formula(paste("type_bin ~", paste(terms, collapse = " + ")))

# P(CRE) from the fitted coefficients
predict_prob <- function(fit, d) {
  X <- model.matrix(f, data = d)
  as.vector(plogis(X %*% coef(fit)[colnames(X)]))
}

fit <- suppressWarnings(phyloglm(f, data = feat, phy = tree, method = "logistic_IG10"))

# leave one copy out, refit, predict it (start from the full fit so it converges quickly)
loo_prob <- unlist(mclapply(rownames(feat), function(tip) {
  m <- suppressWarnings(phyloglm(f, data = feat[rownames(feat) != tip, ], phy = drop.tip(tree, tip),
                                 method = "logistic_IG10", start.beta = coef(fit), start.alpha = fit$alpha))
  predict_prob(m, feat[tip, , drop = F])
}, mc.cores = detectCores() - 1))

preds <- bind_rows(tibble(evaluation = "In-sample", CRE = y, prob = predict_prob(fit, feat)),
                   tibble(evaluation = "Leave-one-out CV", CRE = y, prob = loo_prob))
# write.table(preds, "PRU_models_crossvalidation_predictions_v2.txt", sep = "\t", quote = F, row.names = F)

# accuracy and AUC
auc <- function(y, p) {
  r <- rank(p)
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
perf <- preds %>%
  group_by(evaluation) %>%
  summarise(correct = sum((prob >= 0.5) == CRE), acc = correct / n(), AUC = auc(CRE, prob))
perf

n <- length(y)
baseline <- max(table(y))
ins <- filter(perf, evaluation == "In-sample")
loo <- filter(perf, evaluation == "Leave-one-out CV")

stats_lab <- sprintf("In-sample accuracy: %.1f%% (%d/%d)\nLOO-CV accuracy: %.1f%% (%d/%d)\nMajority-class baseline: %.1f%% (%d/%d)\nAUC: %.2f in-sample; %.2f LOO-CV",
                     100 * ins$acc, ins$correct, n, 100 * loo$acc, loo$correct, n,
                     100 * baseline / n, baseline, n, ins$AUC, loo$AUC)

#### a: PCA + decision boundary ####
pca <- prcomp(feat[, terms], center = T, scale. = T)
var_exp <- 100 * pca$sdev^2 / sum(pca$sdev^2)

pts <- tibble(PC1 = pca$x[, 1], PC2 = pca$x[, 2],
              class = factor(if_else(y == 1, "CRE", "non-CRE"), levels = c("CRE", "non-CRE")))

# grid over PC1/PC2, put back into feature space (other PCs = 0), then predict
grid <- expand_grid(PC1 = seq(min(pts$PC1) - 0.3, max(pts$PC1) + 0.3, length.out = 200),
                    PC2 = seq(min(pts$PC2) - 0.3, max(pts$PC2) + 0.3, length.out = 200))
Xg <- as.matrix(grid) %*% t(pca$rotation[, 1:2])
Xg <- sweep(sweep(Xg, 2, pca$scale, "*"), 2, pca$center, "+")
grid$prob <- as.vector(plogis(cbind(1, Xg[, terms]) %*% coef(fit)[c("(Intercept)", terms)]))

p_pca <- ggplot() +
  geom_raster(data = grid, aes(PC1, PC2, fill = prob), interpolate = T) +
  geom_contour(data = grid, aes(PC1, PC2, z = prob), breaks = 0.5, colour = "black", linetype = "dashed") +
  scale_fill_gradient(low = "white", high = "#2A8C82", limits = c(0.5, 1), oob = scales::squish, name = "Predicted\nP(CRE)") +
  new_scale_fill() +
  geom_point(data = pts, aes(PC1, PC2, fill = class), shape = 21) +
  scale_fill_manual(values = c("CRE" = "#1B6F67", "non-CRE" = "white"), name = "hAT-Tip100 class") +
  annotate("label", x = Inf, y = -Inf, hjust = 1.02, vjust = -0.08, label = stats_lab) +
  labs(x = sprintf("PC1 (%.1f%%)", var_exp[1]), y = sprintf("PC2 (%.1f%%)", var_exp[2]),
       title = "Decision boundary of P+R+U phyloglm model on SVSP-associated hAT-Tip100s") +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 12))

#### b: ROC ####
roc <- function(d) {
  cut <- sort(unique(c(-Inf, d$prob, Inf)), decreasing = T)
  tibble(FPR = sapply(cut, function(t) mean(d$prob[d$CRE == 0] >= t)),
         TPR = sapply(cut, function(t) mean(d$prob[d$CRE == 1] >= t)))
}
roc_df <- preds %>%
  group_by(evaluation) %>%
  group_modify(~ roc(.x)) %>%
  ungroup() %>%
  left_join(perf, by = "evaluation") %>%
  mutate(evaluation = sprintf("%s (AUC = %.2f)", evaluation, AUC))

p_roc <- ggplot(roc_df, aes(FPR, TPR, colour = evaluation)) +
  geom_abline(linetype = "dotted", colour = "grey50") +
  geom_step(linewidth = 0.9, direction = "vh") +
  scale_colour_manual(values = c("grey25", "#2A8C82"), name = NULL) +
  coord_equal() +
  labs(x = "False positive rate", y = "True positive rate", title = "ROC") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom", legend.direction = "vertical",
        plot.title = element_text(face = "bold", size = 12))

plot_grid(p_pca, p_roc, nrow = 1, rel_widths = c(2.2, 1), labels = c("a", "b"), align = "h", axis = "tb")