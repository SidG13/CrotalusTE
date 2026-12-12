## Corresponding section: "All three inferred trajectories jointly explain the regulatory outcomes of TEs" ##
## PRU models + bootstrapped odds ratios (run on Wendy)

library(tidyverse)
library(ape)
library(phylolm)
library(parallel)

RNGkind("L'Ecuyer-CMRG")
set.seed(1234)
n_boot <- 1000
n_cores <- detectCores() - 1

feat <- read.table("FeatureSet_PRU_occupancy_and_sequence_SVSP_v2.txt", header = T) %>%
  column_to_rownames("Tip100")

tree <- keep.tip(read.tree("All_Cat1_and_Cv1_hAT-Tip100.nwk"), rownames(feat))
tree$edge.length[tree$edge.length == 0] <- 0.01 # this is to correct a known issue, no BR branchens need to get finite values
feat <- feat[tree$tip.label, ]

#### Models ####
P <- "PRE_SUM + any_pioneer_bound"
R <- "RE_SUM + any_tissuespecific_bound + co_binding_count"
U <- "pre_wired_losses + hub_lost"

P_seq <- "pre_present + any_pioneer_present"
R_seq <- "re_present + any_tissuespecific_present + co_presence_count"
U_seq <- "hub_lost"

formulas <- list(
  Null    = "type_bin ~ 1",
  P       = paste("type_bin ~", P),
  PR      = paste("type_bin ~", P, "+", R),
  PRU     = paste("type_bin ~", P, "+", R, "+", U),
  P_seq   = paste("type_bin ~", P_seq),
  PR_seq  = paste("type_bin ~", P_seq, "+", R_seq),
  PRU_seq = paste("type_bin ~", P_seq, "+", R_seq, "+", U_seq)
)

fit_model <- function(f, data) {
  suppressWarnings(phyloglm(as.formula(f), data = data, phy = tree, method = "logistic_IG10"))
}

models <- lapply(formulas, fit_model, data = feat)
saveRDS(models, "phyloglm_models_v2.rds")
print(sapply(models, AIC))

#### Bootstrap odds ratios ####
boot_or <- function(f, label) {
  fit <- fit_model(f, feat)
  X <- model.matrix(as.formula(f), data = feat)
  sims <- rbinTrait(n = n_boot, phy = tree, beta = coef(fit), alpha = fit$alpha, X = X)
  
  b <- mclapply(1:n_boot, function(i) {
    d <- feat
    d$type_bin <- sims[, i]
    tryCatch(coef(fit_model(f, d)), error = function(e) rep(NA, length(coef(fit))))
  }, mc.cores = n_cores)
  b <- do.call(rbind, b)
  
  terms <- names(coef(fit))[-1]
  data.frame(fit = label,
             term = terms,
             beta = coef(fit)[terms],
             OR = exp(coef(fit)[terms]),
             OR_boot_lo95 = exp(apply(b[, terms, drop = F], 2, quantile, 0.025, na.rm = T)),
             OR_boot_hi95 = exp(apply(b[, terms, drop = F], 2, quantile, 0.975, na.rm = T)),
             p = summary(fit)$coefficients[terms, "p.value"],
             n_boot_ok = sum(complete.cases(b)))
}

# adjusted = everything in the P+R+U model
adj <- boot_or(formulas$PRU, "Adjusted (P+R+U)")
print(adj)

# unadjusted = one feature at a time
terms <- c("PRE_SUM", "any_pioneer_bound", "RE_SUM", "any_tissuespecific_bound",
           "co_binding_count", "pre_wired_losses", "hub_lost")
uni <- list()
for (t in terms) {
  cat("Unadjusted:", t, "\n")
  uni[[t]] <- boot_or(paste("type_bin ~", t), "Unadjusted")
}
uni <- bind_rows(uni)

or_df <- bind_rows(uni, adj)
write.table(or_df, "PRU_odds_ratios_unadjusted_and_adjusted_bootCI1000.txt",
            sep = "\t", quote = F, row.names = F)
print(or_df)