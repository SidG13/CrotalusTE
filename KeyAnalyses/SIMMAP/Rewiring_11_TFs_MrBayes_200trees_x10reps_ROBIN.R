### Corresponding section: "The addition of novel TFBSs re-wires hAT-Tip100 function by enhancing CRE activity" ###
### This script was written with assistance from Claude Opus 5.5 to improve runtime and memory usage. Results are always checked for biological accuracy ###

#### Re-wiring, 11 TFs: stochastic character maps on 200 MrBayes posterior trees x 10 maps per tree    ####
#### (2,000 maps per trait), then count CRE-associated gains on the SVSP subtree and write results_df   ####

library(dplyr)
library(tibble)
library(phytools)   # loads ape
library(parallel)

setwd('/home/administrator/ExtraSSD2/Sid/z_TEMP_TE_SIMMAPPING_NEW/11_TRAIT_REWIRING')

RNGkind("L'Ecuyer-CMRG")   # set BEFORE the seed so parallel workers get reproducible streams
set.seed(1234)

#### Settings ####
matrix_file <- 'NEW_CRE_hATs_rewired_trinary_matrix_for_modelling_ANY_TFBS_BINARY_Oct2025.txt'
tree_file   <- '../MrBayes/MrBayesNEW3/MrBayes_v4_posterior_200trees_rooted.rds'
n_maps      <- 10          # maps per tree
n_cores     <- 48          # all of robin's threads
simmap_dir  <- "simmaps_per_trait_MrBayes"
count_dir   <- "counts_per_trait_MrBayes"
results_out <- "AncRec_Rewiring_11_TFs_MrBayes_200trees_x10reps_results_df.txt"
dir.create(simmap_dir, showWarnings = FALSE)
dir.create(count_dir,  showWarnings = FALSE)

logfile <- "progress_rewiring_11TFs_MrBayes.log"
log_msg <- function(msg) {
  full <- sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg)
  cat(full, "\n"); cat(full, "\n", file = logfile, append = TRUE)
}

#### Inputs ####
matrix_data <- read.table(matrix_file, header = TRUE)
trait_cols  <- colnames(matrix_data)[5:(5 + 11 - 1)]          # the 11 re-wired TFs (*_ANY)
stopifnot(length(trait_cols) == 11)
log_msg(paste("Traits:", paste(trait_cols, collapse = ", ")))

trees <- readRDS(tree_file)
stopifnot(length(trees) == 200, !is.null(names(trees)))
log_msg(sprintf("Loaded %d trees (e.g. %s)", length(trees), names(trees)[1]))

#########################################################################
#### PART 1: simmaps, 200 trees x 10 maps per trait (resumable)      ####
#########################################################################
for (trait in trait_cols) {
  out_file <- file.path(simmap_dir, paste0(trait, ".rds"))
  if (file.exists(out_file)) { log_msg(sprintf("Simmaps already exist, skipping: %s", trait)); next }
  
  t_start <- Sys.time()
  log_msg(sprintf("Starting simmaps: %s", trait))
  
  tfbs_vec_full <- matrix_data %>% select(Tip100, all_of(trait)) %>% deframe()
  tfbs_vec_full <- factor(ifelse(tfbs_vec_full > 0, 1, 0), levels = c(0, 1))
  names(tfbs_vec_full) <- matrix_data$Tip100
  
  per_tree <- mclapply(seq_along(trees), function(t) {
    tree_t   <- trees[[t]]
    tfbs_vec <- tfbs_vec_full[names(tfbs_vec_full) %in% tree_t$tip.label]
    tree_sub <- drop.tip(tree_t, setdiff(tree_t$tip.label, names(tfbs_vec)))
    sims <- make.simmap(tree = tree_sub, x = tfbs_vec, model = "SYM", Q = "mcmc",
                        nsim = n_maps, message = FALSE)
    lapply(seq_len(n_maps), function(k) {
      s <- sims[[k]]
      attr(s, "tree_id") <- names(trees)[t]     # e.g. run3_gen.12345000
      s
    })
  }, mc.cores = n_cores)
  
  # Stop if any worker failed or died (NULL = killed, e.g. out of memory)
  bad <- vapply(per_tree, function(x) is.null(x) || inherits(x, "try-error"), logical(1))
  if (any(bad)) stop("Simmaps: ", trait, ": ", sum(bad), " of ", length(trees),
                     " trees failed. Lower n_cores and rerun; finished traits are kept.")
  
  trait_sims <- unlist(per_tree, recursive = FALSE)
  stopifnot(length(trait_sims) == length(trees) * n_maps)
  class(trait_sims) <- c("multiSimmap", "multiPhylo")
  saveRDS(trait_sims, out_file, compress = FALSE)
  rm(per_tree, trait_sims); invisible(gc())
  
  log_msg(sprintf("Completed simmaps: %s (%.1f min)", trait,
                  as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
}

#########################################################################
#### PART 2: count CRE-associated gains on the SVSP subtree          ####
#########################################################################
get_descendant_tips <- function(tree, edge_index) {
  node <- tree$edge[edge_index, 2]
  desc <- phytools::getDescendants(tree, node)
  desc <- desc[desc <= length(tree$tip.label)]
  tree$tip.label[desc]
}

count_upstream_gains <- function(simmap_obj, trait_name, matrix_data) {
  svsp_tips <- grep("SVSP", simmap_obj$tip.label, value = TRUE)
  tree_sub  <- drop.tip(simmap_obj, setdiff(simmap_obj$tip.label, svsp_tips))
  
  maps  <- tree_sub$maps
  edges <- seq_along(maps)
  gain_edges <- edges[sapply(maps, function(edge_map) {
    states <- names(edge_map)
    states[1] == "0" & any(states == "1")
  })]
  total_gains <- length(gain_edges)
  
  tip_order <- tree_sub$tip.label
  ann       <- matrix_data[match(tip_order, matrix_data$Tip100), ]
  trait_vec <- as.numeric(matrix_data[match(tip_order, matrix_data$Tip100), trait_name] > 0)
  
  upstream_gain_nodes <- c()
  cre_counts <- numeric()
  for (edge_index in gain_edges) {
    desc_tips  <- get_descendant_tips(tree_sub, edge_index)
    desc_ann   <- ann[match(desc_tips, ann$Tip100), ]
    desc_trait <- trait_vec[match(desc_tips, tree_sub$tip.label)]
    cre_mask   <- desc_ann$type %in% c("promoter", "enhancer") & desc_trait == 1
    if (any(cre_mask, na.rm = TRUE)) {
      upstream_gain_nodes <- c(upstream_gain_nodes, edge_index)
      cre_counts <- c(cre_counts, sum(cre_mask, na.rm = TRUE))
    }
  }
  
  list(num_upstream_gain_nodes = length(upstream_gain_nodes),
       total_CREs  = sum(cre_counts, na.rm = TRUE),
       total_gains = total_gains)
}

for (trait in trait_cols) {
  in_file  <- file.path(simmap_dir, paste0(trait, ".rds"))
  out_file <- file.path(count_dir, paste0(trait, ".rds"))
  if (file.exists(out_file)) { log_msg(sprintf("Counts already exist, skipping: %s", trait)); next }
  
  log_msg(sprintf("Counting gains: %s", trait))
  sims <- readRDS(in_file)
  stopifnot(length(sims) == length(trees) * n_maps)
  
  chunks <- split(seq_along(sims), cut(seq_along(sims), n_cores, labels = FALSE))
  res <- mclapply(chunks, function(idx) {
    bind_rows(lapply(idx, function(i) {
      r <- count_upstream_gains(sims[[i]], trait_name = trait, matrix_data)
      tibble(trait = trait, sim = i,
             num_upstream_gain_nodes = r$num_upstream_gain_nodes,
             total_CREs  = r$total_CREs,
             total_gains = r$total_gains,
             tree_id     = attr(sims[[i]], "tree_id"))
    }))
  }, mc.cores = n_cores)
  
  bad <- vapply(res, function(x) is.null(x) || inherits(x, "try-error"), logical(1))
  if (any(bad)) stop("Counting: ", trait, ": ", sum(bad), " of ", length(res),
                     " chunks failed. Lower n_cores and rerun; finished traits are kept.")
  
  trait_df <- bind_rows(res) %>% arrange(sim)
  stopifnot(nrow(trait_df) == length(trees) * n_maps)
  saveRDS(trait_df, out_file)
  log_msg(sprintf("Finished counting: %s -- rows: %d", trait, nrow(trait_df)))
  rm(sims, res, trait_df); invisible(gc())
}

#########################################################################
#### PART 3: results table                                           ####
#########################################################################
results_df <- bind_rows(lapply(file.path(count_dir, paste0(trait_cols, ".rds")), readRDS))
stopifnot(nrow(results_df) == length(trait_cols) * length(trees) * n_maps)
write.table(results_df, results_out, col.names = TRUE, row.names = FALSE, quote = FALSE, sep = '\t')
log_msg(sprintf("Results table saved: %s (%d rows). DONE.", results_out, nrow(results_df)))