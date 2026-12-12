### Corresponding section: "Selective un-wiring of regulatory network hubs drives loss of CRE function" ###
### This script was written with assistance from Claude Opus 5.5 to improve runtime and memory usage. Results are always checked for biological accuracy ###


#### Un-wiring, 13 TFs (quantitative TFBS counts): stochastic character maps on 200 MrBayes posterior   ####
#### trees x 10 maps per tree (2,000 maps per trait), then branch-length-corrected loss rates for         ####

library(phytools)   # loads ape
library(parallel)

setwd('/home/administrator/ExtraHDD2/Sid/z_TEMP_TE_SIMMAPPING_NEW/13_TRAIT_UNWIRING')

RNGkind("L'Ecuyer-CMRG")   # set BEFORE the seed so parallel workers get reproducible streams
set.seed(1234)

#### Settings ####
matrix_file <- 'NEW_CRE_hATs_prewired_trinary_matrix_for_modelling_QUANT_TFBS_Oct2025.txt'
tree_file   <- 'MrBayes_v4_posterior_200trees_rooted.rds'
n_maps      <- 10                      # maps per tree
n_cores     <- parallel::detectCores() # use every thread on klauber
simmap_dir  <- "simmaps_per_trait_MrBayes"
count_dir   <- "lossrate_counts_per_trait_MrBayes"
results_out <- "AncRec_Unwiring_13_TFBSs_3group_lossrate_BLcorrected_MrBayes_200trees_x10reps_results_df.txt"
dir.create(simmap_dir, showWarnings = FALSE)
dir.create(count_dir,  showWarnings = FALSE)

logfile <- "progress_unwiring_13TFs_MrBayes.log"
log_msg <- function(msg) {
  full <- sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg)
  cat(full, "\n"); cat(full, "\n", file = logfile, append = TRUE)
}

#### Inputs ####
matrix_data <- read.table(matrix_file, header = TRUE)
trait_cols  <- colnames(matrix_data)[5:(5 + 13 - 1)]          # the 13 pre-wired TFs (quantitative counts)
stopifnot(length(trait_cols) == 13, !anyNA(trait_cols))
log_msg(sprintf("Cores: %d | Traits (%d): %s", n_cores, length(trait_cols), paste(trait_cols, collapse = ", ")))

trees <- readRDS(tree_file)
stopifnot(length(trees) == 200, !is.null(names(trees)))
log_msg(sprintf("Loaded %d trees (first: %s)", length(trees), names(trees)[1]))

#########################################################################
#### PART 1: simmaps, 200 trees x 10 maps per trait (resumable)      ####
#########################################################################
for (trait in trait_cols) {
  out_file <- file.path(simmap_dir, paste0(trait, ".rds"))
  if (file.exists(out_file)) { log_msg(sprintf("Simmaps already exist, skipping: %s", trait)); next }
  
  t_start <- Sys.time()
  # Quantitative trait: number of TFBSs present for this TF (states = observed counts)
  states <- sort(unique(matrix_data[[trait]]))
  tfbs_vec_full <- factor(matrix_data[[trait]], levels = states)
  names(tfbs_vec_full) <- matrix_data$Tip100
  log_msg(sprintf("Starting simmaps: %s (states: %s)", trait, paste(states, collapse = ",")))
  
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
#### PART 2: branch-length-corrected loss rates, 3 groups            ####
#########################################################################
GROUPS <- c("SVSP_CRE", "SVSP_nonCRE", "nonSVSP")

# Tip bitmasks: 1 = SVSP_CRE, 2 = SVSP_nonCRE, 4 = nonSVSP
tip_bits_for <- function(tips, matrix_data) {
  type    <- matrix_data$type[match(tips, matrix_data$Tip100)]
  is_svsp <- grepl("SVSP", tips)
  is_cre  <- type %in% c("promoter", "enhancer")
  ifelse(!is_svsp, 4L, ifelse(is_cre, 1L, 2L))
}

# Group of each edge = the group of ALL tips below it; edges above a mix of groups are NA (excluded)
edge_groups <- function(tree, tip_bits) {
  ntip <- length(tree$tip.label)
  mask <- integer(ntip + tree$Nnode)
  mask[seq_len(ntip)] <- tip_bits
  E  <- tree$edge
  po <- ape::reorder.phylo(tree, "postorder", index.only = TRUE)
  for (i in po) mask[E[i, 1]] <- bitwOr(mask[E[i, 1]], mask[E[i, 2]])
  m <- mask[E[, 2]]
  out <- rep(NA_character_, length(m))
  out[m == 1L] <- "SVSP_CRE"
  out[m == 2L] <- "SVSP_nonCRE"
  out[m == 4L] <- "nonSVSP"
  out
}

# Number of losses (state decreases) within each edge
loss_counts <- function(maps) {
  st   <- as.numeric(unlist(lapply(maps, names), use.names = FALSE))
  eid  <- rep.int(seq_along(maps), lengths(maps))
  drop <- diff(st) < 0 & diff(eid) == 0
  tabulate(eid[-1][drop], nbins = length(maps))
}

# Each worker gets a contiguous chunk; edge groups are cached per tree (the 10 maps of a tree share it)
process_chunk <- function(idx, sims, matrix_data, trait) {
  cache <- new.env(hash = TRUE)
  out <- vector("list", length(idx))
  for (k in seq_along(idx)) {
    tr  <- sims[[idx[k]]]
    key <- attr(tr, "tree_id")
    grp <- cache[[key]]
    if (is.null(grp)) {
      grp <- edge_groups(tr, tip_bits_for(tr$tip.label, matrix_data))
      assign(key, grp, envir = cache)
    }
    keep <- !is.na(grp)
    if (!any(keep)) next
    g  <- factor(grp[keep], levels = GROUPS)
    nl <- tapply(loss_counts(tr$maps)[keep], g, sum)
    bl <- tapply(tr$edge.length[keep], g, sum)
    ok <- !is.na(nl)
    out[[k]] <- data.frame(trait = trait, sim = idx[k], group = GROUPS[ok],
                           n_losses = as.integer(nl[ok]),
                           total_branch_length = as.numeric(bl[ok]),
                           tree_id = key)
  }
  do.call(rbind, out)
}

for (trait in trait_cols) {
  in_file  <- file.path(simmap_dir, paste0(trait, ".rds"))
  out_file <- file.path(count_dir, paste0(trait, ".rds"))
  if (file.exists(out_file)) { log_msg(sprintf("Counts already exist, skipping: %s", trait)); next }
  
  log_msg(sprintf("Counting losses: %s", trait))
  sims <- readRDS(in_file)
  stopifnot(length(sims) == length(trees) * n_maps)
  
  chunks <- split(seq_along(sims), cut(seq_along(sims), n_cores, labels = FALSE))
  res <- mclapply(chunks, process_chunk, sims = sims, matrix_data = matrix_data,
                  trait = trait, mc.cores = n_cores)
  
  bad <- vapply(res, function(x) is.null(x) || inherits(x, "try-error"), logical(1))
  if (any(bad)) stop("Counting: ", trait, ": ", sum(bad), " of ", length(res),
                     " chunks failed. Lower n_cores and rerun; finished traits are kept.")
  
  trait_df <- do.call(rbind, res)
  trait_df$loss_rate <- trait_df$n_losses / trait_df$total_branch_length
  trait_df <- trait_df[order(trait_df$sim, match(trait_df$group, GROUPS)),
                       c("trait", "sim", "group", "n_losses", "total_branch_length", "loss_rate", "tree_id")]
  stopifnot(length(unique(trait_df$sim)) == length(trees) * n_maps)
  saveRDS(trait_df, out_file)
  log_msg(sprintf("Finished counting: %s -- rows: %d", trait, nrow(trait_df)))
  rm(sims, res, trait_df); invisible(gc())
}

#########################################################################
#### PART 3: results table                                           ####
#########################################################################
results_df <- do.call(rbind, lapply(file.path(count_dir, paste0(trait_cols, ".rds")), readRDS))
results_df <- results_df[order(tolower(results_df$trait)), ]   # same trait order as the previous results file
rownames(results_df) <- NULL
write.table(results_df, results_out, col.names = TRUE, row.names = FALSE, quote = FALSE, sep = '\t')
log_msg(sprintf("Results table saved: %s (%d rows). DONE.", results_out, nrow(results_df)))