### Corresponding section: "Ancestral pre-wired sites enable tissue-specific regulatory co-option and selective activation" ###
### This script was written with assistance from Claude Opus 5.5 to improve runtime and memory usage. Results are always checked for biological accuracy ###

#### Pre-wiring, 30 TFBSs: stochastic character maps on 200 MrBayes posterior trees x 10 maps per tree ####

library(phytools)  
library(parallel)

setwd('/home/administrator/ExtraHDD2/Sid/z_TEMP_TE_SIMMAPPING_NEW/30_TRAIT_PREWIRING_ASR')

RNGkind("L'Ecuyer-CMRG")   
set.seed(1234)

#### Settings ####
matrix_file   <- "NEW_CRE_hATs_prewired_trinary_matrix_for_modelling_Oct2025.txt"
tree_file     <- "MrBayes_v4_posterior_200trees_rooted.rds"
aln_file      <- "All_Cat1_and_Cv1_hAT-Tip100.fasta"                                    
bindtab_file  <- "2SPECIES_Joint_Tip100_TE_TFBS_Ciiider_scan_footprint_bound_May2025.txt"
trait_col_idx <- 5:34
n_trees       <- 200
n_maps        <- 10
n_cores       <- parallel::detectCores()   # every thread on klauber
simmap_dir    <- "simmaps_per_trait_rootASR_MrBayes"
partial_dir   <- "rootASR_per_trait_MrBayes"
results_out   <- "AncRec_Prewired_30_TFBSs_rootASR_simmap_MrBayes_200trees_x10reps_per_map.txt"
summary_out   <- "AncRec_Prewired_30_TFBSs_rootASR_simmap_MrBayes_200trees_x10reps_summary.txt"
for (d in c(simmap_dir, partial_dir)) dir.create(d, showWarnings = FALSE)

logfile <- "progress_prewiring_30_rootASR_MrBayes.log"
log_msg <- function(msg) {
  full <- sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg)
  cat(full, "\n"); cat(full, "\n", file = logfile, append = TRUE)
}

#### Matrix column -> TFBS homology group (alignment locus) ####
site_group <- c(Arid3a = "L934", MEIS1 = "L878", NFIX = "L959", Arid3a.1 = "L138", SOX9 = "L1194",
                Arid3a.2 = "L1070", SOX10 = "L882", NFATC1 = "L1032", ATF4 = "L729", Arid3a.3 = "L1704",
                Ddit3Cebpa = "L116", Arid3a.4 = "L1610", SOX10.1 = "L994", NFATC1.1 = "L422", ZBTB26 = "L1303",
                NFATC1.2 = "L1446", Arid3a.5 = "L1636", Arid3a.6 = "L1669", JUN = "L720", TBX3 = "L1285",
                Dlx4 = "L816", Dlx4.1 = "L1620", TBX3.1 = "L47", Ddit3Cebpa.1 = "L755", TFAP4 = "L1564",
                Ddit3Cebpa.2 = "L30", Dlx4.2 = "L785", ZBTB26.1 = "L1456", SOX9.1 = "L1478", NFATC1.3 = "L211")

matrix_data <- read.table(matrix_file, header = TRUE)
trait_cols  <- colnames(matrix_data)[trait_col_idx]
stopifnot(length(trait_cols) == 30, all(trait_cols %in% names(site_group)))
log_msg(sprintf("Cores: %d | Traits (%d): %s", n_cores, length(trait_cols), paste(trait_cols, collapse = ", ")))

#### Alignment span + motif length of each site (from the binding table) ####
bindtab <- read.table(bindtab_file, header = TRUE)
bindtab <- bindtab[bindtab$TFBS_homology_group %in% site_group, ]
site_pos <- do.call(rbind, lapply(split(bindtab, bindtab$TFBS_homology_group), function(d)
  data.frame(TFBS_homology_group = d$TFBS_homology_group[1],
             start = min(d$TFBS_alignment_start), end = max(d$TFBS_alignment_end),
             motif_len = median(nchar(d$Sequence)))))
stopifnot(nrow(site_pos) == 30)

#### A copy covers a site if it has >= half the motif's length in bases within the site's span ####
aln <- toupper(as.character(read.dna(aln_file, format = "fasta", as.matrix = TRUE)))
stopifnot(max(site_pos$end) <= ncol(aln))
is_base <- aln %in% c("A", "C", "G", "T")
dim(is_base) <- dim(aln); rownames(is_base) <- rownames(aln)
stopifnot(all(matrix_data$Tip100 %in% rownames(is_base)))

covers <- sapply(trait_cols, function(t) {
  p <- site_pos[site_pos$TFBS_homology_group == site_group[[t]], ]
  rowSums(is_base[, p$start:p$end, drop = FALSE]) >= 0.5 * p$motif_len
})   # rows = copies, cols = sites; TRUE = copy has sequence at that site

#### Coding summary: how many copies are recoded as unknown per site ####
coding_summary <- do.call(rbind, lapply(trait_cols, function(t) {
  v   <- setNames(matrix_data[[t]] > 0, matrix_data$Tip100)
  cov <- covers[names(v), t]
  data.frame(site = t, group = site_group[[t]],
             present = sum(v), absent_covered = sum(!v & cov), absent_not_covered = sum(!v & !cov),
             present_but_gap = sum(v & !cov))     # should be ~0
}))
print(coding_summary)
write.table(coding_summary, "prewired30_coverage_recoding_summary_MrBayes.txt", sep = "\t", quote = FALSE, row.names = FALSE)
if (sum(coding_summary$present_but_gap) > 0.05 * sum(coding_summary$present))
  stop("Many 'present' calls fall on alignment gaps -- check the alignment file.")

#### 200 MrBayes trees (already rooted on the consensus) ####
trees <- readRDS(tree_file)
stopifnot(length(trees) == n_trees, !is.null(names(trees)))
trees <- lapply(trees, function(t) { t$edge.length[t$edge.length <= 0] <- 0.01; t })
log_msg(sprintf("Loaded %d trees (first: %s)", length(trees), names(trees)[1]))

# Stop if any parallel worker failed or died (NULL = killed, e.g. out of memory)
check_workers <- function(res, what, trait) {
  bad <- vapply(res, function(x) is.null(x) || inherits(x, "try-error"), logical(1))
  if (any(bad)) stop(what, ": ", trait, ": ", sum(bad), " of ", length(res),
                     " failed. Lower n_cores and rerun; finished traits are kept.")
}

#### State at the root of one map ####
root_state <- function(sim) {
  st <- getStates(sim, type = "nodes")
  unname(st[as.character(Ntip(sim) + 1)])
}

#########################################################################
#### Main loop: 10 maps on each of 200 trees, root state per map    ####
#########################################################################
for (trait in trait_cols) {
  out_path <- file.path(partial_dir, paste0(trait, ".rds"))
  if (file.exists(out_path)) { log_msg(sprintf("Already done, skipping: %s", trait)); next }
  t_start <- Sys.time()
  
  # Tip probabilities: present -> (0,1); absent with sequence -> (1,0); absent on a gap -> (0.5,0.5)
  v   <- setNames(as.numeric(matrix_data[[trait]] > 0), matrix_data$Tip100)
  cov <- covers[names(v), trait]
  xprob <- cbind("0" = ifelse(cov, 1 - v, 0.5), "1" = ifelse(cov, v, 0.5))
  xprob[v == 1, ] <- matrix(c(0, 1), nrow = sum(v == 1), ncol = 2, byrow = TRUE)   # present always stays present
  rownames(xprob) <- names(v)
  known <- xprob[, "1"] %in% c(0, 1)
  log_msg(sprintf("Starting: %s (present: %d, unknown: %d)", trait, sum(v == 1), sum(!known)))
  
  # Invariant among known tips: nothing to reconstruct
  if (length(unique(xprob[known, "1"])) < 2) {
    trait_df <- data.frame(trait = trait, sim = NA, tree_id = NA, root_state = NA,
                           q01 = NA, q10 = NA, note = "invariant known tips")
    saveRDS(trait_df, out_path); log_msg(sprintf("Invariant, skipped: %s", trait)); next
  }
  
  per_tree <- mclapply(seq_along(trees), function(t) {
    tree_t <- trees[[t]]
    tr     <- keep.tip(tree_t, intersect(tree_t$tip.label, rownames(xprob)))
    X      <- xprob[tr$tip.label, , drop = FALSE]
    sims   <- make.simmap(tree = tr, x = X, model = "SYM", Q = "mcmc",
                          nsim = n_maps, message = FALSE)
    lapply(seq_len(n_maps), function(k) {
      s <- sims[[k]]
      attr(s, "tree_id") <- names(trees)[t]
      s
    })
  }, mc.cores = n_cores)
  check_workers(per_tree, "Simmaps", trait)
  
  trait_sims <- unlist(per_tree, recursive = FALSE)
  stopifnot(length(trait_sims) == n_trees * n_maps)
  class(trait_sims) <- c("multiSimmap", "multiPhylo")
  saveRDS(trait_sims, file.path(simmap_dir, paste0(trait, ".rds")), compress = FALSE)
  
  trait_df <- data.frame(
    trait      = trait,
    sim        = seq_along(trait_sims),
    tree_id    = vapply(trait_sims, function(s) attr(s, "tree_id"), character(1)),
    root_state = vapply(trait_sims, root_state, character(1)),
    q01        = vapply(trait_sims, function(s) s$Q["0", "1"], numeric(1)),   # gain rate
    q10        = vapply(trait_sims, function(s) s$Q["1", "0"], numeric(1)),   # loss rate
    note       = NA)
  saveRDS(trait_df, out_path)
  log_msg(sprintf("Completed: %s (%.1f min) -- P(root present) = %.3f", trait,
                  as.numeric(difftime(Sys.time(), t_start, units = "mins")),
                  mean(trait_df$root_state == "1")))
  rm(per_tree, trait_sims, trait_df); invisible(gc())
}

#########################################################################
#### Results: per map, and per-trait summary                         ####
#########################################################################
asr_df <- do.call(rbind, lapply(file.path(partial_dir, paste0(trait_cols, ".rds")), readRDS))
write.table(asr_df, results_out, col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

ok <- !is.na(asr_df$root_state)
summary_df <- do.call(rbind, lapply(split(asr_df[ok, ], asr_df$trait[ok]), function(d) {
  per_tree <- tapply(d$root_state == "1", d$tree_id, mean)          # P(root present) within each tree
  data.frame(trait = d$trait[1],
             n_maps = nrow(d),
             P_root_present = mean(d$root_state == "1"),            # over all 2,000 maps
             per_tree_q2.5  = unname(quantile(per_tree, 0.025)),
             per_tree_q97.5 = unname(quantile(per_tree, 0.975)),
             median_q01 = median(d$q01), median_q10 = median(d$q10))
}))
summary_df <- summary_df[match(trait_cols, summary_df$trait), ]
summary_df <- summary_df[!is.na(summary_df$trait), ]
write.table(summary_df, summary_out, col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
print(summary_df)
log_msg(sprintf("Results saved: %s and %s. DONE.", results_out, summary_out))