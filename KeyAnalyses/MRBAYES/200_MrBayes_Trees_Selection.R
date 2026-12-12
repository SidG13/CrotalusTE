### This script was written with assistance from Claude Opus 5.5 to improve memory usage. Results are always checked for biological accuracy ###

library(ape)
setwd('/home/administrator/ExtraSSD2/Sid/z_TEMP_TE_SIMMAPPING_NEW/MrBayes/MrBayesNEW3')

prefix <- "All_Cat1_and_Cv1_hAT-Tip100_MrBayes_v4"
runs <- 1:6
burnin <- 0.25
samplefreq <- 1000
n_sample <- 200
outgroup <- "EMBOSS0001_Cv1-Cat1_hAT-Tip100_Consensus"
set.seed(1234)

# number of trees in each run
n_trees <- sapply(runs, function(r) {
  f <- paste0(prefix, ".run", r, ".t")
  as.integer(system(paste0("grep -c '^[[:space:]]*tree gen' ", f), intern = T))
})
stopifnot(length(unique(n_trees)) == 1)

max_gen <- (n_trees[1] - 1) * samplefreq   # first tree is gen 0
burnin_gen <- burnin * max_gen
n_burn <- burnin_gen / samplefreq + 1
n_post <- n_trees - n_burn
cat("Burn-in up to generation", burnin_gen, "\n")
print(data.frame(run = runs, total = n_trees, burnin = n_burn, kept = n_post))

# pick 200 trees at random from all post-burn-in trees
pool <- data.frame(run = rep(runs, n_post),
                   idx = unlist(mapply(function(b, n) b + seq_len(n - b), n_burn, n_trees, SIMPLIFY = F)))
picked <- pool[sort(sample(nrow(pool), n_sample)), ]
print(table(picked$run))

# pull those trees out of the .t files
header <- NULL
tree_lines <- c()
for (r in runs) {
  x <- readLines(paste0(prefix, ".run", r, ".t"))
  tree_rows <- grep("^[[:space:]]*tree gen", x)
  if (is.null(header)) header <- x[1:(tree_rows[1] - 1)]   # header + translate block
  sel <- x[tree_rows[picked$idx[picked$run == r]]]
  sel <- sub("tree gen\\.", paste0("tree run", r, "_gen."), sel)   # name trees by run + generation
  tree_lines <- c(tree_lines, sel)
}

tmp <- tempfile(fileext = ".nex")
writeLines(c(header, tree_lines, "end;"), tmp)
trees <- read.nexus(tmp)

# root on the consensus sequence
trees <- root(trees, outgroup = outgroup, resolve.root = T)
trees <- .uncompressTipLabel(trees)
stopifnot(length(trees) == n_sample, all(is.rooted(trees)), all(Ntip(trees) == 918))

saveRDS(trees, paste0("MrBayes_v4_posterior_", n_sample, "trees_rooted.rds"))
cat("Saved", length(trees), "trees\n")