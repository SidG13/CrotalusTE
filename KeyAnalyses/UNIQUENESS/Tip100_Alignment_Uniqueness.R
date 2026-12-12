setwd('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/z_Figures/Figure_Uniqueness')

library(tidyverse)
library(ape)

alignment <- read.dna('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/z_Figures/Figure_croVir-croAtr_SVSP_TE_comparison/All_Cat1_and_Cv1_hAT-Tip100.fasta', format = 'fasta')

# DNAbin → character
aln_mat <- as.character(as.matrix(alignment))

# Remove first sequence
aln_mat <- aln_mat[-1, , drop = FALSE]

window_size <- 150
aln_length <- ncol(aln_mat)

window_pos <- seq_len(aln_length - window_size + 1)
uniqueness <- numeric(length(window_pos))

for (idx in seq_along(window_pos)) {
  
  i <- window_pos[idx]
  
  # take window of alignment
  window <- aln_mat[, i:(i + window_size - 1), drop = FALSE]
  
  # remove gap seqs (all seqs are gaps)
  keep <- apply(window, 1, function(x) any(x != "-"))
  window <- window[keep, , drop = FALSE]
  
  if (nrow(window) <= 1) {
    uniqueness[idx] <- NA
    next
  }
  
  seqs <- apply(window, 1, function(x) {
    paste0(x[x != "-"], collapse = "")
  })
  
  # Drop empty sequences after gap removal
  seqs <- seqs[nchar(seqs) > 0]
  
  if (length(seqs) <= 1) {
    uniqueness[idx] <- NA
    next
  }
  
  # 4. Uniqueness
  counts <- table(seqs)
  uniqueness[idx] <- 1 - (max(counts) / length(seqs))
}

df <- data.frame(
  window = window_pos,
  uniqueness = uniqueness
)

ggplot(df, aes(x = window, y = uniqueness)) +
  geom_line() +
  geom_hline(yintercept = mean(df$uniqueness, na.rm = TRUE), color = "red", linewidth = 1) +
  labs(
    x = "Window position (bp)",
    y = "Uniqueness",
    title = "150 bp rolling window uniqueness"
  ) +
  theme_bw()


#### Uniqueness of copies within genome ####
svsp_mat <- aln_mat[grepl('SVSP', rownames(aln_mat)), , drop = FALSE]
species  <- if_else(grepl('Cv1', rownames(svsp_mat)), 'Cv', 'Cat')

# Full ungapped sequence of each copy
seqs <- apply(svsp_mat, 1, function(x) paste0(x[x != "-"], collapse = ""))
key  <- paste(species, seqs)    # identical only counts within the same genome

per_copy <- data.frame(
  copy      = rownames(svsp_mat),
  species   = species,
  len_bp    = nchar(seqs),
  duplicate = duplicated(key) | duplicated(key, fromLast = TRUE)
)

table(per_copy$duplicate)
per_copy %>% filter(duplicate) %>% arrange(species, len_bp)

