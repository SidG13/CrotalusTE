# Corresponding section: "TFBS footprinting analyses"

library(tidyverse)
library(gggenes)
library(cowplot)
library(Biostrings)
library(ggrepel)
library(RColorBrewer)

setwd('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis')

#### Ciiider and TF analyses ####

ciiider_table <- read.csv('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/Joint_SVSP_nonSVSP_TE_ciiider_scan_2Species.csv')
name_conv <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/Ultimate_hAT-Tip100_name_conversion.txt', header = T)

ciiider_table_m <- ciiider_table %>% 
  left_join(name_conv, by = c('Gene.Name' = 'short_name')) 

# Name conversion table
#conv_tab <- ciiider_table_m %>% 
#  select(Gene.Name, NewName) %>% 
#  distinct()

# write.table(conv_tab, 'SVSPTip100_BlairNames_to_NewNames.txt', quote = F, col.names = F, row.names = F, sep = '\t')


#### Find kmers that correlate with feature class ####
setwd('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis')

alignment <- readDNAStringSet("/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/Joint_SVSP_nonSVSP_TE_alignment.fasta")

sequences <- as.character(alignment)

# Extract the sequence names
sequence_names <- names(alignment)

# Create a data frame
alignment_df <- data.frame(sequence_name = sequence_names, sequence = sequences)

alignment_df <- alignment_df %>% 
  mutate(sequence = gsub('-','', sequence)) %>% 
  mutate(class = case_when(
    grepl("SVSP", sequence_name) ~ "Ven",
    grepl("NonVen", sequence_name) ~ "NonVen",
    TRUE ~ "consensus")) %>% 
  filter(!grepl('consensus', class)) # remove consensus from classification

extract_kmers <- function(sequence, k) {
  sapply(1:(nchar(sequence) - k + 1), function(i) substr(sequence, i, i + k - 1))
}

alignment_df$kmers <- sapply(alignment_df$sequence, extract_kmers, k = 10) # extract kmers of length k

kmers_flat <- unlist(alignment_df$kmers)
# Get all unique k-mers across all sequences
all_kmers <- unique(kmers_flat)

# Create a function to count the frequency of each k-mer in a sequence
get_kmer_frequencies <- function(kmer_list, all_kmers) {
  kmer_freq <- table(kmer_list)
  # Match all possible kmers and fill with 0 where missing
  return(as.numeric(kmer_freq[all_kmers]))
}

# Create k-mer frequency matrix (ensure all sequences have same k-mers)
kmer_matrix <- sapply(alignment_df$kmers, get_kmer_frequencies, all_kmers = all_kmers)

# Convert matrix into a data frame
kmer_matrix <- data.frame(kmer_matrix)
rownames(kmer_matrix) <- all_kmers
kmer_matrix <- t(kmer_matrix)
kmer_matrix[is.na(kmer_matrix)] <- 0

# Add the class column
final_df <- cbind(alignment_df$class, kmer_matrix) # change from class to class2

final_df <- as.data.frame(final_df)

final_df$V1 <- as.factor(final_df$V1)

X <- final_df[, -1]  # All columns except the first one (class)
y <- final_df$V1   # The first column (class)

library(randomForest)
set.seed(1234)

class_weights <- c("NonVen" = 1, "Ven" = 386/37) # weight the more rare venom sequences higher proportional to their frequency
model <- randomForest(X, y, ntree = 500, mtry = sqrt(ncol(X)), importance = TRUE, classwt = class_weights)
importance_df <- as.data.frame(importance(model)) %>% 
  rownames_to_column('kmer')

importance_df$kmer_ciiider_hit <- sapply(importance_df$kmer, function(kmer) {
  any(grepl(kmer, ciiider_table_m$Sequence))  # TRUE if at least one match
})


importance_df$label <- ifelse(importance_df$Ven < 0, importance_df$kmer, NA) # venom importance

ggplot(importance_df, aes(x = NonVen, y = Ven)) +
  geom_point() +
  geom_text_repel(aes(label = label), na.rm = TRUE) +
  theme_bw() +
  xlab('kmer importance to non-venom class') +
  ylab('kmer importance to venom class')


final_df$V1 <- as.vector(y)
rownames(final_df) <- NULL

interesting_kmer_counts <- final_df[,c('V1', importance_df$label[!is.na(importance_df$label)])]

interesting_kmer_counts_d <- interesting_kmer_counts %>% 
  pivot_longer(cols = -V1, names_to = "kmer", values_to = "count") %>% 
  mutate(count = as.numeric(count)) %>% 
  mutate(count = if_else(count > 1, 1, count)) %>% 
  group_by(kmer, V1) %>% 
  summarise(count = sum(count), .groups = 'drop') %>% 
  mutate(num_seqs = if_else(V1 == 'Ven', 37, 386)) %>% # 37 venom sequences and 386 non venom sequences
  mutate(proportion = count / num_seqs) %>% 
  arrange(desc(proportion)) %>% 
  mutate(kmer = factor(kmer, levels = unique(kmer))) %>% 
  mutate(V1 = factor(V1, levels = c('Ven', 'NonVen'))) 

interesting_kmer_counts_d <- interesting_kmer_counts %>% 
  pivot_longer(cols = -V1, names_to = "kmer", values_to = "count") %>% 
  mutate(count = as.numeric(count)) %>% 
  mutate(count = if_else(count > 1, 1, count)) %>% 
  group_by(kmer, V1) %>% 
  summarise(count = sum(count), .groups = 'drop') %>% 
  mutate(num_seqs = if_else(V1 == 'Ven', 37, 386)) %>% # 37 venom sequences and 386 non venom sequences
  mutate(proportion = count / num_seqs) %>% 
  group_by(kmer) %>%
  summarise(
    Ven_proportion = proportion[V1 == "Ven"],
    NonVen_proportion = proportion[V1 == "NonVen"],
    difference = Ven_proportion - NonVen_proportion,
    .groups = 'drop'
  ) %>%
  # Arrange by descending difference
  arrange(desc(difference))

interesting_kmers <- interesting_kmer_counts_d %>% head(20) %>% pull(kmer)

#interesting_kmer_counts_d <- interesting_kmer_counts_d %>% 
#  filter(kmer %in% interesting_kmers)

interesting_kmer_counts_d <- interesting_kmer_counts_d %>%
  filter(kmer %in% interesting_kmers) %>% 
  pivot_longer(
    cols = c(Ven_proportion, NonVen_proportion),  # Columns to pivot
    names_to = "class",                            # New column for the original column names
    values_to = "proportion"                       # New column for the values
  ) %>%
  # Rename the Group values
  mutate(class = recode(class, 
                        Ven_proportion = "Ven", 
                        NonVen_proportion = "NonVen")) %>%
  # Sort by the original order of kmer
  mutate(kmer = factor(kmer, levels = unique(kmer))) %>%
  arrange(kmer)

# Create the bar plot
ggplot(interesting_kmer_counts_d, aes(x = kmer, y = proportion, fill = class)) +
  geom_bar(stat = "identity", position = "dodge") +  # Side-by-side bars
  theme_minimal() +
  labs(x = "kmer", y = "proportion of sequences with kmer", fill = "class") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +  # Rotate x labels
  scale_fill_manual(values = c('Ven' = brewer.pal(n = 8, name = "Dark2")[1], 'NonVen' = brewer.pal(n = 8, name = "Dark2")[2]))


importance_df$label <- ifelse(importance_df$kmer %in% interesting_kmers, importance_df$kmer, NA) # venom importance

ggplot(importance_df, aes(x = NonVen, y = Ven)) +
  geom_point() +
  geom_text_repel(aes(label = label), na.rm = TRUE) +
  theme_bw() +
  xlab('kmer importance to non-venom class') +
  ylab('kmer importance to venom class')


#### Incorporate Footprinting Analyses from 3 Hi-Depth ATAC-seq libraries ####
# Add TFBS coords to ciiider_table_m

# Carefully adjust TFBS start and end positions based on TFBS strand, and sequence strand

TFBS_df <- ciiider_table_m %>% 
  mutate(TFBS_start = case_when(Strand == '-1' & strand == '-' ~ end-End.Position-1,
                                Strand == '1' & strand == '+' ~ start+Start.Position,
                                Strand == '-1' & strand == '+' ~ start+Start.Position,
                                Strand == '1' & strand == '-' ~ end-End.Position-1)) %>% 
  mutate(TFBS_end = case_when(Strand == '-1' & strand == '-' ~ end-Start.Position,
                                Strand == '1' & strand == '+' ~ start+End.Position+1,
                                Strand == '-1' & strand == '+' ~ start+End.Position+1,
                                Strand == '1' & strand == '-' ~ end-Start.Position)) %>% 
  mutate(TFBS_strand = case_when(Strand == '-1' & strand == '-' ~ '+',
                              Strand == '1' & strand == '+' ~ '+',
                              Strand == '-1' & strand == '+' ~ '-',
                              Strand == '1' & strand == '-' ~ '-')) %>% 
  select(Gene.Name, Start.Position, End.Position, Transcription.Factor.Name, Transcription.Factor.ID, TFBS_strand, Core.Match.Score, Matrix.Match.Score, Sequence, chrom, TFBS_start, TFBS_end)

TFBS_df <- TFBS_df %>% 
  mutate(Species = case_when(grepl('Cv1', Gene.Name) ~ 'croVir3',
                             TRUE ~ 'croAtr2')) %>% 
  filter(!grepl('Consensus', Gene.Name))

# Use this to do Footprintining analysis with Tobias/Deeptools score extraction on Wendy/Robin
# write.table(TFBS_df %>% filter(Species == 'croVir3') %>% select(chrom, TFBS_start, TFBS_end), '~/Desktop/Joint_Tip100_TE_TFBS_scan_gencoords_croVir3_May2025.bed', col.names = F, row.names = F, sep = '\t', quote = F)
# write.table(TFBS_df %>% filter(Species == 'croAtr2') %>% select(chrom, TFBS_start, TFBS_end), '~/Desktop/Joint_Tip100_TE_TFBS_scan_gencoords_croAtr2_May2025.bed', col.names = F, row.names = F, sep = '\t', quote = F)

### Add footprinting things for Viridis first ###

footprint_thresholds_cv <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/TOBIAS_out_files/Cv1_3Viridis_hiDepth_footprint_score_thresholds.txt', header = T)
footprint_thresholds_cv <- footprint_thresholds_cv %>% 
  select(output_prefix, contains('mean_score'))

footprint_scores_cv <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/TOBIAS_out_files/Cv1_Joint_Tip100_TE_scan_AvgCounts.FootprintMatrix.3Viridis_hiDepth_NEW_May2025.txt', header = T)
footprint_scores_cv <- distinct(footprint_scores_cv) # sometimes, the same site gets fp scores that are the same, this fix is to reduce ambiguity

# Add footprint scores for TFBS loci to the TFBS_df from above

TFBS_df_fp_CROVIR <- TFBS_df %>% 
  filter(Species == 'croVir3') %>% 
  left_join(footprint_scores_cv, by = c('chrom'='chr', 'TFBS_start'='start', 'TFBS_end'='end'))

# Add footprint thresholds to the TFBS_df_fp
TFBS_df_fp_CROVIR <- TFBS_df_fp_CROVIR %>% 
  mutate(Transcription.Factor.Name = gsub('::','', Transcription.Factor.Name)) %>% # Fix for Ddit3::Cebpa
  mutate(output_prefix = paste(Transcription.Factor.Name, Transcription.Factor.ID, sep = '_')) %>% 
  left_join(footprint_thresholds_cv, by = 'output_prefix')

# Now assess binding by using the scores and thresholds, count the number of samples its bound
# B = bound, U = unbound
TFBS_df_fp_bound_CROVIR <- TFBS_df_fp_CROVIR %>% 
  mutate(CV1297_bound = case_when(CV1297_footprints > CV1297_footprints_mean_score ~ 'B',
                                  TRUE ~ 'U'),
         CV1298_bound = case_when(CV1298_footprints > CV1298_footprints_mean_score ~ 'B',
                                  TRUE ~ 'U'),
         CV1299_bound = case_when(CV1299_footprints > CV1299_footprints_mean_score ~ 'B',
                                  TRUE ~ 'U')) %>% 
  distinct()

# Remove unwanted columns and count the number of bound samples, if 2/3, consider bound
TFBS_df_fp_bound_CROVIR <- TFBS_df_fp_bound_CROVIR %>% 
  select(-contains('footprints')) %>% 
  mutate(
    bound_site = case_when(
      rowSums(select(., contains('bound')) == 'B') >= 2 ~ 'B',  # At least 2 'B's
      TRUE ~ 'U'  # Otherwise, 'U'
    )
  ) %>% 
  select(-contains('CV12'))


# This step removes the following duplicate type:
# The exact same site can have multiple TFs recognized (like CREB3 and CREB3L1)
# When this happens, one can be bound the other unbound based on the threshold
# In any case, if there are multiple TFs recognized, just take the one with the higher Matrix.Match.Score
TFBS_df_fp_bound_CROVIR <- TFBS_df_fp_bound_CROVIR %>%
  arrange(TFBS_start, TFBS_end, desc(Matrix.Match.Score)) %>%  # Sort by TFBS_start, TFBS_end, and score descending
  distinct(TFBS_start, TFBS_end, .keep_all = TRUE)

# Add site class (either venom or non-venom | promoter, enhancer, other)
TFBS_df_fp_bound_CROVIR <- TFBS_df_fp_bound_CROVIR %>% 
  left_join(name_conv %>% select(id, short_name), by = c('Gene.Name' = 'short_name'))


TFBS_df_fp_bound_CROVIR <- TFBS_df_fp_bound_CROVIR %>% 
  mutate(locus_class1 = case_when(
    grepl("_E", id) ~ "enhancer",
    grepl("_P", id) ~ "promoter",
    grepl("_O", id) ~ "other",
    TRUE ~ "NonVenom")) %>% 
  mutate(locus_class2 = case_when(
    grepl("SVSP", id) ~ "SVSP_associated",
    TRUE ~ "NonVenom"))

TFBS_df_fp_bound_CROVIR <- TFBS_df_fp_bound_CROVIR %>% 
  select(-id)

### Done Viridis ###

### Add footprinting things for Atrox now ###

footprint_thresholds_atr <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/TOBIAS_out_files/Cat1_3Atrox_hiDepth_footprint_score_thresholds.txt', header = T)
footprint_thresholds_atr <- footprint_thresholds_atr %>% 
  select(output_prefix, contains('mean_score'))

footprint_scores_atr <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/TOBIAS_out_files/Cat1_Joint_Tip100_TE_scan_AvgCounts.FootprintMatrix.3Atrox_hiDepth_NEW_May2025.txt', header = T)
footprint_scores_atr <- distinct(footprint_scores_atr) # sometimes, the same site gets fp scores that are the same, this fix is to reduce ambiguity

# Add footprint scores for TFBS loci to the TFBS_df from above

TFBS_df_fp_CROATR <- TFBS_df %>% 
  filter(Species == 'croAtr2') %>% 
  left_join(footprint_scores_atr, by = c('chrom'='chr', 'TFBS_start'='start', 'TFBS_end'='end'))

# Add footprint thresholds to the TFBS_df_fp
TFBS_df_fp_CROATR <- TFBS_df_fp_CROATR %>% 
  mutate(Transcription.Factor.Name = gsub('::','', Transcription.Factor.Name)) %>% # Fix for Ddit3::Cebpa
  mutate(output_prefix = paste(Transcription.Factor.Name, Transcription.Factor.ID, sep = '_')) %>% 
  left_join(footprint_thresholds_atr, by = 'output_prefix')

# Now assess binding by using the scores and thresholds, count the number of samples its bound
# B = bound, U = unbound
TFBS_df_fp_bound_CROATR <- TFBS_df_fp_CROATR %>% 
  mutate(CV1307_bound = case_when(CV1307_footprints > CV1307_footprints_mean_score ~ 'B',
                                  TRUE ~ 'U'),
         CV1311_bound = case_when(CV1311_footprints > CV1311_footprints_mean_score ~ 'B',
                                  TRUE ~ 'U'),
         CV1312_bound = case_when(CV1312_footprints > CV1312_footprints_mean_score ~ 'B',
                                  TRUE ~ 'U')) %>% 
  distinct()

# Remove unwanted columns and count the number of bound samples, if 2/3, consider bound
TFBS_df_fp_bound_CROATR <- TFBS_df_fp_bound_CROATR %>% 
  select(-contains('footprints')) %>% 
  mutate(
    bound_site = case_when(
      rowSums(select(., contains('bound')) == 'B') >= 2 ~ 'B',  # At least 2 'B's
      TRUE ~ 'U'  # Otherwise, 'U'
    )
  ) %>% 
  select(-contains('CV13'))


# This step removes the following duplicate type:
# The exact same site can have multiple TFs recognized (like CREB3 and CREB3L1)
# When this happens, one can be bound the other unbound based on the threshold
# In any case, if there are multiple TFs recognized, just take the one with the higher Matrix.Match.Score
TFBS_df_fp_bound_CROATR <- TFBS_df_fp_bound_CROATR %>%
  arrange(TFBS_start, TFBS_end, desc(Matrix.Match.Score)) %>%  # Sort by TFBS_start, TFBS_end, and score descending
  distinct(TFBS_start, TFBS_end, .keep_all = TRUE)

# Add site class (either venom or non-venom | promoter, enhancer, other)
TFBS_df_fp_bound_CROATR <- TFBS_df_fp_bound_CROATR %>% 
  left_join(name_conv %>% select(id, short_name), by = c('Gene.Name' = 'short_name'))


TFBS_df_fp_bound_CROATR <- TFBS_df_fp_bound_CROATR %>% 
  mutate(locus_class1 = case_when(
    grepl("_E", id) ~ "enhancer",
    grepl("_P", id) ~ "promoter",
    grepl("_O", id) ~ "other",
    TRUE ~ "NonVenom")) %>% 
  mutate(locus_class2 = case_when(
    grepl("SVSP", id) ~ "SVSP_associated",
    TRUE ~ "NonVenom"))

TFBS_df_fp_bound_CROATR <- TFBS_df_fp_bound_CROATR %>% 
  select(-id)

### Merge the ATROX AND VIRIDIS DATA TOGETHER ###
TFBS_df_fp_bound_2SPECIES <- rbind(TFBS_df_fp_bound_CROVIR, TFBS_df_fp_bound_CROATR)

#### Add alignment positions to sequences to understand homology ####
# Function to calculate adjusted position in alignment based on gaps

alignment <- readDNAStringSet("/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/z_Figures/Figure_croVir-croAtr_SVSP_TE_comparison/All_Cat1_and_Cv1_hAT-Tip100.fasta")

raw_alignment <- as.data.frame(alignment) %>% 
  rownames_to_column(var = 'sequence_name')
raw_alignment$sequence_name <- names(alignment)

raw_alignment <- raw_alignment %>% 
  dplyr::rename(whole_sequence = 'x')

TFBS_df_fp_bound_seq_2SPECIES <- TFBS_df_fp_bound_2SPECIES %>% 
  left_join(raw_alignment, by = c('Gene.Name' = 'sequence_name'))

adjust_position <- function(ungapped_pos, alignment_seq) {
  # Ensure alignment_seq is treated as a character string
  alignment_seq <- as.character(alignment_seq)
  
  # Remove gaps ('-') from the alignment sequence
  no_gaps_seq <- gsub("-", "", alignment_seq)
  
  # Check if the ungapped position is within bounds
  if (ungapped_pos > nchar(no_gaps_seq)) {
    stop("Ungapped position exceeds the length of the sequence without gaps")
  }
  
  # The ungapped position should now correspond to an actual position in the alignment
  # We need to find where in the alignment the ungapped position corresponds
  gap_count <- 0
  alignment_pos <- 0
  
  # Traverse through the alignment sequence, counting how many non-gap characters
  # occur before the ungapped position
  for (i in 1:nchar(alignment_seq)) {
    if (substr(alignment_seq, i, i) != "-") {
      gap_count <- gap_count + 1
    }
    
    if (gap_count == ungapped_pos) {
      alignment_pos <- i
      break
    }
  }
  
  return(alignment_pos)
}

TFBS_df_fp_bound_seq_2SPECIES$Gene.Name[1]
adjust_position(50, TFBS_df_fp_bound_seq_2SPECIES$whole_sequence[1]) # check to see this converts an ungapped to gapped position correctly in Aliview

# Adjust the Ciiider TFBSs position to the alignment position
TFBS_df_fp_bound_seq_2SPECIES <- TFBS_df_fp_bound_seq_2SPECIES %>%
  rowwise() %>%
  mutate(
    # Adjust start position based on alignment sequence
    TFBS_alignment_start = adjust_position(Start.Position+1, whole_sequence), # adjust for indexing
    
    # Adjust end position based on alignment sequence
    TFBS_alignment_end = adjust_position(End.Position+1, whole_sequence) # adjust for indexing
  ) %>% 
  mutate(TFBS_alignment_start = if_else(TFBS_alignment_end < TFBS_alignment_start, TFBS_alignment_end, TFBS_alignment_start),
         TFBS_alignment_end = if_else(TFBS_alignment_end < TFBS_alignment_start, TFBS_alignment_start, TFBS_alignment_end))

TFBS_df_fp_bound_seq_hom_2SPECIES <- TFBS_df_fp_bound_seq_2SPECIES %>% 
  mutate(temp = paste(TFBS_alignment_start, TFBS_alignment_end)) %>%  # Create a temp column combining start and end
  group_by(temp) %>%  # Group by the combined column
  mutate(TFBS_homology_group = paste0('L', cur_group_id())) %>%  # Assign a unique group ID to each unique pair
  ungroup() %>%  # Remove grouping
  select(-temp, -whole_sequence)

# What does the distribution of TFBS conservation look like? 
freq_table <- as.data.frame(table(TFBS_df_fp_bound_seq_hom$TFBS_homology_group))
freq_table <- freq_table %>% 
  mutate(Freq = Freq / length(unique(TFBS_df_fp_bound_seq_hom$Gene.Name)))

p1 <- ggplot(freq_table, aes(x = Freq)) +
  geom_histogram(fill = "steelblue", color = "black") +
  labs(y = "Frequency of\nhomologous TFBS",
       x = "Proportion of\nCv1-hAT-Tip100\nsequences with homologous TFBS") +
  theme_minimal()

# What TFs do the most deeply conserved homologous sites belong to? AKA which TFBS should you not mess with? #
TF_freq_table <- freq_table %>% 
  arrange(desc(Freq)) %>% 
  slice_head(n = 100) %>% # Take the 100 most deeply conserved TFBSs, what TFs do these 100 correspond to?
  left_join(TFBS_df_fp_bound_seq_hom %>% select(Transcription.Factor.Name, TFBS_homology_group), by = c('Var1' = 'TFBS_homology_group')) %>% 
  distinct()

TF_freq_table <- as.data.frame(sort(table(TF_freq_table$Transcription.Factor.Name)))
p2 <- ggplot(TF_freq_table, aes(x = Var1, y = Freq)) +
  geom_bar(stat = "identity") +
  labs(x = "Transcription Factor",
       y = "Number of distinct homologous TFBSs") +
  coord_flip() + # Flip the axes to make the labels easier to read
  theme_minimal() +
  theme(legend.position = "none")

plot_grid(p1,p2, nrow = 1, labels = c('A','B'))

rm(freq_table, p1, TF_freq_table, p2, TFBS_df, TFBS_df_fp, TFBS_df_fp_bound, TFBS_df_fp_bound_seq)

write.table(TFBS_df_fp_bound_seq_hom_2SPECIES, 'TOBIAS_out_files/2SPECIES_Joint_Tip100_TE_TFBS_Ciiider_scan_footprint_bound_May2025.txt', row.names = F, col.names = T, quote = F, sep = '\t')

#### Make a binary matrix of TFBS binding at homologous loci ####
TFBS_df_fp_bound_seq_hom_2SPECIES <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/TOBIAS_out_files/2SPECIES_Joint_Tip100_TE_TFBS_Ciiider_scan_footprint_bound_May2025.txt', header = T)
bin_mat <- TFBS_df_fp_bound_seq_hom_2SPECIES %>% 
  select(Gene.Name, bound_site, TFBS_homology_group) %>% 
  mutate(bound_site = ifelse(bound_site == "B", 1, 0)) %>% 
  distinct() %>% 
  pivot_wider(
    names_from = TFBS_homology_group,  # Use homology groups as column names
    values_from = bound_site,  # The presence/absence of binding site
    values_fill = list(bound_site = NA)  # Fill missing combinations with NA
  )

bin_mat <- bin_mat %>% 
  as.data.frame() %>% 
  column_to_rownames('Gene.Name')

bin_mat[is.na(bin_mat)] <- 0
write.table(bin_mat, 'TOBIAS_out_files/2SPECIES_Joint_Tip100_TE_TFBS_Ciiider_scan_footprint_bound_binMat_May2025.txt', row.names = T, col.names = T, quote = F, sep = '\t')

bin_mat <- read.table('TOBIAS_out_files/2SPECIES_Joint_Tip100_TE_TFBS_Ciiider_scan_footprint_bound_binMat_May2025.txt', header = T)


# Make trin_mat 
binding_table <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/TOBIAS_out_files/2SPECIES_Joint_Tip100_TE_TFBS_Ciiider_scan_footprint_bound_May2025.txt', header = T)

### Draw binding pattern on tree ###
bin_mat <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/TOBIAS_out_files/2SPECIES_Joint_Tip100_TE_TFBS_Ciiider_scan_footprint_bound_binMat_May2025.txt', header = T)

# Make a trinary matrix (0 = site is not present, 1 = site is present but unbound, 2 = site is present and bound)
trin_mat <- matrix(0, nrow = nrow(bin_mat), ncol = ncol(bin_mat),
                   dimnames = list(rownames(bin_mat), colnames(bin_mat)))

# Create a lookup table for fast matching
binding_lookup <- binding_table[, c("Gene.Name", "TFBS_homology_group", "bound_site")]
binding_lookup$key <- paste(binding_lookup$Gene.Name, binding_lookup$TFBS_homology_group, sep = "_")

# Use apply to go through rows and columns
trin_mat[] <- apply(expand.grid(rownames(bin_mat), colnames(bin_mat)), 1, function(rc) {
  gene <- rc[1]
  tfbs <- rc[2]
  
  # Create the lookup key
  lookup_key <- paste(gene, tfbs, sep = "_")
  
  # Check if key exists in binding_lookup
  match_row <- binding_lookup[binding_lookup$key == lookup_key, ]
  
  # Assign values based on conditions
  if (nrow(match_row) == 0) {
    return(0)
  } else if (match_row$bound_site == "B") {
    return(2)
  } else {
    return(1)
  }
})

trin_mat <- apply(trin_mat, c(1, 2), as.factor)
write.table(trin_mat, '/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/TOBIAS_out_files/2SPECIES_Joint_Tip100_TE_TFBS_Ciiider_scan_footprint_bound_trinMat_May2025', col.names = T, row.names = T, quote = F, sep = '\t')



#### Try MCA not PCA ####
library(FactoMineR)

test_mca <- trin_mat %>%
  as.data.frame() %>% 
  mutate(across(everything(), as.factor))

# Perform MCA
mca_result <- MCA(test_mca, graph = FALSE)

# Step 1: Get the coordinates of individuals (rows) from MCA
ind_coords <- as.data.frame(mca_result$ind$coord)

# Step 2: Get the coordinates of variables (columns) from MCA
var_coords <- as.data.frame(mca_result$var$coord)

colnames(ind_coords) <- gsub(" ", ".", colnames(ind_coords))
colnames(var_coords) <- gsub(" ", ".", colnames(var_coords))

# Step 3: Create a ggplot visualization for individuals (rows)
ind_coords <- ind_coords %>% rownames_to_column(var = 'Gene.Name') %>% 
  left_join(TFBS_df_fp_bound_seq_hom_2SPECIES %>% select(Gene.Name, locus_class2) %>% distinct(), by = 'Gene.Name')
ind_coords <- ind_coords %>% 
  mutate(Label = if_else(Dim.1 > 0, Gene.Name, NA_character_))
ind_coords$Label <- gsub(".*Tip100_([A-Za-z0-9_]+).*", "\\1", ind_coords$Label)

# Percentage of bound TFBSs
perc_bound <- as.data.frame(rowSums(bin_mat)/ncol(bin_mat)) %>% rownames_to_column('Gene.Name') 
colnames(perc_bound)[2] <- 'perc_bound'
ind_coords <- ind_coords %>% left_join(perc_bound)

ggplot(ind_coords, aes(x = Dim.1, y = Dim.2)) +
  geom_point(aes(color = perc_bound, shape = factor(locus_class2)), size = 3) +
  #geom_text(aes(label = Label), vjust = -0.5, size = 3, color = "black") +
  scale_color_viridis_c(option = "magma") +
  labs(x = "Dim. 1",
       y = "Dim. 2") +
  theme_minimal()

# Specify the rows of interest (e.g., rows 1, 2, and 3)
grep('_40', rownames(bin_mat))

rows_of_interest <- c(270)

# Identify columns meeting the condition
unique_columns <- apply(bin_mat, 2, function(col) {
  # Extract the values for the rows of interest
  values_in_rows <- col[rows_of_interest]
  
  # Extract the values for all other rows
  other_rows <- setdiff(1:nrow(bin_mat), rows_of_interest)
  values_in_others <- col[other_rows]
  
  # Check if the pattern in the rows of interest is consistent
  # and the other rows have opposite values
  all(values_in_rows == values_in_rows[1]) && all(values_in_others != values_in_rows[1])
})
View(bin_mat[,which(unique_columns)])

View(TFBS_df_fp_bound_seq_hom %>% 
       filter(TFBS_homology_group %in% names(which(unique_columns))))


