# Corresponding section: The addition of novel TFBSs re-wires hAT-Tip100 function by enhancing CRE activity #

library(tidyverse)
library(ggpmisc)
library(GenomicRanges)
library(DESeq2)
library(chromVAR)
library(ggcoverage)
library(scales)
library(gggenes)
library(RColorBrewer)
library(vcfR)

setwd('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/z_Figures/Figure_Population_Level_Variation')

#### C atrox GEX-ATAC correlations ####
SVSP.start <- 11842991
SVSP.end <- 12994751

atac <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/z_Figures/Figure_Population_Level_Variation/AvgCounts.AllSample_Atrox_mergedPeaks_merge-d100.Mar2025.txt', header = T)

# Quick cheeky little DESeq2 run #
atac <- atac %>% 
  rename_with(~ sub("[_.].*", "", .x)) %>% 
  mutate(rownames = paste0(chr, ':', start, '-', end)) %>% 
  column_to_rownames('rownames') %>% 
  select(-chr, -start, -end)

atac <- round(atac)

colData <- data.frame(
  Sample = colnames(atac),
  Population = ifelse(grepl('CV12', colnames(atac)), 'ARZ', 'TEX'),
  Population2 = ifelse(grepl('CV1307', colnames(atac)), 'DFW',
                       ifelse(grepl('CV12', colnames(atac)), 'ARZ', 'WTX'))
)

dds <- DESeqDataSetFromMatrix(
  countData = atac,
  colData = colData,
  design = ~ Population  # Compare populations
)

dds <- DESeq(dds)
DARs <- results(dds, contrast = c("Population", "ARZ", "TEX"))

SVSP_DARs <- DARs %>% 
  as.data.frame() %>% 
  arrange(padj) %>% 
  rownames_to_column('peak') %>% 
  separate(peak, into = c('chr', 'coords'), sep = ':') %>% 
  separate(coords, into = c('start', 'end'), sep = '-') %>% 
  filter(chr == 'scaffoldmi1') %>% 
  filter(start >= SVSP.start & end <= SVSP.end) %>% 
  mutate(peak = paste0(chr, ':', start, '-', end)) %>% 
  filter(padj < 0.05)

# write.table(SVSP_DARs, 'Catrox_SVSP_DARs.txt', col.names = T, row.names = F, quote = F, sep = '\t')
SVSP_DARs <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/z_Figures/Figure_Population_Level_Variation/Catrox_SVSP_DARs.txt', header = T)

## Run DESeq2 on RNA ##
rawCounts <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/RNA_things/All_croAtr_VG_featurecounts_11.20.24.txt', header = T)
colnames(rawCounts) <- colnames(rawCounts) %>% str_remove_all('X.home.administrator.ExtraSSD2.Sid.Crotalus_atrox_genomics.4_RNAseq.2_STAR_outs.|_Aligned.sortedByCoord.out.bam|_[\\d]+')
rawCounts <- rawCounts[,-c(2:6)]
row.names(rawCounts) <- rawCounts$Geneid
rawCounts <- rawCounts[,c(-1)]
colData2 <- colData %>% 
  mutate(Population3 = if_else(Population2 %in% c('ARZ', 'DFW'), 'G1', 'G2'))

dds_RNA <- DESeqDataSetFromMatrix(
  countData = rawCounts,
  colData = colData2,
  design = ~ Population  # Compare populations
)

dds_RNA <- DESeq(dds_RNA)
DEGs <- as.data.frame(results(dds_RNA, contrast = c("Population", "ARZ", "TEX")))
DEGs <- DEGs %>% 
  arrange(pvalue) %>% 
  rownames_to_column('gene') %>% 
  filter(grepl('SVSP', gene)) # SVSP9 is DEG


### Done DESEQ2 ###
atac_gr <- atac %>% 
  rownames_to_column('peak') %>% 
  separate(peak, into = c('chr', 'coords'), sep = ':') %>% 
  separate(coords, into = c('start', 'end'), sep = '-') %>% 
  select(-contains('CV'))

atac_gr <- GRanges(
  seqnames = atac_gr$chr,
  ranges = IRanges(start = as.numeric(atac_gr$start), end = as.numeric(atac_gr$end))
)

tip_gr <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/Ultimate_hAT-Tip100_name_conversion.txt', header = T)
tip_gr <- tip_gr %>% 
  filter(species == 'croAtr2') %>% 
  select(chrom, start, end, id)

tip_gr <- GRanges(
  seqnames = tip_gr$chrom,
  ranges = IRanges(start = tip_gr$start, end = tip_gr$end),
  name = tip_gr$id
)

overlaps <- findOverlaps(tip_gr, atac_gr)
overlaps_df <- cbind(as.data.frame(tip_gr[queryHits(overlaps)]),
  as.data.frame(atac_gr[subjectHits(overlaps)]))

colnames(overlaps_df) <- c("chr", "TE_start", "TE_end", "width", "strand", "TE_name", "seqnames", "peak_start", "peak_end", "width", "strand")

overlaps_df <- overlaps_df %>% 
  select(chr, TE_start, TE_end, TE_name, peak_start, peak_end)

# Filter for peaks that overlap Tip100s
atac_f_tip100 <- atac %>% 
  filter(rownames(.) %in% paste0(overlaps_df$chr, ':', overlaps_df$peak_start,'-', overlaps_df$peak_end))


## GEX ##
gex <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/z_Figures/Figure_Population_Level_Variation/All_croAtr2_DESeq2_VSTcounts_Nov2024.txt')
gex <- gex %>% 
  filter(grepl('SVSP', rownames(.))) %>% 
  filter(!grepl('SVSP-29', rownames(.))) # Remove SVSP-29

all(colnames(atac_f_tip100) == colnames(gex))

# Correlation tests #
cor_results <- matrix(NA, nrow=nrow(atac_f_tip100), ncol=nrow(gex),
                      dimnames = list(rownames(atac_f_tip100), rownames(gex)))

p_values <- matrix(NA, nrow=nrow(atac_f_tip100), ncol=nrow(gex),
                   dimnames = list(rownames(atac_f_tip100), rownames(gex)))

# Compute correlation and p-values for each ATAC peak vs. each GEX gene
for (i in 1:nrow(atac_f_tip100)) {
  for (j in 1:nrow(gex)) {
    test <- cor.test(as.numeric(atac_f_tip100[i, ]), as.numeric(gex[j, ]), method = "pearson")
    cor_results[i, j] <- test$estimate
    p_values[i, j] <- test$p.value      
  }
}

cor_df <- as.data.frame(as.table(cor_results))
colnames(cor_df) <- c("ATAC_Peak", "Gene", "Correlation")

# Convert p-values into a data frame
pval_df <- as.data.frame(as.table(p_values))
colnames(pval_df) <- c("ATAC_Peak", "Gene", "P_Value")

# Merge correlation and p-value data
results_df <- merge(cor_df, pval_df, by = c("ATAC_Peak", "Gene"))

# Adjust p-values for multiple testing
results_df$Adjusted_P <- p.adjust(results_df$P_Value, method = "BH")

# Sort by adjusted p-value and check if the ATAC-seq peak is a DAR
top_results <- results_df %>%
  arrange(Adjusted_P) %>%
  mutate(DAR = case_when(ATAC_Peak %in% SVSP_DARs$peak ~ 'YES',
                         TRUE ~ 'NO')) %>% 
  filter(DAR == 'YES') %>% 
  filter(Adjusted_P < 0.05)

gex <- gex %>% 
  rownames_to_column('gene') %>% 
  mutate(class = 'GEX') %>% 
  pivot_longer(cols = matches('CV'), names_to = 'Sample', values_to = 'GEX') %>% 
  select(-class)

atac_f_tip100 <- atac_f_tip100 %>% 
  rownames_to_column('peak') %>% 
  mutate(class = 'ATAC') %>% 
  pivot_longer(cols = matches('CV'), names_to = 'Sample', values_to = 'ATAC') %>% 
  select(-class)


# Make plots
# Make plots
plots <- list()

for (i in 1:nrow(top_results)) {
  
  gex_for_df <- gex %>% 
    filter(gene == as.character(top_results$Gene[i]))
  
  atac_for_df <- atac_f_tip100 %>% 
    filter(peak == as.character(top_results$ATAC_Peak[i]))
  
  GEX_ATAC_df <- gex_for_df %>% 
    left_join(atac_for_df) %>% 
    mutate(Population = case_when(
      grepl('CV1307', Sample) ~ 'DFW',
      grepl('CV12', Sample) ~ 'ARZ',
      TRUE ~ 'WTX'),
      Pop = ifelse(Population == 'WTX', 'WTX', 'ARZ_DFW'))   # structure covariate
  
  # Population-adjusted model
  m_adj  <- lm(GEX ~ log(ATAC) + Pop, data = GEX_ATAC_df)
  adj_b  <- coef(m_adj)["log(ATAC)"]
  adj_p  <- summary(m_adj)$coefficients["log(ATAC)", "Pr(>|t|)"]
  adj_lab <- sprintf("Population-adjusted: \u03b2 = %.2f, p = %.2g", adj_b, adj_p)
  
  # Generate plot
  p <- GEX_ATAC_df %>% 
    ggplot(aes(x = log(ATAC), y = GEX)) +
    geom_point(aes(color = Population)) +
    ggrepel::geom_text_repel(aes(label = Sample), size = 3) +
    geom_smooth(method = "lm", se = FALSE, color = "black", linetype = 'dashed', formula = y ~ x) +
    stat_poly_eq(formula = y ~ x) +
    annotate("text", x = Inf, y = -Inf, hjust = 1.05, vjust = -0.6, size = 3, label = adj_lab) +
    labs(
      x = paste0("log(accessibility) at\n", as.character(top_results$ATAC_Peak[i])),
      y = paste0(as.character(top_results$Gene[i]), "\nmRNA expression (VST counts)")
    ) +
    scale_color_manual(values = c("ARZ" = "#C62127",
                                  "DFW" = "#212F64",
                                  "WTX" = "#A08500")) +
    theme_bw()
  
  plots[[i]] <- p
}

# Use plot_grid to arrange plots in 3 rows
cowplot::plot_grid(plotlist = plots, ncol = 2)

#### Find variants that are in the top correlated peaks ####
top_results_bed <- top_results %>% 
  separate(ATAC_Peak, into = c('chr', 'coords'), sep = ':') %>% 
  separate(coords, into = c('start', 'end'), sep = '-') %>% 
  select(chr, start, end)

#write.table(top_results_bed, 'top_results.bed', quote = F, sep = '\t', row.names = F, col.names = F)

# Use this to subset the VCF: 
# bedtools intersect -header -a atrox_venom.biallelic.missing_corrected.SNPs.2025.05.13.vcf.gz -b top_results.bed > atrox_variants_in_interesting_peaks.vcf

vcf <- read.vcfR('atrox_variants_in_interesting_peaks.vcf')
gt <- extract.gt(vcf)
chrom <- vcf@fix[,1]
pos <- vcf@fix[,2] 
variant_ids <- paste(chrom, pos, sep = ":")
dups <- duplicated(variant_ids)
gt <- gt[!dups, ]

pop_group <- c("ARZ-DFW", "ARZ-DFW", "ARZ-DFW", "ARZ-DFW", 'ARZ-DFW', 'ARZ-DFW', 'WTX', 'WTX', 'WTX', 'WTX', 'WTX')

all_same <- function(x) {
  x <- na.omit(x)
  length(unique(x)) == 1 && length(x) > 0
}

# For each variant (row), check if all genotypes are identical within each pop_group
variant_pass <- apply(gt, 1, function(genotypes) {
  group1_gt <- genotypes[pop_group == "ARZ-DFW"]
  group2_gt <- genotypes[pop_group == "WTX"]
  
  all_same(group1_gt) && all_same(group2_gt) && (unique(group1_gt) != unique(group2_gt))
})

# Subset variants that perfectly segregate by pop_group
gt_segregating <- gt[variant_pass, ]


#### Make ATAC-GEX plot ####
peakfile <- '/Volumes/SeagatePortableDrive/snake_genomes/Crotalus_atrox/AllSample_Atrox_mergedPeaks_trim.srt.nodup.no_chrM_MT.tn5.pval0.01.300K.merge-d100.sorted.bed'
peaks <- getPeaks(peakfile, sort_peaks = FALSE)

# Load data and plot
track.folder = '/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/z_Figures/Figure_Population_Level_Variation/atrox_atac_normed_bws'

# Add BAM info
sample.meta = data.frame(SampleName = gsub('.bw', '' , grep('bw$', list.files(track.folder), value = T))) # change from bw/bam
sample.meta <- sample.meta %>% 
  mutate(Type = str_extract(SampleName, "^[^_]+")) %>% 
  mutate(Group = c("ARZ", "ARZ", "ARZ", "ARZ", 'ARZ', 'ARZ', 'ARZ', 'DFW', 'WTX', 'WTX', 'WTX', 'WTX', 'WTX'))

# load regions of interest from bam files
chrom = "scaffoldmi1"
start_pos = floor(12166624 / 100 ) * 100 
end_pos = ceiling(12173374 / 500 ) * 500
track.df = LoadTrackFile(track.folder = track.folder, format = "bw", # change to bam/bw
                         bamcoverage.path = '/Users/sidgopalan/miniconda3/bin/bamCoverage',
                         meta.info = sample.meta,
                         single.nuc = F, # change to T for BAM, F for BigWig
                         region = paste0(chrom, ':', start_pos, '-', end_pos) # short hand for getting a region, change "region" to single.nuc.region for BAM, "region" for
)


peak_shift <- 0
rect <- as.data.frame(peaks) %>% 
  select(start, end) %>% 
  mutate(start = start + peak_shift, end = end + peak_shift) %>% 
  mutate(Type = 'CV1249') %>% 
  dplyr::slice(599543) # keep only SVSP9 promoter peak

arrows <- data.frame(
  stringsAsFactors = FALSE,
             start = c(12167358L,12167910L,12168980L,
                       12170291L,12172327L,12172815L),
               end = c(12167753L,12167961L,12169130L,
                       12170550L,12172472L,12172988L),
              Type = c("CV1249","CV1249","CV1249",
                       "CV1249","CV1249","CV1249")
)

#p3 <-
p_atac <- ggplot() +
  theme_minimal() +
  geom_col(data = track.df, aes(x = start, y = score, fill = Group)) +
  annotate(geom = "rect",
           xmin = rect$start,
           xmax = rect$end,
           ymin = -Inf,
           ymax = +Inf,
           alpha = 0.2) +
  geom_gene_arrow(data = arrows, inherit.aes = F, aes(xmin = start, xmax = end, y = 40, fill="blue"), arrowhead_height = grid::unit(2, "mm"), arrow_body_height = grid::unit(1, "mm")) +
  facet_wrap(~factor(Type, levels = sample.meta$Type), ncol = 1, strip.position = "right") + # scales = "free_y"
  scale_x_continuous(limits = c(start_pos,end_pos), expand = c(0,0), labels = label_number(scale = 1e-6), breaks = pretty_breaks(n=3)) +
  scale_y_continuous(breaks = pretty_breaks(n=2)) +
  theme(legend.position = "bottom",
        legend.direction = "horizontal",
        plot.margin = margin(10,5,5,5),
        #strip.text.y = element_blank()
  ) +
  guides(fill = guide_legend(nrow = 1, title = NULL)) +
  scale_fill_manual(values = c("ARZ" = "#C62127",
                               "DFW" = "#212F64",
                               "WTX" = "#A08500")) +
  labs(x = paste0("pos. on ", chrom, ' (Mb)'), y = "ATAC-seq read density") +
  ggtitle("SVSP9 promoter peak")

# Plot GEX
VST_count_mat <- read.table('/Volumes/SeagatePortableDrive/snake_genomes/Crotalus_atrox/All_croAtr2_DESeq2_normcounts_Nov2024.txt', header=T) # use either the VST normalized mat or the normalized count mat
GEX <- VST_count_mat['Venom_SVSP-9', ] %>%
  t() %>%                       # Transpose so samples are rows
  as.data.frame() %>%
  setNames("GEX") %>% 
  mutate(Group = c("ARZ", "ARZ", "ARZ", "ARZ", 'ARZ', 'ARZ', 'ARZ', 'DFW', 'WTX', 'WTX', 'WTX', 'WTX', 'WTX')) %>% 
  rownames_to_column(var = "Sample")

p_gex <- ggplot(GEX, aes(x = Sample, y = GEX, fill = Group)) +
  geom_bar(stat = "identity") +
  theme_minimal() +
  labs(title = "Expression of Venom_SVSP-9",
       x = "Sample",
       y = "Normalized Expression") + 
  scale_fill_manual(values = c("ARZ" = "#C62127",
                               "DFW" = "#212F64",
                               "WTX" = "#A08500")) +
  coord_flip() +
  scale_x_discrete(limits = rev(sample.meta$Type),
                   labels = rev(sample.meta$Type)) +
  scale_y_continuous(expand = c(0,0)) +
  theme(axis.text.y = element_blank(),
        axis.text.x = element_text(angle = 30, hjust = 1)) +
  guides(fill = 'none')

p_regr <- plots[[1]] + 
  guides(color = 'none')

cowplot::plot_grid(p_atac, p_gex, p_regr, nrow = 1, align = 'hv', axis = 'tb', rel_widths = c(2,0.7,1))

#### Figure out binding site differences ####
binding_df <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/TOBIAS_out_files/2SPECIES_Joint_Tip100_TE_TFBS_Ciiider_scan_footprint_bound_May2025.txt', header = T)

t <- binding_df %>% 
  select(chrom, TFBS_start, TFBS_end) %>% distinct()

write.table(t, '~/Desktop/Joint_croAtr2_Tip100_TE_TFBS_scan_gencoords_July2025.bed', col.names = F, row.names = F, quote = F)

binding_df <- binding_df %>% 
  filter(Gene.Name == 'SVSP_Cat1-hAT-Tip100_19')

segregating_sites <- rownames(gt_segregating) %>%
  na.omit() %>%
  str_extract("^[^_]+_([^_]+)_") %>%
  str_remove_all("^[^_]+_|_$") %>% 
  as.numeric()

binding_df <- binding_df %>%
  mutate(overlap_segregating_site = sapply(1:n(), function(i) {
    overlapping <- segregating_sites[segregating_sites >= TFBS_start[i] & segregating_sites <= TFBS_end[i]]
    if (length(overlapping) == 0) {
      NA  # or you can use "" or "none" instead
    } else {
      paste(overlapping, collapse = ",")
    }
  }))

#### Plot WGRS data at this site ####
# Load data and plot
track.folder = '/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/z_Figures/Figure_Population_Level_Variation/atrox_WGRS_normed_bws'

peakfile <- '/Volumes/SeagatePortableDrive/snake_genomes/Crotalus_atrox/AllSample_Atrox_mergedPeaks_trim.srt.nodup.no_chrM_MT.tn5.pval0.01.300K.merge-d100.sorted.bed'
peaks <- getPeaks(peakfile, sort_peaks = FALSE)

# Add BAM info
sample.meta = data.frame(SampleName = gsub('.bw', '' , grep('bw$', list.files(track.folder), value = T))) # change from bw/bam
sample.meta <- sample.meta %>% 
  mutate(Type = str_extract(SampleName, "^[^_]+")) %>% 
  mutate(Group = c("ARZ", "ARZ", "ARZ", "ARZ", 'ARZ', 'ARZ', 'ARZ', 'DFW', 'WTX', 'WTX', 'WTX', 'WTX', 'WTX'))

# load regions of interest from bam files
chrom = "scaffoldmi1"

start_pos = 11852549 
end_pos = 12972046
track.df = LoadTrackFile(track.folder = track.folder, format = "bw", # change to bam/bw
                         bamcoverage.path = '/Users/sidgopalan/miniconda3/bin/bamCoverage',
                         meta.info = sample.meta,
                         single.nuc = F, # change to T for BAM, F for BigWig
                         region = paste0(chrom, ':', start_pos, '-', end_pos) # short hand for getting a region, change "region" to single.nuc.region for BAM, "region" for
)


peak_shift <- 0
rect <- as.data.frame(peaks) %>% 
  select(start, end) %>% 
  mutate(start = start + peak_shift, end = end + peak_shift) %>% 
  mutate(Type = 'CV1249') %>% 
  dplyr::slice(599543) # keep only SVSP9 promoter peak

arrows <- data.frame(
  stringsAsFactors = FALSE,
  start = c(12167358L,12167910L,12168980L,
            12170291L,12172327L,12172815L),
  end = c(12167753L,12167961L,12169130L,
          12170550L,12172472L,12172988L),
  Type = c("CV1249","CV1249","CV1249",
           "CV1249","CV1249","CV1249")
)

#p3 <-
ggplot() +
  theme_minimal() +
  geom_col(data = track.df, aes(x = start, y = score, fill = Group)) +
  annotate(geom = "rect",
           xmin = rect$start,
           xmax = rect$end,
           ymin = -Inf,
           ymax = +Inf,
           alpha = 0.2) +
  geom_gene_arrow(data = arrows, inherit.aes = F, aes(xmin = start, xmax = end, y = 40, fill="blue"), arrowhead_height = grid::unit(2, "mm"), arrow_body_height = grid::unit(1, "mm")) +
  facet_wrap(~factor(Type, levels = sample.meta$Type), ncol = 1, strip.position = "right") + # scales = "free_y"
  scale_x_continuous(limits = c(start_pos,end_pos), expand = c(0,0), labels = label_number(scale = 1e-6), breaks = pretty_breaks(n=3)) +
  scale_y_continuous(breaks = pretty_breaks(n=2)) +
  theme(legend.position = "bottom",
        legend.direction = "horizontal",
        plot.margin = margin(10,5,5,5),
        #strip.text.y = element_blank()
  ) +
  guides(fill = guide_legend(nrow = 1, title = NULL)) +
  scale_fill_manual(values = c("ARZ" = "#C62127",
                               "DFW" = "#212F64",
                               "WTX" = "#A08500")) +
  labs(x = paste0("pos. on ", chrom, ' (Mb)'), y = "ATAC-seq read density") +
  ggtitle("SVSP9 promoter peak")



