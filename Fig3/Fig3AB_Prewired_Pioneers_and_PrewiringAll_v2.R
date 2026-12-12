### Corresponding section: "hAT-Tip100s are repeatedly associated with SVSP promoters and enhancers" ###
### PLEASE NOTE GRAPHICAL ELEMENTS WERE TOUCHED UP IN ADOBE ILLUSTRATOR 2026 ###
### NOTE THAT THE 2ND PART OF THE SCRIPT REPRODUCES SEVERAL SUPPLEMENTARY FIGURES ###

library(tidyverse)
library(ggtree)
library(ape)
library(RColorBrewer)
library(ggnewscale)
library(purrr)
library(GenomicRanges)
library(phylolm)

#### Fig 3A ####
trin_mat <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/TOBIAS_out_files/2SPECIES_Joint_Tip100_TE_TFBS_Ciiider_scan_footprint_bound_trinMat_May2025.txt', header = T)
pre_sites <- data.frame(
  stringsAsFactors = FALSE,
  TFBS.Name = c("Arid3a","MEIS1",
                "NFIX","Arid3a.1","SOX9","Arid3a.2","SOX10","NFATC1",
                "ATF4","Arid3a.3","Ddit3Cebpa","Arid3a.4",
                "SOX10.1","NFATC1.1","ZBTB26","NFATC1.2","Arid3a.5",
                "Arid3a.6","JUN","TBX3","Dlx4","Dlx4.1","TBX3.1",
                "Ddit3Cebpa.1","TFAP4","Ddit3Cebpa.2","Dlx4.2",
                "ZBTB26.1","SOX9.1","NFATC1.3"),
  TFBS.Alignment.Start = c(369L,348L,375L,156L,
                           46L,421L,35L,41L,312L,620L,130L,598L,384L,
                           234L,491L,537L,606L,613L,311L,480L,325L,601L,
                           116L,315L,582L,113L,319L,538L,547L,171L),
  TFBS.Alignment.End = c(376L,366L,387L,161L,
                         59L,436L,45L,50L,335L,637L,165L,606L,419L,
                         243L,518L,553L,614L,620L,333L,511L,344L,610L,
                         128L,336L,601L,127L,336L,575L,575L,184L),
  TFBS.Homology.Group = c("L934","L878","L959",
                          "L138","L1194","L1070","L882","L1032","L729",
                          "L1704","L116","L1610","L994","L422","L1303",
                          "L1446","L1636","L1669","L720","L1285","L816",
                          "L1620","L47","L755","L1564","L30","L785","L1456",
                          "L1478","L211")
) %>% 
  arrange(TFBS.Alignment.Start)

trin_mat_pre <- trin_mat[, pre_sites$TFBS.Homology.Group]

trin_mat_pre2 <- trin_mat_pre %>%
  rownames_to_column('Tip100') %>%
  mutate(type = if_else(grepl('SVSP', Tip100), 'SVSP', 'nonSVSP'))

tfbs_map <- setNames(pre_sites$TFBS.Name, pre_sites$TFBS.Homology.Group)

colnames(trin_mat_pre2) <- colnames(trin_mat_pre2) %>%
  map_chr(~ ifelse(.x %in% names(tfbs_map), tfbs_map[.x], .x))

trin_long <- trin_mat_pre2 %>%
  pivot_longer(cols = -c(Tip100, type), names_to = "TFBS", values_to = "Value") %>%
  mutate(Value = factor(Value, levels = c(0,1,2)))

tfbs_order <- pre_sites %>%
  arrange(TFBS.Alignment.Start) %>%
  pull(TFBS.Name)

trin_long <- trin_long %>%
  mutate(TFBS = factor(TFBS, levels = tfbs_order))

trin_frac <- trin_long %>%
  group_by(type, TFBS, Value) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(type, TFBS) %>%
  mutate(fraction = count / sum(count))

p1 <- ggplot(trin_frac, aes(x = TFBS, y = fraction, fill = Value)) +
  geom_bar(stat = "identity") +
  facet_wrap(~ type, scales = "free_x", ncol = 1) +
  scale_fill_manual(values = c("0" = "white", "1" = "lightgoldenrod2", "2" = "firebrick")) +
  labs(x = "TFBS", y = "Fraction of values", fill = "Value") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
#### End Fig 3A ####

#### Fig 3B ####
### This section is a general assessment of pioneer accessibility patterns across tissues ### 
### This section will also generate several associated supplementary figures ###

setwd('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/z_Figures/Figure_NonVen_Tip100_Acc')

bedfiles <- list.files("peak_beds", pattern = "\\.bed$", full.names = TRUE) # Peak bedfiles are found on Zenodo

bed_df <- map_dfr(bedfiles, ~ read.table(.x, header = FALSE) %>%
                    mutate(filename = basename(.x)))

bed_df_f <- bed_df %>% 
  mutate(species = case_when(grepl('CV12|Viridis', filename) ~ 'croVir3',
                             TRUE ~ 'croAtr2')) %>% 
  mutate(tissue = case_when(grepl('_12_', filename) ~ 'pancreas',
                            grepl('_5_', filename) ~ 'skin',
                            grepl('_6_', filename) ~ 'skelmusc',
                            TRUE ~ 'venom')) %>% 
  select(-filename) %>% 
  distinct()

# Cv1 Tip and nonvenom peak overlaps
cv1_tips <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/z_Figures/Figure_croVir-croAtr_SVSP_TE_comparison/Cv1-hAT-Tip100_coords.bed')

cv1_tips_gr <- GRanges(
  seqnames = cv1_tips$V1,
  ranges = IRanges(start = cv1_tips$V2, end = cv1_tips$V3),
  tip_name = cv1_tips$V4
)

# Convert tip_coords dataframe to GRanges object
cv1_peaks <- bed_df_f %>% filter(species == 'croVir3')
cv1_peaks_gr <- GRanges(
  seqnames = cv1_peaks$V1,
  ranges = IRanges(start = cv1_peaks$V2, end = cv1_peaks$V3),
  tissue = cv1_peaks$tissue
)

# Find overlaps
overlaps <- findOverlaps(cv1_tips_gr, cv1_peaks_gr)

# Extract the overlapping tip_coords
overlap_df <- cbind(cv1_tips[queryHits(overlaps), ], cv1_peaks[subjectHits(overlaps),])
colnames(overlap_df) <- c("chr", "TE_start", "TE_end", "TE_name", "seqnames", "peak_start", "peak_end", "species", "tissue")

cv1_tips <- cv1_tips %>%
  mutate(OpenChrPanc = V4 %in% overlap_df$TE_name[overlap_df$tissue == 'pancreas'],
         OpenChrSkin = V4 %in% overlap_df$TE_name[overlap_df$tissue == 'skin'],
         OpenChrSkMusc = V4 %in% overlap_df$TE_name[overlap_df$tissue == 'skelmusc'],
         OpenChrVG = V4 %in% overlap_df$TE_name[overlap_df$tissue == 'venom'])

# Cat1 Tip and nonvenom peak overlaps
cat1_tips <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/z_Figures/Figure_croVir-croAtr_SVSP_TE_comparison/Cat1-hAT-Tip100.bed')

cat1_tips_gr <- GRanges(
  seqnames = cat1_tips$V1,
  ranges = IRanges(start = cat1_tips$V2, end = cat1_tips$V3),
  tip_name = cat1_tips$V4
)

# Convert tip_coords dataframe to GRanges object
cat1_peaks <- bed_df_f %>% filter(species == 'croAtr2')
cat1_peaks_gr <- GRanges(
  seqnames = cat1_peaks$V1,
  ranges = IRanges(start = cat1_peaks$V2, end = cat1_peaks$V3),
  tissue = cat1_peaks$tissue
)

# Find overlaps
overlaps <- findOverlaps(cat1_tips_gr, cat1_peaks_gr)

# Extract the overlapping tip_coords
overlap_df <- cbind(cat1_tips[queryHits(overlaps), ], cat1_peaks[subjectHits(overlaps),])
colnames(overlap_df) <- c("chr", "TE_start", "TE_end", "TE_name", "seqnames", "peak_start", "peak_end", "species", "tissue")

cat1_tips <- cat1_tips %>%
  mutate(OpenChrPanc = V4 %in% overlap_df$TE_name[overlap_df$tissue == 'pancreas'],
         OpenChrSkin = V4 %in% overlap_df$TE_name[overlap_df$tissue == 'skin'],
         OpenChrSkMusc = V4 %in% overlap_df$TE_name[overlap_df$tissue == 'skelmusc'],
         OpenChrVG = V4 %in% overlap_df$TE_name[overlap_df$tissue == 'venom'])


# Combine tip datasets
cv1_tips <- cv1_tips %>% 
  mutate(V4 = case_when(grepl('NonVen', V4) ~ gsub('NonVen_Tip100', 'NonVen_Cv1-hAT-Tip100', V4),
                        grepl('SVSP', V4) ~ gsub('SVSP_Tip100', 'SVSP_Cv1-hAT-Tip100', V4))) %>% 
  select(-V1, -V2, -V3)

cat1_tips <- cat1_tips %>% 
  select(-V1, -V2, -V3)

all_tips <- rbind(cv1_tips, cat1_tips)
all_tips <- all_tips %>% 
  column_to_rownames('V4')

all_tips %>%
  select(OpenChrVG) %>%
  rownames_to_column("Tip100") %>%
  mutate(
    CRE_status = ifelse(grepl("_E|_P", Tip100), "CRE", "non-CRE"),
    OpenChrVG = as.factor(OpenChrVG)   # ensure factor for plotting
  ) %>%
  count(CRE_status, OpenChrVG) %>%
  group_by(CRE_status) %>%                        # group by CRE status
  mutate(percent = n / sum(n) * 100) %>%         # calculate percentage
  ggplot(aes(x = CRE_status, y = percent, fill = OpenChrVG)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(
    x = "Element type",
    y = "Percentage",
    fill = "OpenChrVG",
    title = "CRE vs. non-CRE elements by OpenChrVG state (percentages)"
  ) +
  theme_minimal()

df <- all_tips %>%
  select(OpenChrVG) %>%
  rownames_to_column("Tip100") %>%
  mutate(
    CRE_status = ifelse(grepl("_E|_P", Tip100), "CRE", "non-CRE"),
    OpenChrVG = as.logical(OpenChrVG)   # make sure it's TRUE/FALSE
  )

name_conv <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/Ultimate_hAT-Tip100_name_conversion.txt', header = T)
rownames(all_tips) <- name_conv$short_name[match(rownames(all_tips), name_conv$id)]

#### Make a tree of all hAT-Tip100s in both species ####
tree <- read.tree('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/z_Figures/Figure_croVir-croAtr_SVSP_TE_comparison/All_Cat1_and_Cv1_hAT-Tip100.nwk')

# Root the tree at "EMBOSS consensus"
tree <- root(tree, outgroup = "EMBOSS0001_Cv1-Cat1_hAT-Tip100_Consensus", resolve.root = TRUE)

# Extract bootstrap values (second number after '/')
bootstrap_values <- as.numeric(sub(".*/", "", tree$node.label))
tree$bootstrap <- bootstrap_values

# Set bootstrap values < 70 to NA for collapsing
tree$node.label <- ifelse(bootstrap_values < 70, NA, tree$node.label)

# Collapse nodes with low bootstrap values into polytomies
collapsed_tree <- di2multi(tree)

# Create a ggtree object to handle bootstrap values
ggtree_obj <- ggtree(collapsed_tree, layout = 'fan', branch.length = 'none', open.angle = 20, size = 0.2)

# Add bootstrap values as a separate column for internal nodes
ggtree_obj$data <- ggtree_obj$data %>%
  mutate(bootstrap = ifelse(isTip, NA, bootstrap_values))  # Only for internal nodes

ggtree_obj$data <- ggtree_obj$data %>%
  mutate(species = case_when(
    grepl("Cv1", label) ~ "croVir",
    grepl("Cat1", label) ~ "croAtr",
  )) %>% 
  mutate(group = case_when(
    grepl("SVSP", label) ~ "SVSP",
    TRUE ~ 'nonSVSP'
  ))


species_colors <- c("croVir" = "#1C9E77", "croAtr" = "#E5AC23")
group_colors <- c("SVSP" = "#70CACA", 'nonVen' = 'grey60')

p_tree <- ggtree_obj +
  geom_point(data = subset(ggtree_obj$data, isTip), 
             aes(color = species), size = 1) +  # Offset outward
  scale_color_manual(name = 'species', values = species_colors) +
  new_scale_color() +
  geom_point(data = subset(ggtree_obj$data, isTip & group != "nonSVSP"), 
             aes(x = max(x) * 1.55, color = group), size = 2, shape = 18) +  # Normal position
  scale_color_manual(name = 'SVSP', values = group_colors) +
  theme_tree()

all_tips <- all_tips %>%
  mutate(BLANK = "BLANK") %>%
  relocate(BLANK, .before = OpenChrVG)

joint_Ciiider_scan_trinMat <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/TOBIAS_out_files/2SPECIES_Joint_Tip100_TE_TFBS_Ciiider_scan_footprint_bound_trinMat_May2025.txt', header = T)
binding_table <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/TOBIAS_out_files/2SPECIES_Joint_Tip100_TE_TFBS_Ciiider_scan_footprint_bound_May2025.txt', header = T)
TFBS_translation_table <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/TFBS_homology_best_translation_table.txt', header = T)

# We are interested now in the pioneer pre-wired sites (SOX9 and DDIT3::CEBPA and MEIS1) (check Prewired_TFBSs_loci.txt)
# SOX9 (L1194, L1478) and DDIT3::CEBPA (L116, L755, L30) and MEIS1 (L878) and SOX10 (L994)
# No longer interested in DDIT3::CEBPA as a pioneer, per comments from Reviewer 1

TF_sites <- data.frame(
  stringsAsFactors = FALSE,
  TFBS.Name = c("Arid3a","MEIS1",
                "NFIX","Arid3a.1","SOX9","Arid3a.2","SOX10","NFATC1",
                "ATF4","Arid3a.3","Ddit3Cebpa","Arid3a.4",
                "SOX10.1","NFATC1.1","ZBTB26","NFATC1.2","Arid3a.5",
                "Arid3a.6","JUN","TBX3","Dlx4","Dlx4.1","TBX3.1",
                "Ddit3Cebpa.1","TFAP4","Ddit3Cebpa.2","Dlx4.2",
                "ZBTB26.1","SOX9.1","NFATC1.3"),
  TFBS.Alignment.Start = c(369L,348L,375L,156L,
                           46L,421L,35L,41L,312L,620L,130L,598L,384L,
                           234L,491L,537L,606L,613L,311L,480L,325L,601L,
                           116L,315L,582L,113L,319L,538L,547L,171L),
  TFBS.Alignment.End = c(376L,366L,387L,161L,
                         59L,436L,45L,50L,335L,637L,165L,606L,419L,
                         243L,518L,553L,614L,620L,333L,511L,344L,610L,
                         128L,336L,601L,127L,336L,575L,575L,184L),
  TFBS.Homology.Group = c("L934","L878","L959",
                          "L138","L1194","L1070","L882","L1032","L729",
                          "L1704","L116","L1610","L994","L422","L1303",
                          "L1446","L1636","L1669","L720","L1285","L816",
                          "L1620","L47","L755","L1564","L30","L785","L1456",
                          "L1478","L211")
) %>% 
  mutate(pioneer = if_else(grepl('SOX9|SOX10|MEIS1', TFBS.Name), 'pioneer', 'non-pioneer'))

TF_trinMat <- joint_Ciiider_scan_trinMat %>% 
  select(all_of(TF_sites$TFBS.Homology.Group))
pioneer_sites <- TF_sites %>% 
  filter(pioneer == 'pioneer') %>% 
  pull(TFBS.Homology.Group)

TF_trinMat$AtLeastOneBoundPrePioneer <- 0
# Update only the pioneer rows
TF_trinMat$AtLeastOneBoundPrePioneer <- ifelse(
  apply(TF_trinMat[, pioneer_sites] == 2, 1, any),  # checks each row if any value == 2
  3,  # assign 3 if TRUE
  0   # assign 0 if FALSE
)

all_tips_TF <- all_tips %>%
  rownames_to_column("tip_id") %>%
  left_join(
    TF_trinMat %>% rownames_to_column("tip_id"),
    by = "tip_id"
  ) %>%
  column_to_rownames("tip_id") %>% 
  mutate(across(everything(), ~replace_na(., 0)))

all_tips_TF_f <- all_tips_TF %>%
  relocate(AtLeastOneBoundPrePioneer, .after = OpenChrVG) %>% 
  mutate(BLANK2 = "BLANK") %>%
  relocate(BLANK2, .after = AtLeastOneBoundPrePioneer) %>% 
  mutate(BLANK3 = "BLANK") %>%
  relocate(BLANK3, .after = AtLeastOneBoundPrePioneer)

all_tips_TF_f <- all_tips_TF_f |> 
  select(OpenChrPanc, OpenChrSkin, OpenChrSkMusc, BLANK, OpenChrVG, BLANK3, BLANK2, c(pioneer_sites), AtLeastOneBoundPrePioneer)

# 9.97 x 7.81
gheatmap(p_tree, all_tips_TF_f, offset=0, width=0.5, font.size=3, 
         colnames_angle=-45, hjust=0, color = 'black') +
  scale_fill_manual(breaks=c("FALSE", "TRUE", "BLANK", "2", "1", "0", "3"), 
                    values=c("white", "#FC9480", "grey60", "firebrick", "lightgoldenrod2", "white", "darkorchid3"), name="status")

### Phylocorrected -- odds ratios with bootstrap 95% CIs ###
all_tips_TF_f <- all_tips_TF_f %>% 
  rownames_to_column('Tip100') %>% 
  mutate(species = if_else(grepl('Cv1', Tip100), 'croVir3', 'croAtr2')) %>% 
  column_to_rownames('Tip100')
pioneer_names <- TF_sites %>% filter(pioneer == "pioneer")

all_tips_TF_f <- all_tips_TF_f %>%
  dplyr::rename(any_of(setNames(pioneer_names$TFBS.Homology.Group, pioneer_names$TFBS.Name)))

tree$edge.length[tree$edge.length == 0] <- 0.01  # https://github.com/lamho86/phylolm/issues/46

predictors <- c( # pioneer predictors
  "SOX9", "SOX9.1", "MEIS1",
  #"Ddit3Cebpa", "Ddit3Cebpa.1", "Ddit3Cebpa.2",
  "SOX10", "SOX10.1",
  "AtLeastOneBoundPrePioneer"
)

library(future)
plan(multisession, workers = parallel::detectCores() - 1)

set.seed(1234)
n_boot <- 1000
or_results <- map_dfr(predictors, function(pred) {
  cat("Fitting:", pred, "\n")
  f <- as.formula(paste("OpenChrVG ~", pred, "+ species"))
  
  fit <- phyloglm(f, data = all_tips_TF_f, phy = tree,
                  method = "logistic_IG10", boot = n_boot)
  s <- summary(fit)
  
  tibble(
    Predictor = pred,
    Estimate  = s$coefficients[2, "Estimate"],
    OR        = exp(s$coefficients[2, "Estimate"]),
    CI_low    = exp(s$coefficients[2, "lowerbootCI"]),
    CI_high   = exp(s$coefficients[2, "upperbootCI"]),
    p_value   = s$coefficients[2, "p.value"]
  )
})

plan(sequential)   # switch back when done

or_results <- or_results %>% arrange(desc(OR))
or_results

# Odds ratio file is stored on Zenodo
# write.table(or_results, '/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/z_Figures/Figure4_NEW_Prewiring/PrePioneer_1000_Bootstrap_ORs.txt', col.names = T, row.names = F, quote = F, sep ='\t')

### AIC method ###
# List of predictors
predictors <- c(
  "SOX9", "SOX9.1", "MEIS1", "SOX10", "SOX10.1", "AtLeastOneBoundPrePioneer"
)

# Initialize a results table
model_results <- data.frame(
  Predictor = predictors,
  AIC = NA,
  OR = NA,
  p_value = NA
)

# Loop through predictors
for (i in seq_along(predictors)) {
  f <- as.formula(paste("OpenChrVG ~", predictors[i], "+ species"))
  m <- phyloglm(f, data = all_tips_TF_f, phy = tree, method='logistic_MPLE')
  
  # Get the AIC
  model_results$AIC[i] <- AIC(m)
  
  # Get the OR (odds ratio) for the predictor
  model_results$OR[i] <- exp(coef(m)[2])
  
  # p-value
  model_results$p_value[i] <- summary(m)$coefficients[2, "p.value"]
}

# Sort by AIC
model_results <- model_results %>% arrange(AIC)
model_results$Predictor <- factor(model_results$Predictor, levels = predictors)

or_results <- or_results |> 
  left_join(model_results |> select(Predictor, AIC), by = 'Predictor')

ggplot(or_results, aes(x = Predictor, y = OR, fill = AIC)) +
  geom_col() +
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high),
                width = 0.2, color = "darkorange", linewidth = 0.9) +
  viridis::scale_fill_viridis(option = "magma", direction = -1, na.value = "grey80") +
  coord_flip() +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 10),
    legend.position = "bottom",
    legend.key.width = unit(1.5, "cm")
  ) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  labs(x = NULL, y = "Odds ratio (95% bootstrap CI)", fill = "AIC")


## Accessibility plot ##
pre_pioneers <- pre_sites %>% 
  mutate(pioneer = if_else(grepl('SOX9|SOX10|MEIS1', TFBS.Name), 'pioneer', 'non-pioneer'))

pioneer_sites <- pre_pioneers %>% 
  filter(pioneer == 'pioneer') %>% 
  pull(TFBS.Homology.Group)

TF_trinMat <- TF_trinMat[, pioneer_sites]

TF_trinMat$AtLeastOneBoundPrePioneer <- 0
# Update only the pioneer rows
TF_trinMat$AtLeastOneBoundPrePioneer <- ifelse(
  apply(TF_trinMat[, pioneer_sites] == 2, 1, any),  # checks each row if any value == 2
  1,  # assign 1 if TRUE
  0   # assign 0 if FALSE
)
TF_trinMat$NoPioneerBound <- 0
TF_trinMat$NoPioneerBound <- apply(
  TF_trinMat[, pioneer_sites],
  1,
  function(x) as.integer(!any(x == 2))
)


all_tips_TF <- all_tips %>%
  rownames_to_column("tip_id") %>%
  left_join(
    TF_trinMat %>% rownames_to_column("tip_id"),
    by = "tip_id"
  ) %>%
  column_to_rownames("tip_id") %>% 
  mutate(across(everything(), ~replace_na(., 0)))

all_tips_pioneers <- all_tips_TF %>% 
  rownames_to_column('Tip100') %>%
  mutate(type = if_else(grepl('SVSP', Tip100), 'SVSP', 'nonSVSP'))

p2 <- all_tips_pioneers %>% 
  select(OpenChrPanc, OpenChrSkin, OpenChrSkMusc, OpenChrVG, AtLeastOneBoundPrePioneer, type) %>% 
  pivot_longer(
    cols = starts_with("OpenChr"),
    names_to = "Tissue",
    values_to = "Euchrom"
  ) %>% 
  group_by(type, Tissue, Euchrom) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(type, Tissue) %>%
  mutate(prop = n / sum(n)) %>% 
  ggplot(.,
         aes(x = Tissue, y = prop, fill = Euchrom)) +
  geom_col(width = 0.7) +
  facet_wrap(~type, ncol = 1) +
  scale_fill_manual(
    values = c("TRUE" = "#1f78b4",   # Euchrom (blue)
               "FALSE" = "#f1c40f"), # non-Euchrom (yellow)
    labels = c("FALSE" = "Closed", "TRUE" = "Euchrom")
  ) +
  labs(
    y = "Fraction",
    x = NULL,
    fill = "Chromatin"
  ) +
  theme_bw()

p2

