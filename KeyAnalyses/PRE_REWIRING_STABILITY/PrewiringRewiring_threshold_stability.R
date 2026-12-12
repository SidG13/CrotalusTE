# Corresponding section: "Assessments of patterns of pre-wiring, re-wiring, and un-wiring in hAT-Tip100s"

library(tidyverse)
library(ape)
library(ggforce)
library(plotly)
library(logistf)

setwd('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/z_Figures/Figure_RewiringPrewiring_Thresholds')

ven_binding_mat <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/TOBIAS_out_files/2SPECIES_Joint_Tip100_TE_TFBS_Ciiider_scan_footprint_bound_trinMat_May2025.txt', header = T)
ven_binding_table <- read.table('/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/TOBIAS_out_files/2SPECIES_Joint_Tip100_TE_TFBS_Ciiider_scan_footprint_bound_May2025.txt', header = T)

ven_binding_table <- ven_binding_table %>%
  select(Transcription.Factor.Name, TFBS_homology_group, TFBS_alignment_start, TFBS_alignment_end) %>%
  distinct()

#### Presence and SVSP occupancy bias for each TFBS ####
# 0 = no motif, 1 = motif unbound, 2 = motif bound
presence <- colSums(ven_binding_mat >= 1) / nrow(ven_binding_mat)

row_classes <- case_when(grepl("SVSP", rownames(ven_binding_mat)) ~ "SVSP",
                         grepl("NonVen", rownames(ven_binding_mat)) ~ "NonVen")

frac_SVSP   <- colMeans(ven_binding_mat[row_classes %in% "SVSP", ] == 2)
frac_NonVen <- colMeans(ven_binding_mat[row_classes %in% "NonVen", ] == 2)
svsp_bias   <- frac_SVSP - frac_NonVen

classify <- function(pres, bias) {
  case_when(pres > 0.20 & bias > 0.20 ~ "Pre-wired",
            pres < 0.20 & bias > 0.05 ~ "Re-wired",
            TRUE ~ "Other")
}

tfbs_df <- ven_binding_table %>%
  distinct(TFBS_homology_group, .keep_all = T) %>%
  mutate(fraction_present = presence[TFBS_homology_group],
         SVSP_bias = svsp_bias[TFBS_homology_group],
         wiring_class = classify(fraction_present, SVSP_bias))

# re-wired sites (Arnt dropped, no prior evidence for it)
rewired <- tfbs_df %>%
  filter(wiring_class == "Re-wired", Transcription.Factor.Name != "Arnt") %>%
  arrange(desc(SVSP_bias))

thresholds <- list(geom_vline(xintercept = 0.20, linetype = "dashed"),
                   geom_hline(yintercept = 0.05, linetype = "dotted"),
                   geom_hline(yintercept = 0.20, linetype = "dashed"))
class_cols <- c("Pre-wired" = "red", "Re-wired" = "blue", "Other" = "grey70")

ggplot(tfbs_df, aes(fraction_present, SVSP_bias, colour = wiring_class)) +
  geom_point(size = 3, alpha = 0.9) +
  thresholds +
  scale_colour_manual(values = class_cols) +
  labs(x = "Fraction present in hAT-Tip100 sequences", y = "SVSP occupancy bias",
       colour = "TFBS class", title = "Presence and occupancy bias\nthresholds for pre-/re-wired TFBSs") +
  theme_classic()

#### k-means: do the classes fall out on their own? ####
X <- scale(tfbs_df[, c("fraction_present", "SVSP_bias")])

set.seed(1)
wss <- tibble(k = 1:10, wss = map_dbl(k, ~ kmeans(X, centers = .x, nstart = 50)$tot.withinss))

p_elbow <- ggplot(wss, aes(k, wss)) +
  geom_line() + geom_point(size = 3) +
  scale_x_continuous(breaks = 1:10) +
  labs(x = "Number of clusters (k)", y = "Within-cluster sum of squares") +
  theme_classic()

set.seed(1)
km <- kmeans(X, centers = 2, nstart = 50)
tfbs_df$cluster <- factor(km$cluster)
table(threshold_class = tfbs_df$wiring_class, kmeans_cluster = tfbs_df$cluster)

# highlight the marginal sites: DDIT3::CEBPA (pre-wired), MEIS1 and TBX3 (re-wired)
tf_clean <- toupper(gsub("[^A-Za-z0-9]", "", tfbs_df$Transcription.Factor.Name))
tfbs_df <- tfbs_df %>%
  mutate(plot_col = case_when(
    tf_clean == "DDIT3CEBPA" & wiring_class == "Pre-wired" ~ "DDIT3::CEBPA (pre-wired)",
    tf_clean == "MEIS1" & wiring_class == "Re-wired" ~ "MEIS1 (re-wired)",
    tf_clean == "TBX3" & wiring_class == "Re-wired" ~ "TBX3 (re-wired)",
    TRUE ~ wiring_class))

pt_cols <- c(class_cols,
             "DDIT3::CEBPA (pre-wired)" = "#7F0000",
             "MEIS1 (re-wired)" = "#08306B",
             "TBX3 (re-wired)" = "#6BAED6")

p_km <- ggplot(tfbs_df %>% arrange(grepl("\\(", plot_col)), aes(fraction_present, SVSP_bias)) +
  geom_mark_circle(aes(group = cluster), linetype = "dotted", colour = "black", expand = unit(3, "mm")) +
  geom_point(aes(colour = plot_col), size = 3, alpha = 0.9) +
  thresholds +
  scale_colour_manual(values = pt_cols) +
  labs(x = "Fraction present in hAT-Tip100 sequences", y = "SVSP occupancy bias", colour = "TFBS class") +
  theme_classic()

cowplot::plot_grid(p_elbow, p_km, ncol = 2, rel_widths = c(0.6, 1))

# interactive version (hover to see each site)
p_int <- ggplot(tfbs_df, aes(fraction_present, SVSP_bias)) +
  geom_point(aes(colour = wiring_class,
                 text = paste0(TFBS_homology_group, " (", Transcription.Factor.Name, ")",
                               "<br>Present: ", round(fraction_present, 3),
                               "<br>SVSP bias: ", round(SVSP_bias, 3),
                               "<br>Cluster: ", cluster)),
             size = 3, alpha = 0.9) +
  thresholds +
  scale_colour_manual(values = class_cols) +
  theme_classic()
ggplotly(p_int, tooltip = "text")

#### Are the thresholds stable? ####
mat   <- as.matrix(ven_binding_mat)
s_idx <- which(row_classes == "SVSP")
n_idx <- which(row_classes == "NonVen")
o_idx <- which(is.na(row_classes))   # copies that are neither (counted for presence only)

## Permutation test: shuffle SVSP/NonVen labels and recompute the bias ##
bound <- (mat[c(s_idx, n_idx), ] == 2) * 1
lab   <- row_classes[c(s_idx, n_idx)]

set.seed(1234)
null <- replicate(10000, {
  l <- sample(lab)
  colMeans(bound[l == "SVSP", ]) - colMeans(bound[l == "NonVen", ])
})

tfbs_df <- tfbs_df %>%
  mutate(perm_p = (rowSums(null[TFBS_homology_group, ] >= SVSP_bias) + 1) / (ncol(null) + 1),
         perm_q = p.adjust(perm_p, "BH"),
         class_stat = case_when(fraction_present > 0.20 & perm_q < 0.05 ~ "Pre-wired",
                                fraction_present < 0.20 & perm_q < 0.05 ~ "Re-wired",
                                TRUE ~ "Other"))
table(threshold = tfbs_df$wiring_class, permutation = tfbs_df$class_stat)

tfbs_df %>%
  filter(Transcription.Factor.Name != "Arnt") %>%
  mutate(category = case_when(wiring_class == "Pre-wired" ~ "Pre-wired (selected)",
                              wiring_class == "Re-wired" ~ "Re-wired (selected)",
                              class_stat != "Other" ~ "Significant, below cutoff",
                              TRUE ~ "Not significant"),
         category = factor(category, levels = c("Not significant", "Significant, below cutoff",
                                                "Re-wired (selected)", "Pre-wired (selected)"))) %>%
  arrange(category) %>%
  ggplot(aes(fraction_present, SVSP_bias, colour = category)) +
  geom_point(size = 2.5, alpha = 0.85) +
  thresholds +
  scale_colour_manual(values = c("Not significant" = "grey80", "Significant, below cutoff" = "orange",
                                 "Re-wired (selected)" = "blue", "Pre-wired (selected)" = "red")) +
  labs(x = "Fraction present in hAT-Tip100 sequences", y = "SVSP occupancy bias", colour = NULL,
       title = "Permutation test: all selected sites exceed chance (BH q < 0.05)") +
  theme_classic()

## Bootstrap: resample copies and reclassify every TFBS ##
set.seed(1)
boot <- replicate(10000, {
  s <- sample(s_idx, replace = T)
  n <- sample(n_idx, replace = T)
  o <- sample(o_idx, replace = T)
  pres <- colMeans(mat[c(s, n, o), ] >= 1)
  bias <- colMeans(mat[s, ] == 2) - colMeans(mat[n, ] == 2)
  classify(pres, bias)
})
rownames(boot) <- colnames(mat)

tfbs_df <- tfbs_df %>%
  mutate(boot_same = rowMeans(boot[TFBS_homology_group, ] == wiring_class),
         boot_to_prewired = rowMeans(boot[TFBS_homology_group, ] == "Pre-wired"),
         boot_to_rewired = rowMeans(boot[TFBS_homology_group, ] == "Re-wired"),
         boot_to_other = rowMeans(boot[TFBS_homology_group, ] == "Other"))

# how often did a site land in the opposite class?
tfbs_df %>%
  filter(wiring_class != "Other") %>%
  group_by(wiring_class) %>%
  summarise(n = n(),
            max_to_prewired = max(boot_to_prewired[wiring_class == "Re-wired"], 0),
            max_to_rewired = max(boot_to_rewired[wiring_class == "Pre-wired"], 0))

#### GC content and divergence: SVSP vs NonVen copies ####
aln <- read.dna("/Volumes/SeagatePortableDrive/Crotalus_TE_analysis/z_Figures/Figure_croVir-croAtr_SVSP_TE_comparison/All_Cat1_and_Cv1_hAT-Tip100.fasta",
                format = "fasta", as.matrix = T)
consensus <- "EMBOSS0001_Cv1-Cat1_hAT-Tip100_Consensus"
copies <- setdiff(rownames(aln), consensus)

seqs <- toupper(as.character(aln))
gc <- sapply(copies, function(l) {
  b <- seqs[l, ]
  b <- b[b %in% c("A", "C", "G", "T")]
  mean(b %in% c("G", "C"))
})

# K80 distance to the consensus, gaps dropped pairwise
d <- dist.dna(aln, model = "K80", pairwise.deletion = T, as.matrix = T)

te_stats <- tibble(label = copies,
                   group = case_when(grepl("SVSP", copies) ~ "SVSP",
                                     grepl("NonVen", copies) ~ "NonVen",
                                     TRUE ~ "Other"),
                   GC = gc,
                   divergence = d[copies, consensus])

cmp <- te_stats %>% filter(group != "Other")
wilcox.test(GC ~ group, data = cmp)
wilcox.test(divergence ~ group, data = cmp)

p1 <- te_stats %>%
  mutate(group = factor(group, levels = c("SVSP", "NonVen", "Other"))) %>%
  pivot_longer(c(GC, divergence), names_to = "metric") %>%
  mutate(metric = recode(metric, GC = "GC content", divergence = "Divergence from consensus (K80)")) %>%
  ggplot(aes(group, value, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.5) +
  facet_wrap(~ metric, scales = "free_y") +
  scale_fill_manual(values = c(SVSP = "darkgreen", NonVen = "grey50", Other = "grey85")) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 13) +
  theme(legend.position = "none")

#### Occupancy bias after matching NonVen divergence to SVSP ####
row_div <- te_stats$divergence[match(rownames(mat), te_stats$label)]

# divergence deciles, then weight NonVen copies so their distribution matches SVSP
breaks <- unique(quantile(row_div[!is.na(row_classes)], seq(0, 1, 0.1), na.rm = T))
bin <- cut(row_div, breaks, include.lowest = T)
w <- as.numeric(prop.table(table(bin[s_idx]))[bin[n_idx]] / prop.table(table(bin[n_idx]))[bin[n_idx]])
w[!is.finite(w)] <- 0

bias_matched <- colMeans(mat[s_idx, ] == 2) - colSums((mat[n_idx, ] == 2) * w) / sum(w)

tfbs_df <- tfbs_df %>%
  mutate(SVSP_bias_matched = bias_matched[TFBS_homology_group],
         class_matched = classify(fraction_present, SVSP_bias_matched))
cor(tfbs_df$SVSP_bias, tfbs_df$SVSP_bias_matched)

p2 <- ggplot(tfbs_df, aes(SVSP_bias, SVSP_bias_matched, colour = wiring_class)) +
  geom_abline(linetype = "dashed") +
  geom_point(size = 2.5, alpha = 0.8) +
  scale_colour_manual(values = class_cols) +
  labs(x = "SVSP occupancy bias (original)", y = "SVSP occupancy bias\n(divergence-matched)", colour = "Class") +
  theme_classic()

cowplot::plot_grid(p1, p2, nrow = 2)

#### Firth logistic regression: is SVSP still a predictor of binding after adjusting for divergence? ####
glm_df <- tibble(label = rownames(mat)) %>%
  left_join(te_stats %>% select(label, divergence), by = "label") %>%
  mutate(SVSP = as.integer(grepl("SVSP", label)),
         div_z = as.numeric(scale(divergence)))

sites <- tfbs_df %>% filter(wiring_class != "Other", Transcription.Factor.Name != "Arnt")

glm_res <- map_dfr(seq_len(nrow(sites)), function(i) {
  hg <- sites$TFBS_homology_group[i]
  d <- glm_df %>% mutate(bound = as.integer(mat[, hg] == 2))
  m <- logistf(bound ~ SVSP + div_z, data = d,
               control = logistf.control(maxit = 1000, maxstep = 0.5),
               plcontrol = logistpl.control(maxit = 1000))
  tibble(TFBS_homology_group = hg, wiring_class = sites$wiring_class[i], p = m$prob["SVSP"])
}) %>%
  mutate(p_BH = p.adjust(p, "BH"))

glm_res %>%
  group_by(wiring_class) %>%
  summarise(n = n(), n_sig = sum(p_BH < 0.05), max_p_BH = max(p_BH))
