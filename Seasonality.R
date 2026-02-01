library(miaSim)
library(ggplot2)
library(dplyr)
library(miaViz)
library(mia)
library(phyloseq)
library(TreeSummarizedExperiment)
library(DECIPHER)
library(ape)
library(phangorn)
library(scater)
library(miaTime)
library(viridis)
library(ellipse)
library(vegan)
library(broom)
library(reshape2)
library(corrplot)
library(tidyr)
library(lubridate)

#import dataset

otu_table <- read.csv("SeasonalityPlacebo_OTU_tanz.csv", row.names = 1, check.names = FALSE)  # OTU abundance table
taxa_table <- read.csv("SeasonalityPlacebo_TAXA_tanz.csv", row.names = 1, check.names = FALSE)  # Taxonomy table
metadata <- read.csv("Seasonality6vs12Placebo_METAF_tanz.csv", row.names = 1, check.names = FALSE)  # Sample metadata
#names(taxa_table)<-c("Kingdom","Phylum","Class","Order","Family","Genus","Species")
metadata$Group<-as.factor(metadata$Group)
metadata$Batch<-as.factor(metadata$Batch)
taxa_table <- taxa_table[, 1:(ncol(taxa_table) - 3)]
TAX <- tax_table(as.matrix(taxa_table[, ]))
# Create phyloseq components
OTU <- otu_table(otu_table, taxa_are_rows = TRUE)
TAX <- tax_table(as.matrix(taxa_table[, ]))

META <- sample_data(metadata)

# Create the phyloseq object
physeq_obj <- phyloseq(OTU, TAX, META)

# Print summary
physeq_obj
GP_phylum <- tax_glom(physeq_obj, "Genus", NArm = FALSE)
GP_phylum

## Get metadata
meta <- as.data.frame(sample_data(GP_phylum))
nrow(meta)
names(meta)

# Assuming it’s "date":
meta$DATE <- as.Date(meta$DATE, format = "%m/%d/%y")

meta$month <- month(meta$DATE)

# Assign seasons (Northern Hemisphere logic)
meta$season <- case_when(
  meta$month %in% c(12, 1, 2) ~ "Winter",
  meta$month %in% c(3, 4, 5) ~ "Spring",
  meta$month %in% c(6, 7, 8) ~ "Summer",
  meta$month %in% c(9, 10, 11) ~ "Fall",
  TRUE ~ NA_character_
)

meta$month <- lubridate::month(meta$DATE)
meta$tzseason <- case_when(
  meta$month %in% c(6, 7, 8) ~ "Harvest_JunAug",
  meta$month %in% c(9, 10, 11) ~ "PostHarvest_SepNov",
  meta$month %in% c(3, 4, 5) ~ "PreHarvest_MarMay",
  meta$month %in% c(12, 1, 2) ~ "Rainy_DecFeb",
  TRUE ~ NA_character_
)
meta$tzseason <- factor(meta$tzseason, levels = c("Rainy_DecFeb", "PreHarvest_MarMay", "Harvest_JunAug", "PostHarvest_SepNov"))
sample_data(GP_phylum)$tzseason <- meta$tzseason

# Update sample_data in phyloseq
sample_data(GP_phylum)$season <- meta$season

# Estimate diversity
alpha_df <- estimate_richness(GP_phylum, measures = c("Shannon"))
alpha_df$Group <- sample_data(GP_phylum)$Group
alpha_df$Season <- sample_data(GP_phylum)$season
alpha_df$tzseason <- sample_data(GP_phylum)$tzseason

# Loop to create a plot per group
plots <- list()
for (grp in unique(alpha_df$Group)) {
  df_sub <- alpha_df %>% filter(Group == grp)

  p <- ggplot(df_sub, aes(x = Season, y = Shannon, fill = Season)) +
    geom_boxplot() +
    scale_fill_brewer(palette = "Set2") +
    labs(
      title = paste("Group", grp, "- Shannon Diversity by Season"),
      x = "Season", y = "Shannon Index"
    ) +
    theme_minimal(base_size = 13)

  plots[[as.character(grp)]] <- p
}


plots2 <- list()
for (grp in unique(alpha_df$Group)) {
  df_sub <- alpha_df %>% filter(Group == grp)

  p <- ggplot(df_sub, aes(x = tzseason, y = Shannon, fill = tzseason)) +
    geom_boxplot() +
    scale_fill_brewer(palette = "Set2") +
    labs(
      title = paste("Group", grp, "- Shannon Diversity by Tanzania season"),
      x = "Tanzania zseason", y = "Shannon Index"
    ) +
    theme_minimal(base_size = 13)

  plots2[[as.character(grp)]] <- p
}

# Combine plots into a 2x2 grid
library(patchwork)
combined_plot <- (plots[["1"]] | plots[["2"]]) /
  (plots[["3"]] | plots[["4"]])

combined_plot
combined_plot2 <- (plots2[["1"]] | plots2[["2"]]) /
  (plots2[["3"]] | plots2[["4"]])

combined_plot
combined_plot2
# Load libraries
library(phyloseq)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(patchwork)
library(rstatix)

# Step 1: Estimate Shannon diversity and add metadata
alpha_df <- estimate_richness(GP_phylum, measures = c("Shannon"))
alpha_df$Group <- sample_data(GP_phylum)$Group
alpha_df$Season <- sample_data(GP_phylum)$season

# Ensure factor levels are in correct order
alpha_df$Season <- factor(alpha_df$Season, levels = c("Winter", "Spring", "Summer", "Fall"))
alpha_df$Group <- as.factor(alpha_df$Group)

# Step 2: Boxplots per group with Kruskal–Wallis p-values
plots <- list()
for (grp in sort(unique(alpha_df$Group))) {
  df_sub <- alpha_df %>% filter(Group == grp)

  max_y <- max(df_sub$Shannon, na.rm = TRUE)

  p <- ggplot(df_sub, aes(x = Season, y = Shannon, fill = Season)) +
    geom_boxplot(outlier.shape = 21, outlier.color = "black") +
    scale_fill_brewer(palette = "Set2") +
    labs(
      title = paste("Group", grp, "– Shannon Diversity by Season"),
      x = "Season", y = "Shannon Index"
    ) +
    theme_minimal(base_size = 13) +
    stat_compare_means(
      method = "kruskal.test",
      label.y = max_y + 0.2,
      label = "p.format"
    )

  plots[[as.character(grp)]] <- p
}

# Step 3: Combine all 5 plots in a vertical layout (uniform sizing)
combined_plot <- wrap_plots(plots, ncol = 1)

# Display plot
print(combined_plot)

# Step 4: Pairwise Wilcoxon post-hoc tests across all groups
pairwise_stats <- alpha_df %>%
  group_by(Group) %>%
  pairwise_wilcox_test(
    Shannon ~ Season,
    p.adjust.method = "BH"
  )

# Step 5: Save outputs (optional)
ggsave("Shannon_Seasonal_Diversity_AllGroups.pdf", combined_plot, width = 10, height = 20)



write.table(pairwise_stats,"ShannonDiversityAllSeasonsWilcoxonCorrected.txt",
            sep="\t", quote = FALSE,row.names = FALSE, col.names = TRUE)

#NOW FOR TANZANIA SEASON
# Step 1: Estimate Shannon diversity and add metadata
alpha_df <- estimate_richness(GP_phylum, measures = c("Shannon"))
alpha_df$Group <- sample_data(GP_phylum)$Group
alpha_df$tzseason <- sample_data(GP_phylum)$tzseason

# Ensure factor levels are in correct order
alpha_df$tzseason <- factor(alpha_df$tzseason, levels = c("Rainy_DecFeb", "PreHarvest_MarMay", "Harvest_JunAug", "PostHarvest_SepNov"))
alpha_df$Group <- as.factor(alpha_df$Group)

# Step 2: Boxplots per group with Kruskal–Wallis p-values
plots2 <- list()
for (grp in sort(unique(alpha_df$Group))) {
  df_sub <- alpha_df %>% filter(Group == grp)

  max_y <- max(df_sub$Shannon, na.rm = TRUE)

  p <- ggplot(df_sub, aes(x = tzseason, y = Shannon, fill = tzseason)) +
    geom_boxplot(outlier.shape = 21, outlier.color = "black") +
    scale_fill_brewer(palette = "Set2") +
    labs(
      title = paste("Group", grp, "– Shannon Diversity by Tanzanian Seasons"),
      x = "Tanzanian Seasons", y = "Shannon Index"
    ) +
    theme_minimal(base_size = 13) +
    stat_compare_means(
      method = "kruskal.test",
      label.y = max_y + 0.2,
      label = "p.format"
    )

  plots2[[as.character(grp)]] <- p
}

# Step 3: Combine all 5 plots in a vertical layout (uniform sizing)
combined_plot2 <- wrap_plots(plots2, ncol = 1)

# Display plot
print(combined_plot2)

# Step 4: Pairwise Wilcoxon post-hoc tests across all groups
# Ensure tzseason is a factor
alpha_df$tzseason <- factor(alpha_df$tzseason)

# Step 4: Pairwise Wilcoxon post-hoc tests across all groups
pairwise_stats <- alpha_df %>%
  group_by(Group) %>%
  pairwise_wilcox_test(
    Shannon ~tzseason ,
    p.adjust.method = "BH"
  )
# Step 5: Save outputs (optional)
ggsave("Shannon_Seasonal_Diversity_AllGroups.pdf", combined_plot2, width = 10, height = 20)



write.table(pairwise_stats,"ShannonDiversityAllSeasonsWilcoxonCorrectedTanzanianSeasons.txt",
            sep="\t", quote = FALSE,row.names = FALSE, col.names = TRUE)

library(lubridate)
meta <- sample_data(GP_phylum) %>% as.data.frame()

# Parse month and season

# Set as factor with correct order

meta$tzseason <- factor(meta$tzseason, levels = c("Rainy_DecFeb", "PreHarvest_MarMay", "Harvest_JunAug", "PostHarvest_SepNov"))

# Re-inject updated metadata into phyloseq object
sample_data(GP_phylum)$tzseason <- meta$tzseason
sample_data(GP_phylum)$month <- meta$month

# Transform to relative abundance
GP_rel <- transform_sample_counts(GP_phylum, function(x) x / sum(x))

# Melt the phyloseq object
long_df <- psmelt(GP_rel)

# Ensure season and group are treated properly
long_df$tzseason <- factor(long_df$tzseason, levels = c("Rainy_DecFeb", "PreHarvest_MarMay", "Harvest_JunAug", "PostHarvest_SepNov"))
long_df$Group <- as.factor(long_df$Group)
#meta <- sample_data(GP_phylum) %>% as.data.frame()

library(dplyr)
library(tidyr)
library(purrr)
library(rstatix)

# Keep only relevant columns
test_df <- long_df %>%
  filter(!is.na(tzseason), !is.na(Abundance), !is.na(Genus)) %>%
  select(Sample, Genus, Abundance, tzseason, Group)

# Kruskal-Wallis per Genus per Group
kw_results <- test_df %>%
  group_by(Group, Genus) %>%
  summarise(
    kruskal = list(kruskal_test(data = cur_data(), Abundance ~ tzseason)),
    .groups = "drop"
  ) %>%
  unnest(kruskal) %>%
  group_by(Group) %>%
  mutate(p.adj = p.adjust(p, method = "fdr")) %>%
  ungroup() %>%
  arrange(p.adj)

# Show significant results
sig_genera <- kw_results %>% filter(p.adj < 0.05)
print(sig_genera)


#library(phyloseq)
library(tidyverse)
library(ggpubr)
library(ggthemes)

# Ensure metadata has 'Season' and merge into phyloseq object

long_df <- long_df %>% filter(!is.na(t))

# Get top N genera if desired
top_genera <- long_df %>%
  group_by(Genus) %>%
  summarise(MeanAbund = mean(Abundance)) %>%
  arrange(desc(MeanAbund)) %>%
  slice(1:30) %>%
  pull(Genus)

long_df <- long_df %>% filter(Genus %in% top_genera)

# Run Wilcoxon tests across seasons (Tier 1, all groups pooled)
# Perform Kruskal-Wallis test per genus
stat_results <- long_df %>%
  group_by(Genus) %>%
  summarise(
    pval = tryCatch({
      kruskal.test(Abundance ~ Season)$p.value
    }, error = function(e) NA),
    .groups = "drop"
  ) %>%
  mutate(padj = p.adjust(pval, method = "fdr")) %>%
  arrange(pval)

# Estimate log2 fold change between seasons for visualization
library(ggplot2)

library(dplyr)

# Step 1: Calculate mean abundance per genus
mean_abund <- long_df %>%
  group_by(Genus) %>%
  summarise(mean_abund = mean(Abundance), .groups = "drop")

# Step 2: Join with Kruskal-Wallis p-values
plot_df <- dplyr::left_join(stat_results, mean_abund, by = "Genus") %>%
  mutate(
    Significance = case_when(
      padj < 0.001 ~ "***",
      padj < 0.01 ~ "**",
      padj < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

library(ggplot2)

ggplot(plot_df, aes(x = -log10(padj), y = reorder(Genus, padj))) +
  geom_point(aes(size = mean_abund, color = Significance)) +
  scale_color_manual(
    values = c("ns" = "gray70", "*" = "#FDB863", "**" = "#E66101", "***" = "#5E3C99"),
    name = "Significance"
  ) +
  scale_size_continuous(name = "Mean Abundance", range = c(2, 8)) +
  labs(
    x = expression(-log[10]~"(FDR-adjusted p-value)"),
    y = "Genus",
    title = "Seasonal Variation in Microbiome Composition (Kruskal-Wallis Test)"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5)
  )

# Load required libraries
library(Maaslin2)
library(tidyverse)

# Agglomerate at Genus level if not already
GP_genus <- tax_glom(GP_phylum, taxrank = "Genus")

# Extract abundance matrix (relative abundance)
otu <- as.data.frame(otu_table(GP_genus))
if (taxa_are_rows(GP_genus)) {
  otu <- t(otu)
}

# Extract metadata
meta <- as.data.frame(sample_data(GP_genus))

# Ensure proper variables for modeling
meta$Season <- factor(meta$season, levels = c("Winter", "Spring", "Summer", "Fall"))
meta$Group <- as.factor(meta$Group)

# Optional: CLR or log transform if needed
otu_rel <- otu / rowSums(otu)  # relative abundance


library(dplyr)
library(ggplot2)
library(ggpubr)
library(mesa)

# Step 1: Filter to significant genera (padj < 0.05)
sig_genera <- plot_df %>%
  filter(padj < 0.05) %>%
  pull(Genus)

# Step 2: Summarize abundance by Genus, Season, and Group
bar_df <- long_df %>%
  filter(Genus %in% sig_genera) %>%
  group_by(Genus, Season, Group) %>%
  summarise(mean_abund = mean(Abundance), .groups = "drop")

# Step 3: Plot
barplot <- ggplot(bar_df, aes(x = Season, y = mean_abund, fill = Group)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~ Genus, scales = "free_y") +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "Mean Relative Abundance by Season and Group (Significant Genera)",
    x = "Season", y = "Mean Relative Abundance"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(face = "bold")
  )

barplot

library(ggplot2)
library(ggpubr)
library(dplyr)

# Step 1: Filter to significant genera (padj < 0.05)
sig_genera <- plot_df %>%
  filter(padj < 0.05) %>%
  pull(Genus)

# Step 2: Filter raw data (long_df) to those genera
df_sig <- long_df %>%
  filter(Genus %in% sig_genera)

# Step 3: Plot using raw data + stat_compare_means
barplot <- ggplot(df_sig, aes(x = Season, y = Abundance, fill = Group)) +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.shape = NA) +
  facet_wrap(~ Genus, scales = "free_y") +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "Relative Abundance by Season and Group (Significant Genera)",
    x = "Season", y = "Relative Abundance"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(face = "bold")
  ) +
  stat_compare_means(
    aes(group = Group),
    method = "wilcox.test",
    label = "p.signif",
    hide.ns = TRUE,
    label.y.npc = "top",
    size = 4
  )

barplot

##

library(phyloseq)
# Load required libraries
library(Maaslin2)
library(tidyverse)

# Agglomerate at Genus level if not already
GP_genus <- tax_glom(GP_phylum, taxrank = "Genus")

# Extract abundance matrix (relative abundance)
otu <- as.data.frame(otu_table(GP_genus))
if (taxa_are_rows(GP_genus)) {
  otu <- t(otu)
}

# Extract metadata
meta <- as.data.frame(sample_data(GP_genus))

# Ensure proper variables for modeling
meta$Season <- factor(meta$season, levels = c("Winter", "Spring", "Summer", "Fall"))
meta$Group <- as.factor(meta$Group)

# Optional: CLR or log transform if needed
otu_rel <- otu / rowSums(otu)  # relative abundance

fit_data <- Maaslin2(
  input_data = otu_rel,
  input_metadata = meta,
  output = "Maaslin2_output",
  fixed_effects = c("Season", "Group"),
  normalization = "NONE",
  transform = "LOG",  # or "AST" if data is count-based
  analysis_method = "LM",
  plot_heatmap = TRUE,
  plot_scatter = FALSE
)


library(ggplot2)

results <- read.table("Maaslin2_output/all_results.tsv", header = TRUE, sep = "\t")

# Filter for Season effect and significance
season_effects <- results %>%
  filter(metadata %in% c("SeasonSpring", "SeasonSummer", "SeasonFall")) %>%
  filter(qval < 0.05)

# Forest plot
ggplot(season_effects, aes(x = metadata, y = reorder(feature, coef), color = coef)) +
  geom_point(aes(size = abs(coef))) +
  geom_errorbarh(aes(xmin = coef - stderr, xmax = coef + stderr), height = 0.3) +
  labs(
    x = "Effect Size (log fold-change)",
    y = "Genus",
    title = "Seasonal Associations with Microbial Genus Abundance (MaAsLin2)"
  ) +
  theme_minimal() +
  scale_color_gradient2(low = "blue", mid = "gray90", high = "red", midpoint = 0)



#
library(Maaslin2)

otu_rel <- phyloseq::psmelt(GP_phylum) %>%
  dplyr::group_by(Sample, Genus) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = Genus, values_from = Abundance, values_fill = 0)

otu_rel_mat <- as.data.frame(otu_rel)
rownames(otu_rel_mat) <- otu_rel_mat$Sample
otu_rel_mat <- otu_rel_mat[, -1]

meta <- data.frame(sample_data(GP_phylum))
meta$SampleID <- rownames(meta)

otu_rel_mat <- otu_rel_mat[meta$SampleID, ]

fit_data <- Maaslin2(
  input_data = otu_rel_mat,
  input_metadata = meta,
  output = "Maaslin2_output",
  fixed_effects = c("season", "Group"),
  normalization = "TSS",
  transform = "LOG",
  analysis_method = "LM",
  plot_heatmap = TRUE,
  plot_scatter = TRUE
)

GP_rel <- transform_sample_counts(GP_phylum, function(x) x / sum(x))

otu_rel <- as.data.frame(otu_table(GP_rel))

if (taxa_are_rows(GP_rel)) {
  # Already correct
} else {
  otu_rel <- t(otu_rel)
}

head(rownames(otu_rel))

meta$season <- factor(meta$season, levels = c("Winter", "Spring", "Summer", "Fall"))
meta$Group <- as.factor(meta$Group)

fit_data <- Maaslin2(
  input_data = otu_rel,
  input_metadata = meta,
  output = "Maaslin2_full_output",
  fixed_effects = c("season", "Group"),
  normalization = "TSS",
  transform = "LOG",
  analysis_method = "LM",
  plot_heatmap = TRUE,
  plot_scatter = TRUE,
  max_significance = 1.0
)

otu_rel <- phyloseq::tax_glom(GP_phylum, taxrank = "Genus")
library(microbiome)
otu_rel <- microbiome::transform(otu_rel, "compositional")

tax_table_df <- as.data.frame(tax_table(otu_rel))
genus_names <- tax_table_df$Genus
rownames(otu_table(otu_rel)) <- make.unique(genus_names)

results <- readr::read_tsv("significant_results.tsv")

library(reshape2)
heatmap_df <- results %>%
  dplyr::select(feature, metadata, value) %>%
  tidyr::pivot_wider(names_from = metadata, values_from = value)

heatmap_mat <- as.data.frame(heatmap_df)
rownames(heatmap_mat) <- heatmap_mat$feature
heatmap_mat <- heatmap_mat[, -1]

library(pheatmap)
pheatmap::pheatmap(
  mat = as.matrix(heatmap_mat),
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  main = "Supplementary Figure 3B: Genus-level associations with Season and Group (MaAsLin2)",
  fontsize_row = 10,
  fontsize_col = 10,
  color = colorRampPalette(RColorBrewer::brewer.pal(9, "RdBu"))(100),
  border_color = NA
)

library(phyloseq)
library(Maaslin2)
library(dplyr)
library(tibble)

genus_names <- as.character(tax_table(otu_rel)[, "Genus"])
genus_names[is.na(genus_names) | genus_names == ""] <- "Unclassified"
genus_names <- make.unique(genus_names)
taxa_names(otu_rel) <- genus_names

otu_rel_abund <- transform_sample_counts(otu_rel, function(x) x / sum(x))

abund_table <- as(otu_table(otu_rel_abund), "matrix")

if (taxa_are_rows(otu_rel_abund)) {
  abund_table <- t(abund_table)
}

abund_df <- as.data.frame(abund_table)

meta <- as(sample_data(otu_rel_abund), "data.frame")
meta <- meta[match(rownames(abund_df), rownames(meta)), ]
stopifnot(all(rownames(abund_df) == rownames(meta)))

fit_data <- Maaslin2(
  input_data = abund_df,
  input_metadata = meta,
  output = "Maaslin3_output_genus_named",
  fixed_effects = c("season", "Group"),
  reference = c("season,Winter"),
  normalization = "TSS",
  transform = "LOG",
  analysis_method = "LM",
  plot_heatmap = TRUE,
  plot_scatter = TRUE
)

fit_data <- Maaslin2(
  input_data = abund_df,
  input_metadata = meta,
  output = "Maaslin3_output_genus_named_tzseason",
  fixed_effects = c("tzseason", "Group"),
  reference = c("tzseason,Rainy_DecFeb"),
  normalization = "TSS",
  transform = "LOG",
  analysis_method = "LM",
  plot_heatmap = TRUE,
  plot_scatter = TRUE
)
