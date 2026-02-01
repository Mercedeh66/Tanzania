suppressPackageStartupMessages({
  library(phyloseq)
  library(mia)
  library(TreeSummarizedExperiment)
  library(dplyr)
  library(tidyr)
  library(lubridate)
  library(ggplot2)
  library(vegan)
  library(ggpubr)
  library(rstatix)
  library(patchwork)
})

# =========================
# INPUT FILES (local)
# =========================
otu_path  <- "Seasonality_AB_OTU_tanz.csv"
tax_path  <- "Seasonality_AB_TAXA_tanz.csv"
meta_path <- "SeasonalityMETAF_AB_tanz.csv"

# =========================
# LOAD DATA
# =========================
otu  <- read.csv(otu_path,  row.names = 1, check.names = FALSE)
tax  <- read.csv(tax_path,  row.names = 1, check.names = FALSE)
meta <- read.csv(meta_path, row.names = 1, check.names = FALSE)

meta$Group <- factor(meta$Group)
if ("Batch" %in% names(meta)) meta$Batch <- factor(meta$Batch)

# =========================
# PHYLOSEQ OBJECT
# =========================
ps <- phyloseq(
  otu_table(as.matrix(otu), taxa_are_rows = TRUE),
  tax_table(as.matrix(tax)),
  sample_data(meta)
)

ps_genus <- tax_glom(ps, taxrank = "Genus", NArm = FALSE)

# =========================
# TREE SUMMARIZED EXPERIMENT
# =========================
tse <- makeTreeSummarizedExperimentFromPhyloseq(ps_genus)

# =========================
# SEASON VARIABLES
# =========================
cd <- as.data.frame(colData(tse))
cd$DATE <- as.Date(cd$DATE)

cd$Season <- case_when(
  month(cd$DATE) %in% c(12, 1, 2) ~ "Winter",
  month(cd$DATE) %in% c(3, 4, 5)  ~ "Spring",
  month(cd$DATE) %in% c(6, 7, 8)  ~ "Summer",
  month(cd$DATE) %in% c(9, 10, 11)~ "Fall"
)

cd$tzseason <- case_when(
  month(cd$DATE) %in% c(12, 1, 2) ~ "Rainy_DecFeb",
  month(cd$DATE) %in% c(3, 4, 5)  ~ "PreHarvest_MarMay",
  month(cd$DATE) %in% c(6, 7, 8)  ~ "Harvest_JunAug",
  month(cd$DATE) %in% c(9, 10, 11)~ "PostHarvest_SepNov"
)

cd$Season   <- factor(cd$Season,   levels = c("Winter","Spring","Summer","Fall"))
cd$tzseason <- factor(cd$tzseason, levels = c("Rainy_DecFeb","PreHarvest_MarMay",
                                              "Harvest_JunAug","PostHarvest_SepNov"))

colData(tse) <- DataFrame(cd)

# =========================
# ALPHA DIVERSITY (SHANNON)
# =========================
tse <- estimateDiversity(tse, index = "shannon", name = "Shannon")
alpha_df <- as.data.frame(colData(tse))

# Kruskal + pairwise Wilcoxon
kw_shannon <- kruskal.test(Shannon ~ Group, data = alpha_df)

pairwise_shannon <- alpha_df %>%
  group_by(Group) %>%
  pairwise_wilcox_test(
    Shannon ~ Season,
    p.adjust.method = "BH"
  )

# Boxplots
p_alpha <- ggplot(alpha_df, aes(Season, Shannon, fill = Season)) +
  geom_boxplot(outlier.shape = NA) +
  facet_wrap(~ Group, scales = "free_y") +
  scale_fill_brewer(palette = "Set2") +
  theme_minimal(base_size = 13)

p_alpha

# =========================
# BETA DIVERSITY (BRAY)
# =========================
tse_rel <- transformAssay(tse, method = "relabundance")

bc <- vegdist(t(assay(tse_rel)), method = "bray")
ord <- cmdscale(bc, k = 2, eig = TRUE)

pcoa_df <- as.data.frame(ord$points)
colnames(pcoa_df) <- c("PCoA1","PCoA2")
pcoa_df$Sample <- rownames(pcoa_df)

pcoa_df <- left_join(
  pcoa_df,
  alpha_df %>% rownames_to_column("Sample"),
  by = "Sample"
)

var_exp <- round(100 * ord$eig[1:2] / sum(ord$eig[ord$eig > 0]), 1)

p_pcoa <- ggplot(pcoa_df, aes(PCoA1, PCoA2, color = Group)) +
  geom_point(size = 2, alpha = 0.8) +
  stat_ellipse(type = "norm", linetype = 2) +
  labs(
    x = paste0("PCoA1 (", var_exp[1], "%)"),
    y = paste0("PCoA2 (", var_exp[2], "%)")
  ) +
  theme_minimal(base_size = 13)

p_pcoa

# =========================
# PERMANOVA + DISPERSION
# =========================
meta_perm <- alpha_df %>%
  select(Group, Season, tzseason, everything())

adon_res <- adonis2(
  bc ~ Group + Season,
  data = meta_perm,
  permutations = 999
)

disp <- betadisper(bc, meta_perm$Group)
disp_test <- permutest(disp)

adon_res
disp_test
