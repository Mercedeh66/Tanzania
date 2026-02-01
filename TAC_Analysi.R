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
library(phyloseq)
library(ggpubr)

otu_table  <- read.csv("Seasonality_AB_OTU_tanz.csv",  row.names = 1, check.names = FALSE)  # OTU abundance table
taxa_table <- read.csv("Seasonality_AB_TAXA_tanz.csv", row.names = 1, check.names = FALSE)  # Taxonomy table
metadataA  <- read.csv("SeasonalityMETAF_AB_tanz.csv", row.names = 1, check.names = FALSE)  # Sample metadata
tac        <- read.csv("TAC_ELICIT.csv", check.names = FALSE)

tac$DATE   <- tac$scf_date

# 2. Make sure tac has only one row per (pid, DATE)
tac_unique <- tac %>% distinct(pid, DATE, .keep_all = TRUE)

# 3. Turn metadataA’s rownames into a real column *only if* you need it,
#    but in your case you already have a SampleID column, so skip that step.

# 4. Perform the join
metadata_joined <- unique(metadataA %>%
                            # metadataA already has rownames = sample IDs, and a column SampleID too
                            # so just do:
                            dplyr::left_join(tac_unique, by = c("pid","DATE")))

# 5. Now re-assign the rownames from the SampleID column
rownames(metadata_joined) <- metadata_joined$SampleID

# 6. (Optionally) drop the SampleID column if you don't want it twice
metadata_joined$SampleID <- NULL

# 7. Convert factors
metadata_joined$Group <- factor(metadata_joined$Group)
metadata_joined$Batch <- factor(metadata_joined$Batch)

# 8. Read OTU & TAXA and coerce to matrices
otu_mat <- as.matrix(otu_table)
tax_mat <- as.matrix(taxa_table)

# 9. Subset & reorder your OTU matrix to match metadata sample order
common <- intersect(colnames(otu_mat), rownames(metadata_joined))
otu_mat   <- otu_mat[, common]
metadata  <- metadata_joined[common, ]

# 10. Build phyloseq object
OTU      <- otu_table(otu_mat, taxa_are_rows = TRUE)
TAX      <- tax_table(tax_mat)
META     <- sample_data(metadata)
physeq   <- phyloseq(OTU, TAX, META)

physeq


# ─── Three Heatmaps: Campylobacter & Two E. coli Taxa ──────────────────────────


# Helper: build comparison data for a given genus and PCR columns
build_compare_df <- function(physeq, genus_name, tac_cols) {
  # Melt and sum counts for that genus
  df <- psmelt(physeq) %>%
    as_tibble() %>%
    filter(Genus == genus_name) %>%
    group_by(Sample) %>%
    summarise(Count = sum(Abundance), .groups = "drop")

  # Join metadata
  meta_df <- as_tibble(sample_data(physeq), rownames = "Sample")
  df <- df %>% dplyr::left_join(meta_df, by = "Sample")

  # Compute flags
  df <- df %>%
    mutate(
      SeqFlag = if_else(Count > 1, 1L, 0L),
      TacFlag = as.integer(if_any(all_of(tac_cols), ~ . == 1)),
      Category = case_when(
        SeqFlag == 1 & TacFlag == 1 ~ "Agree_Pos",
        SeqFlag == 0 & TacFlag == 0 ~ "Agree_Neg",
        SeqFlag == 1 & TacFlag == 0 ~ "Seq_Only",
        SeqFlag == 0 & TacFlag == 1 ~ "Tac_Only"
      )
    ) %>%
    filter(!is.na(Category))

  # Order samples by pid then Group, create factor levels
  df <- df %>%
    arrange(pid, Group) %>%
    mutate(
      SampleLabel = paste0(pid, "_G", Group),
      SampleLabel = factor(SampleLabel, levels = unique(SampleLabel))
    )

  return(df)
}

# 1. Campylobacter
campy_df  <- build_compare_df(physeq, "Campylobacter",
                              tac_cols = "campylobacter_jejuni_coli_det")

# 2. Escherichia_Shigella (combining ETEC & EPEC flags)
ecoli1_df <- build_compare_df(physeq, "Escherichia_Shigella",
                              tac_cols = c("ST_ETEC_det", "LT_ETEC_det", "tEPEC_det"))

# 3. Enterobacteriaceae (family level)
ecoli2_df <- build_compare_df(physeq, "Enterobacteriaceae",
                              tac_cols = c("ST_ETEC_det", "LT_ETEC_det", "tEPEC_det"))

# Color palette
colors <- c(
  Agree_Pos = "darkgreen",
  Agree_Neg = "grey80",
  Seq_Only  = "gold",
  Tac_Only  = "purple"
)

# Plot function
plot_heatmap <- function(df, title) {
  ggplot(df, aes(x = SampleLabel, y = 1, fill = Category)) +
    geom_tile(color = "white") +
    scale_fill_manual(values = colors, name = "Detection") +
    labs(title = title, x = "Sample (PID_G<timepoint>)", y = NULL) +
    theme_minimal() +
    theme(
      axis.text.y      = element_blank(),
      axis.ticks.y     = element_blank(),
      axis.text.x      = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6),
      panel.grid       = element_blank(),
      plot.title       = element_text(face = "bold")
    )
}

# Generate the three plots
p1 <- plot_heatmap(campy_df,  "Campylobacter: 16S vs PCR")
p3 <- plot_heatmap(ecoli2_df, "Enterobacteriaceae: 16S vs PCR (ETEC/EPEC)")

# Display side-by-side
p1
p3

##Now for all taxa and all tac variables

# ─── 1. Extract TAC flags from physeq sample_data ──────────────────────────────
meta_df <- as_tibble(sample_data(physeq), rownames = "Sample")

# Build per-patient flags
SubingInfec2 <- meta_df %>%
  select(pid,
         adenovirus_40_41_det,
         campylobacter_jejuni_coli_det,
         cryptosporidium_det,
         e_bieneusi_det,
         giardia_det,
         norovirus_gii_det,
         shigella_eiec_det,
         EAEC_det,
         ST_ETEC_det,
         LT_ETEC_det,
         tEPEC_det,
         STEC_det) %>%
  group_by(pid) %>%
  summarize(
    adenovirus               = as.integer(any(adenovirus_40_41_det == 1)),
    campylobacter_jejuni     = as.integer(any(campylobacter_jejuni_coli_det == 1)),
    cryptosporidium          = as.integer(any(cryptosporidium_det == 1)),
    e_bieneusi               = as.integer(any(e_bieneusi_det == 1)),
    giardia                  = as.integer(any(giardia_det == 1)),
    norovirus                = as.integer(any(norovirus_gii_det == 1)),
    shigella                 = as.integer(any(shigella_eiec_det == 1)),
    enteroaggregative_E_coli = as.integer(any(EAEC_det == 1)),
    heat_stable_E_coli       = as.integer(any(ST_ETEC_det == 1)),
    labile_toxin_E_coli      = as.integer(any(LT_ETEC_det == 1)),
    Enteropathogenic_E_coli  = as.integer(any(tEPEC_det == 1)),
    Shigatoxin               = as.integer(any(STEC_det == 1)),
    .groups = "drop"
  )

# ─── 2. Compute per-sample genus relative abundances ───────────────────────────
phy_rel   <- transform_sample_counts(physeq, function(x) x / sum(x))
phy_genus <- tax_glom(phy_rel, taxrank = "Genus")

df_abund <- psmelt(phy_genus) %>%
  as_tibble() %>%
  select(Sample, pid, Genus, Abundance)

# ─── 3. Collapse to per-patient mean abundance per genus ──────────────────────
df_pid <- df_abund %>%
  group_by(pid, Genus) %>%
  summarise(meanRel = mean(Abundance), .groups = "drop")

# ─── 4. Join abundances to the TAC flags ───────────────────────────────────────
df_join <- df_pid %>%
  dplyr::left_join(SubingInfec2, by = "pid")

# ─── 5. Kruskal–Wallis on each genus × each TAC flag, with FDR adjustment ────
genus_list <- unique(df_join$Genus)
flag_list  <- colnames(SubingInfec2)[-1]

results <- expand.grid(
  Genus = genus_list,
  Flag  = flag_list,
  stringsAsFactors = FALSE
) %>%
  tibble::as_tibble() %>%
  mutate(
    pvalue = purrr::map2_dbl(Genus, Flag, function(g, f) {
      sub <- df_join %>% filter(Genus == g)
      if(length(unique(sub[[f]])) < 2) return(NA_real_)
      kr <- kruskal.test(x = sub$meanRel, g = factor(sub[[f]]))
      kr$p.value
    })
  ) %>%
  group_by(Flag) %>%
  mutate(padj = p.adjust(pvalue, method = "BH")) %>%
  ungroup() %>%
  filter(!is.na(padj) & padj < 0.05) %>%
  arrange(Flag, padj)

print(results)

# Assume `results` tibble has columns: Genus, Flag, pvalue, padj

heat_df <- results %>%
  mutate(strength = -log10(padj)) %>%
  select(Genus, Flag, strength) %>%
  complete(Genus, Flag, fill = list(strength = 0))

heat_mat <- heat_df %>%
  pivot_wider(
    id_cols     = "Genus",
    names_from  = "Flag",
    values_from = "strength",
    values_fill = list(strength = 0)
  ) %>%
  tibble::column_to_rownames("Genus") %>%
  as.matrix()

hc          <- hclust(dist(heat_mat))
genus_order <- rownames(heat_mat)[hc$order]

ggplot(heat_df, aes(x = Flag, y = Genus, fill = strength)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(
    option = "magma",
    name   = expression(-log[10](padj)),
    na.value = "white"
  ) +
  labs(
    x     = "TAC Flag",
    y     = "Genus",
    title = "Genus–Infection Associations (Kruskal–Wallis; padj < 0.05)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid  = element_blank()
  )

ggplot(heat_df, aes(x = Flag, y = Genus)) +
  geom_point(aes(size = strength, color = strength)) +
  scale_size_continuous(range = c(1, 6), name = expression(-log[10](padj))) +
  scale_color_viridis_c(name = expression(-log[10](padj)), option = "magma") +
  labs(x="TAC Flag", y="Genus", title="Genus–Infection Associations") +
  theme_minimal() +
  theme(axis.text.x=element_text(angle=45,hjust=1))

# 1a. Pull significant genus–flag pairs for EAEC
eaec_hits <- results %>%
  filter(Flag == "enteroaggregative_E_coli") %>%
  pull(Genus)

# 1b. Compute per‐patient genus means (df_pid from before) joined to EAEC flag
df_eaec <- df_join %>%
  select(pid, Genus, meanRel, enteroaggregative_E_coli) %>%
  filter(Genus %in% eaec_hits)

# 1c. Compute median(meanRel) in EAEC– vs EAEC+
med_df <- df_eaec %>%
  group_by(Genus, enteroaggregative_E_coli) %>%
  summarise(med = median(meanRel), .groups="drop") %>%
  pivot_wider(names_from = enteroaggregative_E_coli,
              names_prefix = "EAEC_",
              values_from  = med) %>%
  mutate(diff = EAEC_1 - EAEC_0)

# 1d. Add taxonomy (phylum)
genus2phy <- data.frame(
  Genus = tax_table(physeq)[, "Genus"],
  Phylum= tax_table(physeq)[, "Phylum"],
  stringsAsFactors = FALSE
) %>% distinct(Genus, .keep_all=TRUE)

med_df <- med_df %>%
  dplyr::left_join(genus2phy, by="Genus")

# 1e. Order genera by phylum and effect size
med_df <- med_df %>%
  arrange(Phylum, diff) %>%
  mutate(Genus = factor(Genus, levels=Genus))

ggplot(med_df, aes(x = diff, y = Genus, fill = Phylum)) +
  geom_col() +
  geom_vline(xintercept = 0, color = "grey50") +
  scale_fill_brewer(palette="Set3", name="Phylum") +
  labs(
    title = "EAEC+ vs EAEC–: Median Change in Genus Abundance",
    x     = "Median(RelAb) in EAEC+ minus EAEC–",
    y     = NULL
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size=8),
    legend.position = "right"
  )

library(patchwork)

tax_df <- as.data.frame(tax_table(physeq), stringsAsFactors=FALSE) %>%
  tibble::rownames_to_column("OTU") %>%
  select(OTU, Genus = Genus, Phylum = Phylum) %>%
  distinct(Genus, .keep_all = TRUE)

plots <- results %>%
  pull(Flag) %>%
  unique() %>%
  purrr::map(function(flag) {
    sig_genera <- results %>%
      filter(Flag == flag) %>%
      pull(Genus)

    med_df <- df_join %>%
      filter(Genus %in% sig_genera) %>%
      group_by(pid, Genus, !!sym(flag)) %>%
      summarise(meanRel = mean(meanRel), .groups="drop") %>%
      group_by(Genus, !!sym(flag)) %>%
      summarise(med = median(meanRel), .groups="drop") %>%
      pivot_wider(names_from = !!sym(flag),
                  names_prefix = "Flag_",
                  values_from  = med,
                  values_fill  = 0) %>%
      rename(`Negative` = Flag_0, `Positive` = Flag_1) %>%
      mutate(diff = Positive - Negative) %>%
      dplyr::left_join(tax_df, by="Genus") %>%
      arrange(Phylum, diff) %>%
      mutate(Genus = factor(Genus, levels = Genus))

    ggplot(med_df, aes(x = diff, y = Genus, fill = Phylum)) +
      geom_col() +
      geom_vline(xintercept = 0, color = "grey50") +
      scale_fill_brewer(palette="Set3", name="Phylum") +
      labs(
        title = paste0(flag, " (n=", nrow(med_df), " genera)"),
        subtitle = "Median(RelAb) Positive − Negative",
        x = "Δ Median Relative Abundance",
        y = NULL
      ) +
      theme_minimal(base_size = 10) +
      theme(
        axis.text.y  = element_text(size = 6),
        plot.title   = element_text(face = "bold", size = 11),
        plot.subtitle= element_text(size = 9)
      )
  })

wrap_plots(plots, ncol = 2)

##Giardia association:
library(vegan)
library(dplyr)
library(tidyr)
library(tibble)
library(lme4)
library(broom.mixed)
library(purrr)

meta_micro <- meta_df %>%
  mutate(
    giardia_det = as.integer(giardia_det),
    pid = factor(pid),
    AgeMonths = case_when(
      Group %in% c("6", "6.0", "6.5") ~ 6,
      Group %in% c("12", "12.0", "12.5") ~ 12,
      Group %in% c("18", "18.0") ~ 18,
      TRUE ~ as.numeric(Group)
    )
  ) %>%
  filter(!is.na(giardia_det), !is.na(AgeMonths))

phy_genus_counts <- tax_glom(physeq, taxrank = "Genus")
otu <- as(otu_table(phy_genus_counts), "matrix")
if (!taxa_are_rows(phy_genus_counts)) otu <- t(otu)
rel_abund <- t(t(otu) / pmax(colSums(otu), 1))
rel_abund <- rel_abund[, meta_micro$Sample, drop = FALSE]

adon <- adonis2(
  t(rel_abund) ~ giardia_det + AgeMonths,
  data = meta_micro,
  permutations = 999,
  method = "bray",
  strata = meta_micro$pid
)
cat("\nPERMANOVA (Bray–Curtis, adjusted for AgeMonths):\n")
print(adon)

pseudocount <- 0.5
otu_pc <- otu + pseudocount
gmean <- function(v) exp(mean(log(v)))
gm_sample <- apply(otu_pc, 2, gmean)
clr_mat <- sweep(log(otu_pc), 2, log(gm_sample), FUN = "-")

clr_df <- as.data.frame(clr_mat) %>%
  tibble::rownames_to_column("Genus") %>%
  pivot_longer(-Genus, names_to = "Sample", values_to = "CLR") %>%
  dplyr::left_join(meta_micro %>% select(Sample, pid, AgeMonths, giardia_det), by = "Sample") %>%
  mutate(pid = factor(pid)) %>%
  filter(!is.na(giardia_det), !is.na(AgeMonths))

cat("\n=== Sanity checks for clr_df ===\n")
cat("Rows in clr_df: ", nrow(clr_df), "\n")
if (!all(c("Genus","Sample","CLR","giardia_det","AgeMonths","pid") %in% names(clr_df))) {
  stop("clr_df is missing required columns: Genus, Sample, CLR, giardia_det, AgeMonths, pid")
}
cat("Distinct genera: ", dplyr::n_distinct(clr_df$Genus), "\n")
cat("Distinct pids: ", dplyr::n_distinct(clr_df$pid), "\n")
cat("giardia_det table (overall):\n"); print(table(clr_df$giardia_det, useNA = "ifany"))
cat("Any NA in key fields?\n")
print(sapply(clr_df[,c("CLR","giardia_det","AgeMonths","pid")], function(x) sum(is.na(x))))

per_genus_summary <- clr_df %>%
  dplyr::group_by(Genus) %>%
  dplyr::summarise(
    n = dplyr::n(),
    n_pid = dplyr::n_distinct(pid),
    n_pos = sum(giardia_det == 1, na.rm=TRUE),
    n_neg = sum(giardia_det == 0, na.rm=TRUE),
    has_variation = dplyr::n_distinct(giardia_det, na.rm=TRUE) >= 2
  ) %>%
  dplyr::arrange(desc(n))
cat("\nPer-genus summary (top 10 rows):\n"); print(head(per_genus_summary, 10))

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble)
  library(lme4); library(lmerTest)
  library(broom); library(broom.mixed)
  library(purrr); library(ggplot2)
  library(vegan)
})

set.seed(1)

meta_df <- as_tibble(sample_data(physeq), rownames = "Sample")

meta_df <- meta_df %>%
  mutate(
    Group = as.character(Group),
    AgeMonths = case_when(
      Group %in% c("6","6.0","6.5")     ~ 6,
      Group %in% c("12","12.0","12.5")  ~ 12,
      Group %in% c("18","18.0")         ~ 18,
      TRUE ~ suppressWarnings(as.numeric(Group))
    ),
    giardia_det = as.integer(giardia_det),
    pid = factor(pid)
  )

phy_genus_counts <- tax_glom(physeq, taxrank = "Genus")
otu <- as(otu_table(phy_genus_counts), "matrix")
if (!taxa_are_rows(phy_genus_counts)) otu <- t(otu)

keep <- intersect(colnames(otu), meta_df$Sample)
otu  <- otu[, keep, drop = FALSE]
meta_df <- meta_df %>% filter(Sample %in% keep)

pseudocount <- 0.5
otu_pc <- otu + pseudocount
gmean <- function(v) exp(mean(log(v)))
gm_sample <- apply(otu_pc, 2, gmean)
clr_mat <- sweep(log(otu_pc), 2, log(gm_sample), FUN = "-")

clr_df <- as.data.frame(clr_mat) %>%
  rownames_to_column("Genus") %>%
  pivot_longer(-Genus, names_to = "Sample", values_to = "CLR") %>%
  dplyr::left_join(meta_df %>% select(Sample, pid, AgeMonths, giardia_det), by = "Sample") %>%
  mutate(giardia_det = as.integer(giardia_det)) %>%
  drop_na(CLR, giardia_det, AgeMonths, pid)

fit_genus <- function(genus_name, data = clr_df, min_n = 6) {
  df <- data %>% filter(Genus == genus_name) %>% drop_na(CLR, giardia_det, AgeMonths, pid)
  if (nrow(df) < min_n) return(tibble())
  if (n_distinct(df$giardia_det) < 2) return(tibble())

  pid_tab <- table(df$pid)
  has_multi_pid <- (length(pid_tab) >= 2) && any(pid_tab >= 2)

  if (has_multi_pid) {
    out <- tryCatch({
      m  <- lmer(CLR ~ giardia_det + AgeMonths + (1|pid), data = df, REML = FALSE)
      sm <- coef(summary(m))
      tibble(
        Genus     = genus_name,
        model     = "lmer",
        term      = "giardia_det",
        estimate  = unname(sm["giardia_det","Estimate"]),
        std.error = unname(sm["giardia_det","Std. Error"]),
        statistic = unname(sm["giardia_det","t value"]),
        p.value   = unname(sm["giardia_det","Pr(>|t|)"]),
        n         = nrow(df),
        n_pid     = length(pid_tab)
      )
    }, error = function(e) tibble())
    if (nrow(out)) return(out)
  }

  tryCatch({
    m  <- lm(CLR ~ giardia_det + AgeMonths, data = df)
    sm <- coef(summary(m))
    tibble(
      Genus     = genus_name,
      model     = "lm",
      term      = "giardia_det",
      estimate  = unname(sm["giardia_det","Estimate"]),
      std.error = unname(sm["giardia_det","Std. Error"]),
      statistic = unname(sm["giardia_det","t value"]),
      p.value   = unname(sm["giardia_det","Pr(>|t|)"]),
      n         = nrow(df),
      n_pid     = length(pid_tab)
    )
  }, error = function(e) tibble())
}

plot_genus <- function(genus_name, data = clr_df) {
  df <- data %>% filter(Genus == genus_name) %>% drop_na(CLR, giardia_det, AgeMonths)
  if (!nrow(df)) return(invisible(NULL))
  df$giardia_det <- factor(df$giardia_det, c(0,1), c("Negative","Positive"))

  p1 <- ggplot(df, aes(AgeMonths, CLR, color = giardia_det)) +
    geom_point(alpha = 0.5) +
    geom_smooth(method = "lm", se = TRUE) +
    labs(title = paste0(genus_name, ": CLR vs Age (by Giardia)"),
         x = "Age (months)", y = "CLR", color = "Giardia") +
    theme_minimal()

  p2 <- ggplot(df, aes(giardia_det, CLR, fill = giardia_det)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7) +
    geom_jitter(width = 0.15, alpha = 0.4) +
    labs(title = paste0(genus_name, ": CLR by Giardia status"),
         x = NULL, y = "CLR") +
    theme_minimal() + theme(legend.position = "none")

  if (requireNamespace("patchwork", quietly = TRUE)) {
    (p1 + p2 + patchwork::plot_layout(widths = c(2,1)))
  } else { print(p1); print(p2) }
}

run_many_genera <- function(genus_vec = NULL, data = clr_df) {
  if (is.null(genus_vec)) genus_vec <- sort(unique(data$Genus))
  purrr::map_dfr(genus_vec, ~fit_genus(.x, data = data)) %>%
    mutate(padj = if ("p.value" %in% names(.)) p.adjust(p.value, method = "fdr") else NA_real_) %>%
    arrange(padj, p.value)
}

all_results <- run_many_genera()
cat("Fitted genera:", nrow(all_results), "\n")
head(all_results)

sig_results <- all_results %>% filter(!is.na(padj) & padj < 0.05)
cat("Significant (FDR<0.05):", nrow(sig_results), "\n")
sig_results

rel_abund <- t(t(otu) / pmax(colSums(otu), 1))
X <- t(rel_abund)
meta_perm <- meta_df %>%
  select(Sample, giardia_det, AgeMonths, pid) %>%
  mutate(giardia_det = factor(giardia_det)) %>%
  filter(Sample %in% rownames(X))
X <- X[meta_perm$Sample, , drop = FALSE]

adon <- adonis2(X ~ giardia_det + AgeMonths, data = meta_perm,
                permutations = 999, method = "bray", strata = meta_perm$pid)
cat("\nPERMANOVA (Bray; strata=pid):\n"); print(adon)

fit_int <- function(df) {
  tryCatch({
    if (n_distinct(df$giardia_det) < 2) return(NULL)
    m <- lmer(CLR ~ giardia_det * AgeMonths + (1|pid), data = df)
    broom.mixed::tidy(m, effects = "fixed") %>%
      filter(grepl("giardia_det:AgeMonths", term)) %>%
      mutate(Genus = df$Genus[1])
  }, error = function(e) NULL)
}

int_res <- clr_df %>%
  group_by(Genus) %>%
  group_modify(~{
    res <- fit_int(.x)
    if (is.null(res)) tibble()
    else res
  }) %>%
  ungroup() %>%
  mutate(padj = p.adjust(p.value, method = "BH")) %>%
  arrange(padj)

cat("\nGiardia × AgeMonths interaction terms (do associations vary by age?):\n")
print(int_res %>% filter(padj < 0.05))
