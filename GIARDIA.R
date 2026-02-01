###############################
## Tanzania Proj — TAC × Microbiome (Giardia, Age-adjusted, per Genus)
###############################

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(tibble); library(purrr)
  library(phyloseq); library(mia); library(miaViz)   # phyloseq needed; mia* harmless if already loaded
  library(lme4); library(lmerTest)                  # for mixed models + p-values
  library(broom); library(broom.mixed)              # tidy outputs
  library(vegan)                                    # PERMANOVA
})

set.seed(1)

## ========= 0) Load inputs =========
otu_table_path  <- "Seasonality_AB_OTU_tanz.csv"
taxa_table_path <- "Seasonality_AB_TAXA_tanz.csv"
meta_path       <- "SeasonalityMETAF_AB_tanz.csv"
tac_path        <- "TAC_ELICIT.csv"

otu_table  <- read.csv(otu_table_path,  row.names = 1, check.names = FALSE)
taxa_table <- read.csv(taxa_table_path, row.names = 1, check.names = FALSE)
metadataA  <- read.csv(meta_path,       row.names = 1, check.names = FALSE)
tac        <- read.csv(tac_path,        check.names = FALSE)

## ========= 1) Join TAC into your metadata =========
tac$DATE <- tac$scf_date
tac_unique <- tac %>% distinct(pid, DATE, .keep_all = TRUE)

metadata_joined <- metadataA %>%
  dplyr::left_join(tac_unique, by = c("pid", "DATE")) %>%
  distinct()

if ("SampleID" %in% names(metadata_joined)) {
  rownames(metadata_joined) <- metadata_joined$SampleID
  metadata_joined$SampleID <- NULL
}

if ("Group" %in% names(metadata_joined)) metadata_joined$Group <- factor(metadata_joined$Group)
if ("Batch" %in% names(metadata_joined)) metadata_joined$Batch <- factor(metadata_joined$Batch)

## ========= 2) Build phyloseq object =========
otu_mat <- as.matrix(otu_table)
tax_mat <- as.matrix(taxa_table)

common_samples <- intersect(colnames(otu_mat), rownames(metadata_joined))
otu_mat   <- otu_mat[, common_samples, drop = FALSE]
metadata  <- metadata_joined[common_samples, , drop = FALSE]

OTU   <- otu_table(otu_mat, taxa_are_rows = TRUE)
TAX   <- tax_table(tax_mat)
META  <- sample_data(metadata)
physeq <- phyloseq(OTU, TAX, META)

## ========= 3) Strict Genus-by-name aggregation =========
otu <- as(otu_table(physeq), "matrix")
if (!taxa_are_rows(physeq)) otu <- t(otu)

tx <- as.data.frame(tax_table(physeq), stringsAsFactors = FALSE)
tx <- tx[rownames(otu), , drop = FALSE]

genus_vec <- tx$Genus
genus_vec[is.na(genus_vec) | genus_vec == ""] <- "Unassigned"
genus_vec <- as.character(genus_vec)

genus_counts <- rowsum(otu, group = genus_vec)

pick_first_non_na <- function(x) { x[which(!is.na(x) & x != "")[1]] }
phylum_by_genus <- tapply(tx$Phylum, INDEX = genus_vec, FUN = function(z) {
  v <- z[!is.na(z) & z != ""]
  if (length(v)) v[1] else NA_character_
})

tax_genus <- data.frame(
  Genus  = rownames(genus_counts),
  Phylum = unname(phylum_by_genus[rownames(genus_counts)]),
  row.names = rownames(genus_counts),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

phy_genus_byname <- phyloseq(
  otu_table(genus_counts, taxa_are_rows = TRUE),
  tax_table(as.matrix(tax_genus)),
  sample_data(sample_data(physeq))
)

## ========= 4) Build AgeMonths =========
meta_df <- as_tibble(sample_data(phy_genus_byname), rownames = "Sample") %>%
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

keep_samples <- intersect(colnames(genus_counts), meta_df$Sample)
genus_counts <- genus_counts[, keep_samples, drop = FALSE]
meta_df      <- meta_df %>% filter(Sample %in% keep_samples)

## ========= 5) CLR transform =========
pseudocount <- 0.5
gc_pc <- genus_counts + pseudocount
gmean <- function(v) exp(mean(log(v)))
gm_sample <- apply(gc_pc, 2, gmean)

clr_mat <- sweep(log(gc_pc), 2, log(gm_sample), FUN = "-")

clr_df <- as.data.frame(clr_mat) %>%
  rownames_to_column("Genus") %>%
  pivot_longer(-Genus, names_to = "Sample", values_to = "CLR") %>%
  dplyr::left_join(meta_df %>% select(Sample, pid, AgeMonths, giardia_det), by = "Sample") %>%
  mutate(giardia_det = as.integer(giardia_det)) %>%
  drop_na(CLR, giardia_det, AgeMonths, pid)

## ========= 6) Per-genus modeling =========
fit_genus <- function(genus_name, data = clr_df, min_n = 6) {
  df <- data %>% filter(Genus == genus_name)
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

run_many_genera <- function(genus_vec = NULL, data = clr_df) {
  if (is.null(genus_vec)) genus_vec <- sort(unique(data$Genus))
  purrr::map_dfr(genus_vec, ~fit_genus(.x, data = data)) %>%
    mutate(padj = if ("p.value" %in% names(.)) p.adjust(p.value, method = "BH") else NA_real_) %>%
    arrange(padj, p.value)
}

all_results <- run_many_genera(data = clr_df)

## ========= 7) Community-level PERMANOVA =========
rel_abund <- t(t(genus_counts) / pmax(colSums(genus_counts), 1))
X <- t(rel_abund)

meta_perm <- meta_df %>%
  select(Sample, giardia_det, AgeMonths, pid) %>%
  mutate(giardia_det = factor(giardia_det), pid = factor(pid))

common_samples <- intersect(rownames(X), meta_perm$Sample)
X2 <- X[common_samples, , drop = FALSE]
meta_perm2 <- meta_perm %>% filter(Sample %in% common_samples)

adon <- adonis2(
  X2 ~ giardia_det + AgeMonths,
  data = meta_perm2,
  permutations = 999,
  method = "bray",
  strata = meta_perm2$pid
)

print(adon)
