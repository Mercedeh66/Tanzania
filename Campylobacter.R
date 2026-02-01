# Start this after Campylobacter Code

# Ensure campylobacter_jejuni_coli_det exists in metadata and is numeric 0/1
stopifnot("campylobacter_jejuni_coli_det" %in% names(meta_df))
meta_df <- meta_df %>%
  dplyr::mutate(campylobacter_jejuni_coli_det = as.integer(campylobacter_jejuni_coli_det))

# Align CLR table with Campylobacter
eaec_clr_df <- clr_df %>%
  dplyr::left_join(meta_df %>% dplyr::select(Sample, campylobacter_jejuni_coli_det), by = "Sample") %>%
  tidyr::drop_na(campylobacter_jejuni_coli_det)

library(lme4)

fit_genus_eaec <- function(genus_name, data = eaec_clr_df, min_n = 6) {
  df <- data %>% dplyr::filter(Genus == genus_name) %>%
    tidyr::drop_na(CLR, campylobacter_jejuni_coli_det, AgeMonths, pid)

  if (nrow(df) < min_n) return(tibble())
  if (dplyr::n_distinct(df$campylobacter_jejuni_coli_det) < 2) return(tibble())

  pid_tab <- table(df$pid)
  has_multi_pid <- (length(pid_tab) >= 2) && any(pid_tab >= 2)

  # Prefer mixed model; fallback to lm if random effect not estimable
  if (has_multi_pid) {
    out <- tryCatch({
      m  <- lmer(CLR ~ campylobacter_jejuni_coli_det + AgeMonths + (1|pid), data = df, REML = FALSE)
      sm <- coef(summary(m))
      tibble(
        Genus     = genus_name,
        model     = "lmer",
        term      = "campylobacter_jejuni_coli_det",
        estimate  = unname(sm["campylobacter_jejuni_coli_det","Estimate"]),
        std.error = unname(sm["campylobacter_jejuni_coli_det","Std. Error"]),
        statistic = unname(sm["campylobacter_jejuni_coli_det","t value"]),
        p.value   = unname(sm["campylobacter_jejuni_coli_det","Pr(>|t|)"]),
        n         = nrow(df),
        n_pid     = length(pid_tab)
      )
    }, error = function(e) tibble())
    if (nrow(out)) return(out)
  }

  tryCatch({
    m  <- lm(CLR ~ campylobacter_jejuni_coli_det + AgeMonths, data = df)
    sm <- coef(summary(m))
    tibble(
      Genus     = genus_name,
      model     = "lm",
      term      = "campylobacter_jejuni_coli_det",
      estimate  = unname(sm["campylobacter_jejuni_coli_det","Estimate"]),
      std.error = unname(sm["campylobacter_jejuni_coli_det","Std. Error"]),
      statistic = unname(sm["campylobacter_jejuni_coli_det","t value"]),
      p.value   = unname(sm["campylobacter_jejuni_coli_det","Pr(>|t|)"]),
      n         = nrow(df),
      n_pid     = length(pid_tab)
    )
  }, error = function(e) tibble())
}

run_many_genera_eaec <- function(genus_vec = NULL, data = eaec_clr_df) {
  if (is.null(genus_vec)) genus_vec <- sort(unique(data$Genus))
  purrr::map_dfr(genus_vec, ~fit_genus_eaec(.x, data = data)) %>%
    dplyr::mutate(padj = if ("p.value" %in% names(.)) p.adjust(p.value, method = "BH") else NA_real_) %>%
    dplyr::arrange(padj, p.value)
}

eaec_results <- run_many_genera_eaec(data = eaec_clr_df)
eaec_sig     <- eaec_results %>% dplyr::filter(!is.na(padj) & padj < 0.05)
cat("Campylobacter per-genus models fitted:", nrow(eaec_results), " | FDR<0.05:", nrow(eaec_sig), "\n")
head(eaec_results)

library(vegan)

# Relative abundance (genus x sample) → samples x genera
rel_abund <- t(t(genus_counts) / pmax(colSums(genus_counts), 1))
X <- t(rel_abund)

meta_perm_eaec <- meta_df %>%
  dplyr::select(Sample, campylobacter_jejuni_coli_det, AgeMonths, pid) %>%
  dplyr::mutate(campylobacter_jejuni_coli_det = factor(campylobacter_jejuni_coli_det), pid = factor(pid))

common_samples <- intersect(rownames(X), meta_perm_eaec$Sample)
meta_perm_eaec2 <- meta_perm_eaec %>%
  dplyr::filter(Sample %in% common_samples) %>%
  tidyr::drop_na(campylobacter_jejuni_coli_det, AgeMonths, pid)

X2 <- X[meta_perm_eaec2$Sample, , drop = FALSE]

# Run PERMANOVA (overall model and per-term partition)
adon_eaec <- adonis2(
  X2 ~ campylobacter_jejuni_coli_det + AgeMonths,
  data         = meta_perm_eaec2,
  permutations = 999,
  method       = "bray",
  strata       = meta_perm_eaec2$pid
)
cat("\nPERMANOVA (Campylobacter model):\n"); print(adon_eaec)

adon_eaec_margin <- adonis2(
  X2 ~ campylobacter_jejuni_coli_det + AgeMonths,
  data         = meta_perm_eaec2,
  permutations = 999,
  method       = "bray",
  strata       = meta_perm_eaec2$pid,
  by           = "margin"
)
cat("\nPERMANOVA by term (Campylobacter, age-adjusted):\n"); print(adon_eaec_margin)

library(ggplot2)
library(dplyr)

bc <- vegdist(X2, method = "bray")
ord <- cmdscale(bc, k = 2, eig = TRUE)
pc  <- as.data.frame(ord$points); colnames(pc) <- c("PCoA1","PCoA2")
pc$Sample <- rownames(pc)
plot_df <- pc %>% dplyr::left_join(meta_perm_eaec2, by = "Sample")
var_expl <- round(100 * ord$eig[1:2] / sum(ord$eig[ord$eig > 0]), 1)

gg_eaec1 <- ggplot(plot_df, aes(PCoA1, PCoA2, color = campylobacter_jejuni_coli_det)) +
  geom_point(alpha = 0.7, size = 2) +
  stat_ellipse(type = "norm", linetype = 2, alpha = 0.5) +
  labs(
    title = "PCoA (Bray–Curtis) of Genus-level Profiles",
    subtitle = "Colored by campylobacter_jejuni status; ellipses are illustrative",
    x = paste0("PCoA1 (", var_expl[1], "%)"),
    y = paste0("PCoA2 (", var_expl[2], "%)"),
    color = "campylobacter_jejuni"
  ) +
  theme_minimal(base_size = 12)

ggsave("Figure_EAEC1_PCoA.png", gg_eaec1, width = 6.5, height = 5, dpi = 300)
gg_eaec1
