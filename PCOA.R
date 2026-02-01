suppressPackageStartupMessages({
  library(vegan)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(viridis)
})

# -------------------------------------------------------------------
# Helper utilities
# -------------------------------------------------------------------

as_binary_factor <- function(x) {
  x <- suppressWarnings(as.integer(as.character(x)))
  factor(x, levels = c(0L, 1L), labels = c("Negative", "Positive"))
}

make_rel_abund_samples_x_features <- function(count_mat) {
  # Input: features x samples (typical genus_counts layout)
  # Output: samples x features (relative abundance)
  if (is.null(rownames(count_mat)) || is.null(colnames(count_mat))) {
    stop("count_mat must have rownames (features) and colnames (samples).")
  }

  denom <- pmax(colSums(count_mat), 1)
  rel <- t(t(count_mat) / denom)
  t(rel)
}

align_meta_and_matrix <- function(meta_df, x_mat, sample_col = "Sample") {
  if (!sample_col %in% names(meta_df)) {
    stop("Missing column in metadata: ", sample_col)
  }
  if (is.null(rownames(x_mat))) {
    stop("x_mat must have rownames corresponding to sample IDs.")
  }

  common <- intersect(meta_df[[sample_col]], rownames(x_mat))
  if (length(common) < 2) {
    stop("Insufficient overlap between metadata and matrix sample IDs.")
  }

  meta_sub <- meta_df %>%
    filter(.data[[sample_col]] %in% common) %>%
    mutate(!!sample_col := factor(.data[[sample_col]], levels = common)) %>%
    arrange(.data[[sample_col]])

  x_sub <- x_mat[as.character(meta_sub[[sample_col]]), , drop = FALSE]

  list(meta = meta_sub, x = x_sub)
}

pcoa_from_bray <- function(x_mat) {
  bc <- vegdist(x_mat, method = "bray")
  ord <- cmdscale(bc, k = 2, eig = TRUE)

  scores <- as.data.frame(ord$points)
  colnames(scores) <- c("PCoA1", "PCoA2")
  scores$Sample <- rownames(scores)

  eig <- ord$eig
  pos_eig_sum <- sum(eig[eig > 0])
  var_expl <- round(100 * eig[1:2] / pos_eig_sum, 1)

  list(bc = bc, scores = scores, var_expl = var_expl)
}

plot_pcoa_by_tac <- function(df, var_expl, title_text, legend_title = "TAC status") {
  ggplot(df, aes(PCoA1, PCoA2, color = TAC)) +
    geom_point(alpha = 0.8, size = 2) +
    stat_ellipse(aes(group = TAC), type = "norm", linetype = 2, alpha = 0.4) +
    scale_color_viridis_d(option = "plasma", end = 0.9, name = legend_title) +
    labs(
      title = title_text,
      subtitle = "Colored by TAC status",
      x = paste0("PCoA1 (", var_expl[1], "%)"),
      y = paste0("PCoA2 (", var_expl[2], "%)")
    ) +
    theme_minimal(base_size = 12) +
    theme(panel.grid = element_blank(), legend.position = "right")
}

plot_pcoa_by_age <- function(df, var_expl, title_text) {
  ggplot(df, aes(PCoA1, PCoA2)) +
    geom_point(aes(color = AgeMonths, shape = TAC), alpha = 0.8, size = 2) +
    scale_color_viridis_c(option = "viridis", name = "Age (months)") +
    scale_shape_discrete(name = "TAC status") +
    labs(
      title = title_text,
      subtitle = "Color = age (months); shape = TAC status",
      x = paste0("PCoA1 (", var_expl[1], "%)"),
      y = paste0("PCoA2 (", var_expl[2], "%)")
    ) +
    theme_minimal(base_size = 12) +
    theme(panel.grid = element_blank(), legend.position = "right")
}

run_permanova_pcoa <- function(meta_df,
                               x_all,
                               flag_col,
                               flag_label,
                               sample_col = "Sample",
                               age_col = "AgeMonths",
                               pid_col = "pid",
                               permutations = 999) {
  required_cols <- c(sample_col, age_col, pid_col, flag_col)
  missing_cols <- setdiff(required_cols, names(meta_df))
  if (length(missing_cols) > 0) {
    stop("Missing columns in meta_df: ", paste(missing_cols, collapse = ", "))
  }

  meta_sub <- meta_df %>%
    transmute(
      Sample = .data[[sample_col]],
      AgeMonths = suppressWarnings(as.numeric(.data[[age_col]])),
      pid = factor(.data[[pid_col]]),
      TAC = as_binary_factor(.data[[flag_col]])
    ) %>%
    drop_na(Sample, AgeMonths, pid, TAC)

  aligned <- align_meta_and_matrix(meta_sub, x_all, sample_col = "Sample")
  meta_use <- aligned$meta
  x_use <- aligned$x

  ord <- pcoa_from_bray(x_use)
  bc <- ord$bc

  permanova <- adonis2(
    bc ~ TAC + AgeMonths,
    data = meta_use,
    permutations = permutations,
    by = "margin",
    strata = meta_use$pid
  )

  plot_df <- ord$scores %>%
    left_join(meta_use, by = "Sample")

  p_tac <- plot_pcoa_by_tac(
    df = plot_df,
    var_expl = ord$var_expl,
    title_text = paste0("PCoA (Bray–Curtis): ", flag_label),
    legend_title = "TAC status"
  )

  p_age <- plot_pcoa_by_age(
    df = plot_df,
    var_expl = ord$var_expl,
    title_text = paste0("PCoA (Bray–Curtis): ", flag_label)
  )

  list(
    permanova = permanova,
    pcoa_df = plot_df,
    var_expl = ord$var_expl,
    plot_tac = p_tac,
    plot_age = p_age
  )
}

save_plot <- function(p, out_path, width = 6.5, height = 5, dpi = 300) {
  dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)
  ggsave(filename = out_path, plot = p, width = width, height = height, dpi = dpi)
}

# -------------------------------------------------------------------
# Example usage
# -------------------------------------------------------------------
# Inputs expected:
#   genus_counts: features x samples count matrix
#   meta_df: metadata data.frame/tibble with Sample, AgeMonths, pid, and TAC flags

# X_all: samples x genera (relative abundance)
X_all <- make_rel_abund_samples_x_features(genus_counts)

# Run analyses
res_giardia <- run_permanova_pcoa(
  meta_df = meta_df,
  x_all = X_all,
  flag_col = "giardia_det",
  flag_label = "Giardia TAC"
)

res_eaec <- run_permanova_pcoa(
  meta_df = meta_df,
  x_all = X_all,
  flag_col = "EAEC_det",
  flag_label = "EAEC TAC"
)

res_campy <- run_permanova_pcoa(
  meta_df = meta_df,
  x_all = X_all,
  flag_col = "campylobacter_jejuni_coli_det",
  flag_label = "Campylobacter jejuni/coli TAC"
)

# View outputs (interactive sessions)
res_giardia$permanova
res_giardia$plot_tac
res_giardia$plot_age

res_eaec$permanova
res_eaec$plot_tac
res_eaec$plot_age

res_campy$permanova
res_campy$plot_tac
res_campy$plot_age

# Save figures (paths parameterized)
out_dir <- "figures/Fig5C"
save_plot(res_giardia$plot_tac, file.path(out_dir, "Fig5C_Giardia_TAC.png"))
save_plot(res_giardia$plot_age, file.path(out_dir, "Fig5C_Giardia_Age.png"))

save_plot(res_eaec$plot_tac, file.path(out_dir, "Fig5C_EAEC_TAC.png"))
save_plot(res_eaec$plot_age, file.path(out_dir, "Fig5C_EAEC_Age.png"))

save_plot(res_campy$plot_tac, file.path(out_dir, "Fig5C_Campy_TAC.png"))
save_plot(res_campy$plot_age, file.path(out_dir, "Fig5C_Campy_Age.png"))
