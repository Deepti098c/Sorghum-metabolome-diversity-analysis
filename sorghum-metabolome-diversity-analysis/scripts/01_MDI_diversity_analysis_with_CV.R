#!/usr/bin/env Rscript

# ============================================================
# Metabolite diversity and CV analysis (candidate/audit workflow)
#
# Input:
#   data.csv
#   First column: Feature ID
#   Remaining columns: normalized, non-negative intensities
#                     for accessions (one column per accession)
#
# Calculations:
#   1. CV on original normalized intensities
#   2. log10(x + 1) transformation
#   3. CV on log10-transformed intensities
#   4. Relative abundance across accessions using log10(x + 1)
#   5. Shannon and Simpson indices
#   6. Euclidean distance from a uniform relative-abundance profile
#   7. Candidate composite Shannon-Simpson MDI
#   8. Feature-ID-level correlations and plots
#
# IMPORTANT:
#   This is a candidate/audit workflow. It does not establish that
#   these transformations or formulas reproduce the original Figure 1.
#   Confirm the original preprocessing, CV definition, and MDI formula
#   before using these results as the final manuscript values.
#
# CV definition:
#   CV (%) = sample standard deviation / arithmetic mean * 100
#   R's sd() uses the sample standard deviation (n - 1 denominator).
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
})

# -----------------------------
# 1. Read and validate input
# -----------------------------

input_file <- "data.csv"

dat <- read.csv(
  input_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!"Feature ID" %in% names(dat)) {
  stop("Input must contain a column named 'Feature ID'.")
}

feature_id <- as.character(dat[["Feature ID"]])

if (anyNA(feature_id) || any(feature_id == "")) {
  stop("Feature ID contains missing or blank values.")
}

if (anyDuplicated(feature_id)) {
  stop("Duplicate Feature IDs detected. Resolve these before analysis.")
}

intensity_columns <- setdiff(names(dat), "Feature ID")

if (length(intensity_columns) < 2) {
  stop("At least two accession columns are required.")
}

X <- as.matrix(dat[, intensity_columns, drop = FALSE])
storage.mode(X) <- "numeric"

if (anyNA(X) || any(!is.finite(X))) {
  stop("Intensity matrix contains missing or non-finite values.")
}

if (any(X < 0)) {
  stop("Negative intensities detected. This workflow requires non-negative values.")
}

if (nrow(X) != length(feature_id)) {
  stop("Feature ID count does not match the number of matrix rows.")
}

if (any(rowSums(X) <= 0)) {
  stop("At least one feature has zero total intensity across accessions.")
}

cat("Number of metabolite features:", nrow(X), "\n")
cat("Number of accessions:", ncol(X), "\n")

# -----------------------------
# 2. Helper functions
# -----------------------------

# CV (%) based on sample standard deviation.
calculate_cv <- function(x) {
  mean_x <- mean(x, na.rm = TRUE)

  if (!is.finite(mean_x) || mean_x == 0) {
    return(NA_real_)
  }

  (sd(x, na.rm = TRUE) / mean_x) * 100
}

# Min-max scaling to [0, 1].
scale01 <- function(x) {
  rng <- range(x, na.rm = TRUE)

  if (!all(is.finite(rng)) || diff(rng) == 0) {
    return(rep(0, length(x)))
  }

  (x - rng[1]) / diff(rng)
}

# -----------------------------
# 3. CV on original intensities
# -----------------------------

CV_original <- apply(X, 1, calculate_cv)

# -----------------------------
# 4. Log10 transformation
# -----------------------------

X_log10 <- log10(X + 1)

if (any(rowSums(X_log10) <= 0)) {
  stop("At least one feature has zero total intensity after log transformation.")
}

# -----------------------------
# 5. CV on log10-transformed intensities
# -----------------------------

CV_log10 <- apply(X_log10, 1, calculate_cv)

# -----------------------------
# 6. Relative abundance
# -----------------------------

# Each row is one metabolite feature.
# Relative abundance is calculated across accessions for that feature.
P <- X_log10 / rowSums(X_log10)

# -----------------------------
# 7. Shannon diversity
# -----------------------------

Shannon <- apply(P, 1, function(p) {
  p_nonzero <- p[p > 0]
  -sum(p_nonzero * log(p_nonzero))
})

# -----------------------------
# 8. Simpson diversity
# -----------------------------

Simpson <- 1 - rowSums(P^2)

# Scaled Shannon and Simpson values.
Shannon_scaled <- scale01(Shannon)
Simpson_scaled <- scale01(Simpson)

# -----------------------------
# 9. Euclidean distance from uniform profile
# -----------------------------

n_accessions <- ncol(P)
uniform_profile <- rep(1 / n_accessions, n_accessions)

uniform_matrix <- matrix(
  uniform_profile,
  nrow = nrow(P),
  ncol = n_accessions,
  byrow = TRUE
)

Euclidean_distance <- sqrt(
  rowSums((P - uniform_matrix)^2)
)

# Reverse min-max scaling:
# smaller distance from uniformity -> larger score.
MDI_Euclidean <- 1 - scale01(Euclidean_distance)

# -----------------------------
# 10. Candidate composite MDI
# -----------------------------

# Candidate formula only:
# 2 x scaled Shannon + scaled Simpson,
# followed by min-max scaling of the composite.
MDI_Shannon_Simpson <- scale01(
  2 * Shannon_scaled + Simpson_scaled
)

# -----------------------------
# 11. Export feature-level results
# -----------------------------

results <- data.frame(
  Feature_ID = feature_id,
  CV_original_percent = CV_original,
  CV_log10_percent = CV_log10,
  Shannon = Shannon,
  Shannon_scaled = Shannon_scaled,
  Simpson = Simpson,
  Simpson_scaled = Simpson_scaled,
  Euclidean_distance = Euclidean_distance,
  MDI_Euclidean = MDI_Euclidean,
  MDI_Shannon_Simpson = MDI_Shannon_Simpson,
  stringsAsFactors = FALSE
)

write.csv(
  results,
  "MDI_CV_feature_level_results.csv",
  row.names = FALSE
)

# -----------------------------
# 12. Summary statistics
# -----------------------------

summary_table <- results %>%
  select(-Feature_ID) %>%
  summarise(
    across(
      everything(),
      list(
        Mean = ~ mean(.x, na.rm = TRUE),
        Median = ~ median(.x, na.rm = TRUE),
        SD = ~ sd(.x, na.rm = TRUE),
        Min = ~ min(.x, na.rm = TRUE),
        Max = ~ max(.x, na.rm = TRUE)
      )
    )
  )

write.csv(
  summary_table,
  "MDI_CV_summary_statistics.csv",
  row.names = FALSE
)

print(summary_table)

# -----------------------------
# 13. Spearman correlation analysis
# -----------------------------

# All columns are retained in the feature-level table and are matched
# by Feature_ID because they were calculated from the same input rows.
correlation_matrix <- cor(
  results %>% select(-Feature_ID),
  method = "spearman",
  use = "pairwise.complete.obs"
)

write.csv(
  correlation_matrix,
  "MDI_CV_spearman_correlations.csv"
)

cat("\nSpearman correlation matrix:\n")
print(round(correlation_matrix, 3))

# Also export selected correlations relevant to the reviewer.
selected_correlations <- tibble(
  Comparison = c(
    "CV original vs Shannon",
    "CV original vs Simpson",
    "CV original vs candidate composite MDI",
    "CV log10 vs Shannon",
    "CV log10 vs Simpson",
    "CV log10 vs candidate composite MDI",
    "Shannon vs Simpson"
  ),
  Spearman_rho = c(
    cor(results$CV_original_percent, results$Shannon,
        method = "spearman", use = "complete.obs"),
    cor(results$CV_original_percent, results$Simpson,
        method = "spearman", use = "complete.obs"),
    cor(results$CV_original_percent, results$MDI_Shannon_Simpson,
        method = "spearman", use = "complete.obs"),
    cor(results$CV_log10_percent, results$Shannon,
        method = "spearman", use = "complete.obs"),
    cor(results$CV_log10_percent, results$Simpson,
        method = "spearman", use = "complete.obs"),
    cor(results$CV_log10_percent, results$MDI_Shannon_Simpson,
        method = "spearman", use = "complete.obs"),
    cor(results$Shannon, results$Simpson,
        method = "spearman", use = "complete.obs")
  )
)

write.csv(
  selected_correlations,
  "MDI_CV_selected_correlations.csv",
  row.names = FALSE
)

print(selected_correlations)

# -----------------------------
# 14. Cumulative distribution plots
# -----------------------------

plot_data <- results %>%
  select(
    Feature_ID,
    CV_original_percent,
    CV_log10_percent,
    Shannon_scaled,
    Simpson_scaled,
    MDI_Euclidean,
    MDI_Shannon_Simpson
  ) %>%
  pivot_longer(
    cols = -Feature_ID,
    names_to = "Index",
    values_to = "Value"
  ) %>%
  group_by(Index) %>%
  arrange(Value, .by_group = TRUE) %>%
  mutate(Cumulative = row_number() / n()) %>%
  ungroup()

p <- ggplot(
  plot_data,
  aes(x = Value, y = Cumulative)
) +
  geom_area(fill = "#168F8A", alpha = 0.90) +
  facet_wrap(~ Index, scales = "free_x", ncol = 2) +
  labs(
    x = "Value",
    y = "Cumulative proportion",
    title = "CV and candidate metabolite diversity metrics"
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

print(p)

ggsave(
  "CV_Shannon_Simpson_MDI_comparison.pdf",
  plot = p,
  width = 10,
  height = 9
)

# -----------------------------
# 15. Feature ID audit
# -----------------------------

feature_audit <- data.frame(
  Total_features = length(feature_id),
  Unique_Feature_IDs = length(unique(feature_id)),
  Duplicate_Feature_IDs = sum(duplicated(feature_id)),
  Number_of_accessions = ncol(X),
  Original_order_preserved = identical(feature_id, results$Feature_ID)
)

write.csv(
  feature_audit,
  "MDI_CV_feature_ID_audit.csv",
  row.names = FALSE
)

print(feature_audit)

# -----------------------------
# 16. Completion message
# -----------------------------

cat("\nAnalysis completed.\n")
cat("Output files written to the current working directory:\n")
cat("- MDI_CV_feature_level_results.csv\n")
cat("- MDI_CV_summary_statistics.csv\n")
cat("- MDI_CV_spearman_correlations.csv\n")
cat("- MDI_CV_selected_correlations.csv\n")
cat("- CV_Shannon_Simpson_MDI_comparison.pdf\n")
cat("- MDI_CV_feature_ID_audit.csv\n")

cat(
  "\nReminder: confirm that the transformation, CV definition, and MDI formula\n",
  "match the original Figure 1 methods before reporting these as final values.\n"
)
