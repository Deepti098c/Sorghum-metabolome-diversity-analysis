#!/usr/bin/env Rscript

# ================================================================
# Supplementary figure: feature-matched correlations of CV with
# Shannon, Simpson, and MDI.
#
# INPUT:
#   MDI_CV_feature_level_results.csv
#
# Required columns:
#   Feature_ID
#   CV_original_percent
#   Shannon
#   Simpson
#   MDI_Shannon_Simpson
#
# IMPORTANT:
#   Use this script only after confirming that the CV, Shannon,
#   Simpson, and MDI columns contain the FINAL manuscript values.
#   In particular, MDI_Shannon_Simpson in the earlier candidate
#   workflow is a candidate calculation, not a verified reproduction
#   of the original MDI formula. Replace/map that column if needed.
#
#   Rows are matched by Feature_ID. Do NOT sort each metric
#   independently before calculating correlations.
#
# OUTPUT:
#   Supplementary_Figure_CV_Shannon_Simpson_MDI.pdf
#   Supplementary_Figure_CV_Shannon_Simpson_MDI.png
#   Supplementary_CV_Diversity_Spearman_correlations.csv
#   Supplementary_CV_Diversity_feature_ID_audit.csv
# ================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
})

# -----------------------------
# 1. Input file and column names
# -----------------------------

input_file <- "MDI_CV_feature_level_results.csv"

# Edit this mapping if your final table uses different column names.
id_col       <- "Feature_ID"
cv_col       <- "CV_original_percent"
shannon_col  <- "Shannon"
simpson_col  <- "Simpson"
mdi_col      <- "MDI_Shannon_Simpson"

dat <- read_csv(input_file, show_col_types = FALSE)

required_cols <- c(
  id_col, cv_col, shannon_col, simpson_col, mdi_col
)

missing_cols <- setdiff(required_cols, names(dat))
if (length(missing_cols) > 0) {
  stop(
    "Missing required columns: ",
    paste(missing_cols, collapse = ", "),
    "\nCheck the column names at the top of this script."
  )
}

# Keep only the required columns and use clear names.
dat <- dat %>%
  transmute(
    Feature_ID = as.character(.data[[id_col]]),
    CV = as.numeric(.data[[cv_col]]),
    Shannon = as.numeric(.data[[shannon_col]]),
    Simpson = as.numeric(.data[[simpson_col]]),
    MDI = as.numeric(.data[[mdi_col]])
  )

# -----------------------------
# 2. Feature ID and data checks
# -----------------------------

if (anyNA(dat$Feature_ID) || any(dat$Feature_ID == "")) {
  stop("Missing or blank Feature_ID values detected.")
}

if (anyDuplicated(dat$Feature_ID)) {
  stop("Duplicate Feature_ID values detected. Resolve before analysis.")
}

if (any(!is.finite(as.matrix(dat[, c("CV", "Shannon", "Simpson", "MDI")])))) {
  stop("Missing or non-finite values detected in one or more analysis columns.")
}

if (any(dat$CV < 0)) {
  stop("CV values should not be negative.")
}

# Feature_ID is retained as the row-level matching key.
# No independent sorting of metric columns is performed.

feature_audit <- tibble(
  Number_of_features = nrow(dat),
  Number_of_unique_Feature_IDs = n_distinct(dat$Feature_ID),
  Duplicate_Feature_IDs = sum(duplicated(dat$Feature_ID)),
  Missing_values_in_analysis_columns = sum(
    !complete.cases(dat[, c("CV", "Shannon", "Simpson", "MDI")])
  ),
  Feature_ID_order_preserved = identical(dat$Feature_ID,
                                          as.character(dat$Feature_ID))
)

write_csv(
  feature_audit,
  "Supplementary_CV_Diversity_feature_ID_audit.csv"
)

# -----------------------------
# 3. Spearman correlations
# -----------------------------

metrics <- c("Shannon", "Simpson", "MDI")

correlation_results <- lapply(metrics, function(metric) {
  test <- cor.test(
    dat$CV,
    dat[[metric]],
    method = "spearman",
    exact = FALSE
  )

  tibble(
    Comparison = paste("CV vs", metric),
    Metric = metric,
    N_features = sum(complete.cases(dat[, c("CV", metric)])),
    Spearman_rho = unname(test$estimate),
    P_value = test$p.value
  )
}) %>%
  bind_rows() %>%
  mutate(
    P_value_label = case_when(
      P_value < 0.001 ~ "P < 0.001",
      TRUE ~ paste0("P = ", formatC(P_value, format = "g", digits = 3))
    ),
    Rho_label = paste0(
      "Spearman \u03c1 = ",
      formatC(Spearman_rho, format = "f", digits = 3)
    ),
    Annotation = paste(Rho_label, P_value_label, sep = "\n")
  )

write_csv(
  correlation_results,
  "Supplementary_CV_Diversity_Spearman_correlations.csv"
)

print(correlation_results)

# -----------------------------
# 4. Prepare data for plotting
# -----------------------------

plot_data <- dat %>%
  select(Feature_ID, CV, all_of(metrics)) %>%
  pivot_longer(
    cols = all_of(metrics),
    names_to = "Metric",
    values_to = "Diversity_value"
  ) %>%
  left_join(
    correlation_results %>% select(Metric, Annotation),
    by = "Metric"
  ) %>%
  mutate(
    Metric = factor(
      Metric,
      levels = c("Shannon", "Simpson", "MDI"),
      labels = c("A. Shannon index", "B. Simpson index", "C. MDI")
    )
  )

# Place the correlation annotation near the upper-left of each panel.
annotation_data <- plot_data %>%
  group_by(Metric, Annotation) %>%
  summarise(
    x = min(CV) + 0.04 * diff(range(CV)),
    y = max(Diversity_value) - 0.05 * diff(range(Diversity_value)),
    .groups = "drop"
  )

# -----------------------------
# 5. Create supplementary plot
# -----------------------------

p <- ggplot(
  plot_data,
  aes(x = CV, y = Diversity_value)
) +
  geom_point(
    alpha = 0.45,
    size = 1.15
  ) +
  geom_smooth(
    method = "loess",
    formula = y ~ x,
    se = TRUE,
    linewidth = 0.7
  ) +
  geom_text(
    data = annotation_data,
    aes(x = x, y = y, label = Annotation),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1,
    size = 3.5
  ) +
  facet_wrap(
    ~ Metric,
    scales = "free_y",
    ncol = 3
  ) +
  labs(
    x = "Coefficient of variation (CV, %)",
    y = "Diversity index",
    title = "Feature-level relationships between CV and diversity indices"
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 11),
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    panel.spacing = grid::unit(1.2, "lines")
  )

print(p)

# -----------------------------
# 6. Save figure
# -----------------------------

ggsave(
  "Supplementary_Figure_CV_Shannon_Simpson_MDI.pdf",
  plot = p,
  width = 12,
  height = 4.8,
  units = "in"
)

ggsave(
  "Supplementary_Figure_CV_Shannon_Simpson_MDI.png",
  plot = p,
  width = 12,
  height = 4.8,
  units = "in",
  dpi = 600
)

cat("\nAnalysis completed.\n")
cat("Files generated:\n")
cat("- Supplementary_Figure_CV_Shannon_Simpson_MDI.pdf\n")
cat("- Supplementary_Figure_CV_Shannon_Simpson_MDI.png\n")
cat("- Supplementary_CV_Diversity_Spearman_correlations.csv\n")
cat("- Supplementary_CV_Diversity_feature_ID_audit.csv\n")
cat("\nIMPORTANT: Confirm that all four input columns represent the\n")
cat("final, verified manuscript calculations before submission.\n")
