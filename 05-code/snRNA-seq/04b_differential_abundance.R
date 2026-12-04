# ==============================================================================
# Script:  04b_differential_abundance.R
# Purpose: Assess differences in cell-type relative abundances across
#          experimental conditions using propeller and animal-level
#          biological replicates. Perform overall and pairwise statistical
#          comparisons, adjust for multiple testing, and visualize
#          differential abundances.
# Input:   04-results/snRNA-seq/relative_abundance_per_sample.csv
#          05-code/snRNA-seq/utils/celltype_config.R
# Output:  04-results/snRNA-seq/differential_abundance/
# ==============================================================================

# 1. Load Required Libraries ----
library(speckle)
library(limma)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)

# Set R's global seed
set.seed(42)

# 2. Load Cell-Type Configuration ----
source("05-code/snRNA-seq/utils/celltype_config.R")

# 3. Load Sample-Level Relative Abundance Data ----

abundance_df <- read.csv(
  "04-results/snRNA-seq/relative_abundance_per_sample.csv"
)

# Define experimental condition ordering
condition_order <- c(
  "Control",
  "MCT-Water",
  "MCT-Blumeria"
)

abundance_df$condition <- factor(
  abundance_df$condition,
  levels = condition_order
)

abundance_df$cell_type <- factor(
  abundance_df$cell_type,
  levels = celltype_order
)

# 4. Validate Abundance Data ----

stopifnot(!anyNA(abundance_df$condition))
stopifnot(!anyNA(abundance_df$cell_type))
stopifnot(!anyNA(abundance_df$sample))
stopifnot(!anyNA(abundance_df$n))
stopifnot(all(abundance_df$n >= 0))
stopifnot(all(abundance_df$n == round(abundance_df$n)))

# Verify unique sample/cell-type combinations
stopifnot(!anyDuplicated(
  abundance_df[, c("sample", "cell_type")]
))

# Extract sample metadata
sample_meta <- abundance_df %>%
  select(sample, condition) %>%
  distinct() %>%
  arrange(condition, sample)

# Verify one condition per sample
stopifnot(!anyDuplicated(sample_meta$sample))

# Verify biological replicate counts
print(table(sample_meta$condition))

stopifnot(all(table(sample_meta$condition) == 4))
stopifnot(nrow(sample_meta) == 12)

# Verify all expected sample/cell-type combinations
stopifnot(
  nrow(abundance_df) ==
    nrow(sample_meta) * length(celltype_order)
)

# Verify nuclei counts and proportions
sample_totals <- abundance_df %>%
  group_by(sample) %>%
  summarize(
    calculated_total = sum(n),
    reported_total = first(total_cells),
    n_reported_totals = n_distinct(total_cells),
    total_prop = sum(proportion),
    .groups = "drop"
  )

stopifnot(all(sample_totals$n_reported_totals == 1))
stopifnot(all(sample_totals$calculated_total > 0))
stopifnot(all(
  sample_totals$calculated_total ==
    sample_totals$reported_total
))
stopifnot(all(abs(sample_totals$total_prop - 1) < 1e-8))
stopifnot(all(
  abs(abundance_df$proportion -
        abundance_df$n / abundance_df$total_cells) < 1e-8
))

message("Abundance data validated successfully.")

# 5. Create Nuclei Count Matrix ----

count_matrix <- abundance_df %>%
  select(cell_type, sample, n) %>%
  pivot_wider(
    names_from = sample,
    values_from = n
  ) %>%
  column_to_rownames("cell_type") %>%
  as.matrix()

# Standardize row and column ordering
count_matrix <- count_matrix[
  celltype_order,
  sample_meta$sample,
  drop = FALSE
]

# Verify matrix dimensions and sample alignment
stopifnot(nrow(count_matrix) == 15)
stopifnot(ncol(count_matrix) == 12)
stopifnot(!anyNA(count_matrix))

stopifnot(identical(
  colnames(count_matrix),
  sample_meta$sample
))

print(dim(count_matrix))
print(count_matrix)

# 6. Prepare Data for Propeller ----

prop_list <- convertDataToList(
  count_matrix,
  data.type = "counts",
  transform = "asin"
)

# Verify sample alignment after transformation
stopifnot(identical(
  colnames(prop_list$Proportions),
  sample_meta$sample
))

# 7. Define Experimental Design ----

design <- model.matrix(
  ~ 0 + condition,
  data = sample_meta
)

colnames(design) <- c(
  "Control",
  "Water",
  "Blumeria"
)

rownames(design) <- sample_meta$sample

# Confirm sample alignment
stopifnot(identical(
  rownames(design),
  colnames(prop_list$Proportions)
))

print(design)

# 8. Test Overall Differences Across Conditions ----

anova_results <- propeller.anova(
  prop.list = prop_list,
  design = design,
  coef = c(1, 2, 3),
  robust = TRUE,
  trend = FALSE,
  sort = TRUE
)

anova_results <- anova_results %>%
  rownames_to_column("cell_type")

print(anova_results)

# Export overall results
write.csv(
  anova_results,
  file = file.path(
    "04-results/snRNA-seq/differential_abundance/propeller_anova_results.csv"
  ),
  row.names = FALSE
)

# 9. Perform Pairwise Comparisons ----

contrast_matrix <- makeContrasts(
  Water_vs_Control = Water - Control,
  Blumeria_vs_Water = Blumeria - Water,
  Blumeria_vs_Control = Blumeria - Control,
  levels = design
)

print(contrast_matrix)

# Run propeller for each pairwise comparison
pairwise_results <- lapply(
  colnames(contrast_matrix),
  function(comparison) {
    
    message("Running comparison: ", comparison)
    
    contrast_vector <- contrast_matrix[, comparison]
    
    results <- propeller.ttest(
      prop.list = prop_list,
      design = design,
      contrasts = contrast_vector,
      robust = TRUE,
      trend = FALSE,
      sort = FALSE
    )
    
    # Identify numerator and denominator groups
    numerator <- contrast_vector == 1
    denominator <- contrast_vector == -1
    
    # Calculate untransformed group mean abundances
    mean_numerator <- rowMeans(
      prop_list$Proportions[
        , design[, numerator] == 1,
        drop = FALSE
      ]
    )
    
    mean_denominator <- rowMeans(
      prop_list$Proportions[
        , design[, denominator] == 1,
        drop = FALSE
      ]
    )
    
    results <- results %>%
      rownames_to_column("cell_type") %>%
      mutate(
        comparison = comparison,
        mean_numerator_pct =
          100 * mean_numerator[cell_type],
        mean_denominator_pct =
          100 * mean_denominator[cell_type],
        difference_pct_points =
          mean_numerator_pct - mean_denominator_pct
      ) %>%
      select(
        cell_type,
        comparison,
        mean_numerator_pct,
        mean_denominator_pct,
        difference_pct_points,
        PropRatio,
        Tstatistic,
        P.Value,
        FDR
      ) %>%
      arrange(FDR)
    
    return(results)
  }
)

# Combine all pairwise results
pairwise_results <- bind_rows(pairwise_results)

# Additional FDR correction across all 45 pairwise tests
pairwise_results$FDR_global <- p.adjust(
  pairwise_results$P.Value,
  method = "BH"
)

print(pairwise_results)

# Export pairwise results
write.csv(
  pairwise_results,
  file = file.path(
    "04-results/snRNA-seq/differential_abundance/propeller_pairwise_results.csv"
  ),
  row.names = FALSE
)

# 10. Summarize Significant Abundance Changes ----

# Overall condition effects
significant_anova <- anova_results %>%
  filter(FDR < 0.05)

print(significant_anova)

# Significant pairwise differences
significant_pairwise <- pairwise_results %>%
  filter(FDR < 0.05)

print(significant_pairwise)

# Primary comparison: Blumeria treatment effect
blumeria_results <- pairwise_results %>%
  filter(comparison == "Blumeria_vs_Water") %>%
  arrange(FDR)

print(as_tibble(blumeria_results), n = Inf)

# 11. Visualize Sample-Level Relative Abundances ----

condition_cols <- c(
  "Control" = "#000000",
  "MCT-Water" = "#E41A1C",
  "MCT-Blumeria" = "#984EA3"
)

abundance_plot_df <- abundance_df %>%
  mutate(
    condition = factor(condition, levels = condition_order),
    cell_type = factor(cell_type, levels = celltype_order)
  )

p_abundance <- ggplot(
  abundance_plot_df,
  aes(
    x = condition,
    y = proportion * 100,
    color = condition
  )
) +
  geom_point(
    position = position_jitter(
      width = 0.10, 
      height = 0, 
      seed = 42
    ),
    size = 3,
    alpha = 0.9
  ) +
  stat_summary(
    fun = mean,
    geom = "crossbar",
    width = 0.45,
    color = "black",
    linewidth = 0.4
  ) +
  facet_wrap(
    ~ cell_type,
    scales = "free_y",
    ncol = 3
  ) +
  scale_color_manual(values = condition_cols) +
  labs(
    x = NULL,
    y = "Relative Abundance (%)",
    title = "Cell-Type Relative Abundances"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    
    # Individual panel borders
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.5
    ),
    axis.line = element_blank(),
    
    # Increase spacing between panels
    panel.spacing.x = grid::unit(1, "cm"),
    panel.spacing.y = grid::unit(0.7, "cm"),
    
    # Cell-type title formatting
    strip.background = element_rect(
      fill = "#F0F0F0",
      color = "black",
      linewidth = 0.5
    ),
    strip.text = element_text(
      face = "bold",
      size = 12,
      margin = margin(t = 6, b = 6)
    ),
    
    # Axis formatting
    axis.text.x = element_text(
      size = 10,
      angle = 0,
      hjust = 0.5
    ),
    axis.text.y = element_text(size = 10),
    axis.title.y = element_text(size = 13),
    
    # Main title 
    plot.title = element_text(
      face = "bold",
      size = 16,
      hjust = 0.5
    )
   
  )

print(p_abundance)

ggsave(
  filename = file.path("04-results/snRNA-seq/differential_abundance/relative_abundance_per_animal.png"),
  plot = p_abundance,
  width = 12,
  height = 14,
  units = "in",
  dpi = 300
)

# 12. Visualize Blumeria-Associated Abundance Differences ----

blumeria_plot_df <- blumeria_results %>%
  mutate(
    cell_type = factor(cell_type, levels = celltype_order),
    direction = ifelse(
      difference_pct_points < 0,
      "Lower with Blumeria",
      "Higher with Blumeria"
    )
  ) %>%
  arrange(difference_pct_points) %>%
  mutate(
    cell_type = factor(cell_type, levels = cell_type),
    label_value = sprintf("%+.2f", difference_pct_points)
  )

n_sig_blumeria <- sum(blumeria_plot_df$FDR < 0.05)

caption_text <- if (n_sig_blumeria == 0) {
  "Observed effect sizes only. None of these treatment comparisons were statistically significant after FDR correction."
} else {
  paste0(
    "Observed effect sizes shown. ",
    n_sig_blumeria,
    " treatment comparison(s) were significant at FDR < 0.05."
  )
}

effect_cols <- c(
  "Lower with Blumeria" = "#D96B63",
  "Higher with Blumeria" = "#6BA3D9"
)

xmax <- max(abs(blumeria_plot_df$difference_pct_points)) * 1.25

p_blumeria_effect <- ggplot(
  blumeria_plot_df,
  aes(
    x = difference_pct_points,
    y = cell_type,
    fill = direction
  )
) +
  geom_vline(xintercept = 0, color = "grey70", linewidth = 0.4) +
  geom_col(width = 0.58) +
  geom_text(
    aes(
      x = ifelse(
        difference_pct_points >= 0,
        difference_pct_points + 0.25,
        difference_pct_points - 0.25
      ),
      label = label_value
    ),
    hjust = ifelse(blumeria_plot_df$difference_pct_points >= 0, 0, 1),
    size = 3.5
  ) +
  scale_fill_manual(values = effect_cols) +
  coord_cartesian(xlim = c(-xmax, xmax), clip = "off") +
  labs(
    title = "Blumeria-associated abundance differences",
    subtitle = "Change relative to MCT-Water, in percentage points",
    x = "Difference in relative abundance (percentage points)",
    y = NULL,
    caption = caption_text
  ) +
  theme_classic() +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 11),
    plot.caption = element_text(size = 10, color = "grey30"),
    axis.text.y = element_text(size = 11),
    axis.title.x = element_text(size = 11),
    plot.margin = margin(t = 10, r = 60, b = 10, l = 10)
  ) +
  annotate(
    "text",
    x = -xmax * 0.98,
    y = length(levels(blumeria_plot_df$cell_type)) + 0.9,
    label = "Lower with Blumeria",
    hjust = 0,
    color = effect_cols["Lower with Blumeria"],
    size = 4
  ) +
  annotate(
    "text",
    x = xmax * 0.98,
    y = length(levels(blumeria_plot_df$cell_type)) + 0.9,
    label = "Higher with Blumeria",
    hjust = 1,
    color = effect_cols["Higher with Blumeria"],
    size = 4
  )

print(p_blumeria_effect)

ggsave(
  filename = file.path("04-results/snRNA-seq/differential_abundance/blumeria_abundance_differences.png"),
  plot = p_blumeria_effect,
  width = 10,
  height = 7.5,
  units = "in",
  dpi = 300
)

