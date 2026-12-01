# ==============================================================================
# Script: get_Diversity_ITS2.R
# Purpose: ITS2 fungal alpha and beta diversity analysis
# Groups: Control, MCT-Water, MCT-Blumeria
# ==============================================================================

# Load Libraries ----
library(vegan)
library(readr)
library(dplyr)
library(tibble)
library(ggplot2)
library(ggpubr)
library(rstatix)
library(ggtext)


# Read input data ----
df <- read_csv("02-processed/microbiome/ITS2_fungi_relative_abundance.csv")
metadata <- read_csv("00-metadata/microbiome/Blumeria_ITS2_Metadata.csv") 

# Build abundance matrix ----
taxa_mat <- df %>%
  column_to_rownames("Taxa") %>%
  as.matrix()

# Transpose: samples as rows, taxa as columns
sample_mat <- t(taxa_mat)

# Align Metadata to Abundance Matrix ----

# Verify sample identifiers
stopifnot(
  !anyDuplicated(metadata$Sample_ID),
  all(metadata$Sample_ID %in% rownames(sample_mat))
)

# Retain biological samples listed in metadata
sample_mat <- sample_mat[
  metadata$Sample_ID,
  ,
  drop = FALSE
]

# Remove taxa absent from all retained samples
sample_mat <- sample_mat[
  ,
  colSums(sample_mat) > 0,
  drop = FALSE
]

# Align metadata
metadata2 <- metadata %>%
  arrange(match(Sample_ID, rownames(sample_mat)))

# Define group order
metadata2$Group <- factor(
  metadata2$Group,
  levels = c("Control", "MCT-Water", "MCT-Blumeria")
)

# Verify alignment and abundances
stopifnot(
  identical(metadata2$Sample_ID, rownames(sample_mat)),
  !anyNA(metadata2$Group),
  is.numeric(sample_mat),
  all(is.finite(sample_mat)),
  all(sample_mat >= 0),
  all(rowSums(sample_mat) > 0)
)

# Examine relative abundance totals
summary(rowSums(sample_mat))

# Define Group Colors ----
group_cols <- c(
  "Control"      = "#000000",
  "MCT-Water"    = "#E41A1C",
  "MCT-Blumeria" = "#984EA3"
)

# ==============================================================================
# 6. Alpha Diversity ----
# ==============================================================================

alpha_df <- data.frame(
  Sample_ID = rownames(sample_mat),
  shannon = diversity(sample_mat, index = "shannon"),
  simpson = diversity(sample_mat, index = "simpson")
) %>%
  left_join(metadata2, by = "Sample_ID")

# Shapiro-Wilk normality tests
shapiro_shannon <- alpha_df %>%
  group_by(Group) %>%
  shapiro_test(shannon)

shapiro_simpson <- alpha_df %>%
  group_by(Group) %>%
  shapiro_test(simpson)

# Homogeneity of variance
levene_shannon <- alpha_df %>%
  levene_test(shannon ~ Group)

# One-way ANOVA
shannon_anova <- alpha_df %>%
  anova_test(shannon ~ Group)

# Tukey-adjusted pairwise comparisons
shannon_tukey <- alpha_df %>%
  tukey_hsd(shannon ~ Group)

# Alternative nonparametric analyses
shannon_kruskal <- kruskal.test(
  shannon ~ Group,
  data = alpha_df
)

shannon_dunn <- alpha_df %>%
  dunn_test(
    shannon ~ Group,
    p.adjust.method = "holm"
  )

# Inspect statistical results
shapiro_shannon
levene_shannon
shannon_anova
shannon_tukey

# ==============================================================================
# Shannon Diversity Plot - Mean + Individual Animals ----
# ==============================================================================

# Automatically position brackets based on ITS2 Shannon values
shannon_range <- diff(range(alpha_df$shannon))
shannon_range <- max(shannon_range, 0.1)

shannon_max <- max(alpha_df$shannon)
shannon_min <- min(alpha_df$shannon)

shannon_tukey_plot <- shannon_tukey %>%
  mutate(
    label = paste0("p = ", sprintf("%.3f", p.adj)),
    y.position = case_when(
      group1 == "Control" &
        group2 == "MCT-Water" ~
        shannon_max + 0.12 * shannon_range,
      
      group1 == "MCT-Water" &
        group2 == "MCT-Blumeria" ~
        shannon_max + 0.24 * shannon_range,
      
      group1 == "Control" &
        group2 == "MCT-Blumeria" ~
        shannon_max + 0.36 * shannon_range
    )
  )

# Create Shannon diversity plot
p_shannon <- ggplot(
  alpha_df,
  aes(x = Group, y = shannon, color = Group)
) +
  
  # Individual animals
  geom_jitter(
    width = 0.12,
    height = 0,
    size = 3.5,
    alpha = 1
  ) +
  
  # Horizontal group mean
  stat_summary(
    fun = mean,
    fun.min = mean,
    fun.max = mean,
    geom = "errorbar",
    width = 0.30,
    linewidth = 1.2
  ) +
  
  # Tukey-adjusted p-value brackets
  stat_pvalue_manual(
    shannon_tukey_plot,
    label = "label",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    tip.length = 0.01,
    bracket.size = 0.6,
    size = 4.5,
    inherit.aes = FALSE
  ) +
  
  # Group colors
  scale_color_manual(values = group_cols) +
  
  # Italicize Blumeria in x-axis labels
  scale_x_discrete(
    labels = c(
      "Control" = "Control",
      "MCT-Water" = "MCT-Water",
      "MCT-Blumeria" = "MCT-*Blumeria*"
    )
  ) +
  
  # Adjust y-axis for statistical brackets
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.05))
  ) +
  coord_cartesian(
    ylim = c(
      shannon_min - 0.10 * shannon_range,
      shannon_max + 0.48 * shannon_range
    )
  ) +
  
  # Presentation formatting
  theme_classic(base_size = 15) +
  labs(
    x = NULL,
    y = "Shannon diversity"
  ) +
  theme(
    legend.position = "none",
    axis.text.x = ggtext::element_markdown(
      size = 13,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 12,
      color = "black"
    ),
    axis.title.y = element_text(
      size = 15,
      color = "black"
    ),
    plot.margin = margin(15, 15, 10, 10)
  )

p_shannon

# ==============================================================================
# Beta Diversity - Bray-Curtis ----
# ==============================================================================

# Calculate Bray-Curtis dissimilarity
bray <- vegdist(
  sample_mat,
  method = "bray"
)

# Global PERMANOVA
set.seed(44)

beta_perm <- adonis2(
  bray ~ Group,
  data = metadata2,
  permutations = 9999
)

beta_perm

# ==============================================================================
# Pairwise PERMANOVA ----
# ==============================================================================

groups <- levels(metadata2$Group)

group_pairs <- combn(
  groups,
  2,
  simplify = FALSE
)

pairwise_results <- list()

for (i in seq_along(group_pairs)) {
  
  pair <- group_pairs[[i]]
  
  # Subset metadata
  meta_sub <- metadata2 %>%
    filter(Group %in% pair) %>%
    droplevels()
  
  # Subset abundance matrix
  mat_sub <- sample_mat[
    meta_sub$Sample_ID,
    ,
    drop = FALSE
  ]
  
  # Bray-Curtis for the selected groups
  bray_sub <- vegdist(
    mat_sub,
    method = "bray"
  )
  
  # Pairwise PERMANOVA
  set.seed(44)
  
  perm <- adonis2(
    bray_sub ~ Group,
    data = meta_sub,
    permutations = 9999
  )
  
  # Store results
  pairwise_results[[i]] <- data.frame(
    Comparison = paste(pair[1], "vs", pair[2]),
    F_stat = perm$F[1],
    R2 = perm$R2[1],
    p_value = perm$`Pr(>F)`[1]
  )
}

# Combine and adjust p-values
beta_pairwise_df <- bind_rows(pairwise_results)

beta_pairwise_df$p_adj_bonferroni <- p.adjust(
  beta_pairwise_df$p_value,
  method = "bonferroni"
)

beta_pairwise_df

# ==============================================================================
# 10. Beta Dispersion ----
# ==============================================================================

bd <- betadisper(
  bray,
  metadata2$Group,
  type = "median",
  bias.adjust = TRUE
)

set.seed(44)

bd_perm <- permutest(
  bd,
  permutations = 9999
)

bd_perm

# Group dispersion summary
bd_summary <- data.frame(
  Group = metadata2$Group,
  Distance = bd$distances
) %>%
  group_by(Group) %>%
  summarise(
    mean_distance = mean(Distance),
    sd_distance = sd(Distance),
    .groups = "drop"
  )

bd_summary

# ==============================================================================
# 11. Treatment-Specific PERMDISP ----
# MCT-Water vs. MCT-Blumeria
# ==============================================================================

# Subset metadata
meta_mct <- metadata2 %>%
  filter(
    Group %in% c("MCT-Water", "MCT-Blumeria")
  ) %>%
  droplevels()

# Subset abundance matrix
mat_mct <- sample_mat[
  meta_mct$Sample_ID,
  ,
  drop = FALSE
]

# Calculate Bray-Curtis
bray_mct <- vegdist(
  mat_mct,
  method = "bray"
)

# Calculate treatment-specific dispersion
bd_mct <- betadisper(
  bray_mct,
  meta_mct$Group,
  type = "median",
  bias.adjust = TRUE
)

set.seed(44)

bd_mct_perm <- permutest(
  bd_mct,
  permutations = 9999
)

bd_mct_perm

# ==============================================================================
# 12. Principal Coordinates Analysis (PCoA) ----
# ==============================================================================

pcoa <- wcmdscale(
  bray,
  k = 2,
  eig = TRUE,
  add = "lingoes"
)

pcoa_df <- data.frame(
  Sample_ID = rownames(sample_mat),
  PC1 = pcoa$points[, 1],
  PC2 = pcoa$points[, 2]
) %>%
  left_join(metadata2, by = "Sample_ID")

# ==============================================================================
# 13. Bray-Curtis PCoA - Final Presentation Figure ----
# ==============================================================================

# Calculate group centroids in displayed PCoA space
centroids <- pcoa_df %>%
  group_by(Group) %>%
  summarise(
    centroid_PC1 = mean(PC1),
    centroid_PC2 = mean(PC2),
    .groups = "drop"
  )

# Add centroid coordinates to each sample
pcoa_plot_df <- pcoa_df %>%
  left_join(centroids, by = "Group")

# Treatment comparison PERMANOVA
mct_permanova <- beta_pairwise_df %>%
  filter(
    Comparison == "MCT-Water vs MCT-Blumeria"
  )

stopifnot(nrow(mct_permanova) == 1)

# Create statistics label
stats_label <- paste0(
  "MCT-Water vs. MCT-*Blumeria*<br>",
  "PERMANOVA: R² = ",
  sprintf("%.3f", mct_permanova$R2),
  ", p = ",
  sprintf("%.3f", mct_permanova$p_value),
  "<br>PERMDISP: p = ",
  sprintf(
    "%.3f",
    bd_mct_perm$tab$`Pr(>F)`[1]
  )
)

# Create PCoA plot
p_beta <- ggplot(
  pcoa_plot_df,
  aes(x = PC1, y = PC2, color = Group)
) +
  
  # Connect each rat to its group centroid
  geom_segment(
    aes(
      xend = centroid_PC1,
      yend = centroid_PC2
    ),
    alpha = 0.18,
    linewidth = 0.4,
    show.legend = FALSE
  ) +
  
  # Individual animals
  geom_point(
    size = 3.5,
    alpha = 0.95
  ) +
  
  # Group centroids
  geom_point(
    data = centroids,
    aes(
      x = centroid_PC1,
      y = centroid_PC2
    ),
    shape = 4,
    size = 6,
    stroke = 1.5,
    show.legend = FALSE
  ) +
  
  # Statistical results centered at top of plot
  ggtext::geom_richtext(
    data = data.frame(
      x = mean(range(pcoa_df$PC1)),
      y = 0.35,
      label = stats_label
    ),
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    hjust = 0.5,
    vjust = 1,
    size = 4,
    fill = NA,
    label.color = NA
  ) +
  
  # Group colors and italicized legend label
  scale_color_manual(
    values = group_cols,
    breaks = c(
      "Control",
      "MCT-Water",
      "MCT-Blumeria"
    ),
    labels = c(
      "Control",
      "MCT-Water",
      "MCT-*Blumeria*"
    )
  ) +
  
  # Equal axis scaling
  coord_fixed() +
  
  # Axis labels
  labs(
    x = paste0(
      "PCoA1 (",
      round(
        100 * pcoa$eig[1] / sum(pcoa$eig),
        1
      ),
      "%)"
    ),
    y = paste0(
      "PCoA2 (",
      round(
        100 * pcoa$eig[2] / sum(pcoa$eig),
        1
      ),
      "%)"
    ),
    color = NULL,
    caption = paste(
      "Points = individual rats | X = group centroids |",
      "Lines = 2D centroid connections"
    )
  ) +
  
  # Presentation formatting
  theme_classic(base_size = 15) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.82, 0.15),
    legend.justification = c(0.5, 0.5),
    legend.background = element_rect(
      fill = "white",
      color = NA
    ),
    legend.key = element_rect(
      fill = "white",
      color = NA
    ),
    legend.title = element_blank(),
    legend.text = ggtext::element_markdown(
      size = 12
    ),
    axis.text = element_text(
      size = 12,
      color = "black"
    ),
    axis.title = element_text(
      size = 15,
      color = "black"
    ),
    plot.caption = element_text(
      size = 9,
      color = "grey35",
      hjust = 0.5,
      margin = margin(t = 10)
    ),
    plot.margin = margin(15, 20, 10, 10)
  )

p_beta

# ==============================================================================
# 14. Save Figures and Results ----
# ==============================================================================

# Shannon diversity figure
ggsave(
  "04-results/microbiome/shannon_mean_blumeria_ITS2.png",
  plot = p_shannon,
  width = 7,
  height = 6,
  dpi = 300,
  bg = "white"
)

# Beta diversity figure
ggsave(
  "04-results/microbiome/beta_pcoa_blumeria_ITS2.png",
  plot = p_beta,
  width = 7,
  height = 5.5,
  dpi = 300,
  bg = "white"
)
