library(vegan)
library(readr)
library(dplyr)
library(ggplot2)
library(tibble)
library(ggpubr)
library(rstatix)

# -----------------------------
# Read input data
# -----------------------------
df <- read_tsv(
  "02-processed/microbiome/metagenomics_merged_abundance_table_genus.txt"
)

metadata <- read_csv(
  "00-metadata/microbiome/Blumeria_Metagenomics_Metadata.csv"
)

# -----------------------------
# Build genus abundance matrix
# -----------------------------
genus_mat <- df %>%
  column_to_rownames("clade_name") %>%
  as.matrix() %>%
  t()

# -----------------------------
# Align metadata to abundance matrix
# -----------------------------
# metadata2 <- metadata %>%
#   filter(Sample_ID %in% rownames(genus_mat)) %>%
#   arrange(match(Sample_ID, rownames(genus_mat)))
# 
# stopifnot(all(metadata2$Sample_ID == rownames(genus_mat)))
# 
# metadata2$Group <- factor(metadata2$Group, levels = c("Control", "MCT-Water", "MCT-Blumeria"))

# -----------------------------
# Align metadata to abundance matrix
# -----------------------------

# Verify sample identifiers
stopifnot(
  !anyDuplicated(metadata$Sample_ID),
  all(metadata$Sample_ID %in% rownames(genus_mat))
)

# Subset and order abundance matrix
genus_mat <- genus_mat[
  metadata$Sample_ID,
  ,
  drop = FALSE
]

# Remove genera absent from all samples
genus_mat <- genus_mat[
  ,
  colSums(genus_mat) > 0,
  drop = FALSE
]

# Align metadata
metadata2 <- metadata %>%
  arrange(match(Sample_ID, rownames(genus_mat)))

# Define group order
metadata2$Group <- factor(
  metadata2$Group,
  levels = c("Control", "MCT-Water", "MCT-Blumeria")
)

# Verify sample alignment
stopifnot(
  identical(metadata2$Sample_ID, rownames(genus_mat)),
  !anyNA(metadata2$Group),
  is.numeric(genus_mat),
  all(is.finite(genus_mat)),
  all(genus_mat >= 0),
  all(rowSums(genus_mat) > 0)
)

# Verify relative abundance totals
summary(rowSums(genus_mat))


# -----------------------------
# Filter GGB genera
# -----------------------------
# 
# # Preserve the complete genus-level matrix
# genus_mat_all <- genus_mat
# 
# # Remove GGB-labeled genera
# genus_mat <- genus_mat[
#   ,
#   !grepl("^GGB[0-9]+$", colnames(genus_mat)),
#   drop = FALSE
# ]
# 
# # Remove any genera with zero abundance across all samples
# genus_mat <- genus_mat[
#   ,
#   colSums(genus_mat) > 0,
#   drop = FALSE
# ]
# 
# # Check percentage of original abundance retained
# retained_abundance <- rowSums(genus_mat)
# 
# data.frame(
#   Sample_ID = rownames(genus_mat),
#   Group = metadata2$Group,
#   Retained_Percent = retained_abundance
# )
# 
# # Ensure each sample contains some named genera
# stopifnot(all(retained_abundance > 0))
# 
# # Renormalize to 100% within each sample
# genus_mat <- sweep(
#   genus_mat,
#   1,
#   retained_abundance,
#   FUN = "/"
# ) * 100
# 
# # Verify totals
# summary(rowSums(genus_mat))
# 

# -----------------------------
# Alpha diversity
# -----------------------------
alpha_df <- data.frame(
  Sample_ID = rownames(genus_mat),
  shannon = diversity(genus_mat, index = "shannon"),
  simpson = diversity(genus_mat, index = "simpson")
) %>%
  left_join(metadata2, by = "Sample_ID")

# 1. Test for normality (Shapiro-Wilk)
# If p > 0.05, the data is normally distributed. 
# If p < 0.05, you should use non-parametric tests (Kruskal-Wallis).
shapiro_shannon <- alpha_df %>% group_by(Group) %>% shapiro_test(shannon)
shapiro_simpson <- alpha_df %>% group_by(Group) %>% shapiro_test(simpson)

# =============================================================
# SHANNON INDEX 
# =============================================================
# Optional: Check homogeneity of variance across groups
levene_shannon <- alpha_df %>% levene_test(shannon ~ Group)

# Global test: One-way ANOVA
shannon_anova <- alpha_df %>% anova_test(shannon ~ Group)

# Post-hoc pairwise test: Tukey's HSD (automatically adjusts p-values)
shannon_tukey <- alpha_df %>% tukey_hsd(shannon ~ Group)

# Global 3-group comparison (Kruskal-Wallis)
# Tests if at least one group is significantly different from the others
shannon_kruskal <- kruskal.test(shannon ~ Group, data = alpha_df)
simpson_kruskal <- kruskal.test(simpson ~ Group, data = alpha_df)

# Pairwise Post-hoc comparisons (Dunn's test)
# Tests exactly which groups differ from one another
shannon_dunn <- alpha_df %>% dunn_test(shannon ~ Group, p.adjust.method = "holm")

# plot_alpha <- function(df, yvar, ylab) {
#   ggplot(df, aes(x = Group, y = .data[[yvar]], fill = Group)) +
#     geom_boxplot(outlier.shape = NA, alpha = 0.7) +
#     geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
#     theme_classic() +
#     labs(x = "Group", y = ylab) +
#     theme(legend.position = "none")
# }
# 
# p_shannon <- plot_alpha(alpha_df, "shannon", "Shannon diversity")

# =============================================================
# Shannon Diversity Plot - Mean + Individual Animals
# =============================================================

# Define group colors
group_cols <- c(
  "Control"      = "#000000",
  "MCT-Water"    = "#E41A1C",
  "MCT-Blumeria" = "#984EA3"
)

# Prepare Tukey-adjusted p-value annotations
# Manually stack the brackets above the data
shannon_tukey_plot <- shannon_tukey %>%
  mutate(
    label = paste0("p = ", sprintf("%.3f", p.adj)),
    y.position = case_when(
      group1 == "Control" & group2 == "MCT-Water" ~ 3.95,
      group1 == "MCT-Water" & group2 == "MCT-Blumeria" ~ 4.10,
      group1 == "Control" & group2 == "MCT-Blumeria" ~ 4.25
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
  
  # Horizontal line representing group mean
  stat_summary(
    fun = mean,
    fun.min = mean,
    fun.max = mean,
    geom = "errorbar",
    width = 0.30,  # Previously 0.4
    linewidth = 1.2
  ) +
  
  # Tukey-adjusted pairwise p-values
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
  
  # Adjust y-axis to accommodate brackets
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.05))
  ) +
  # # coord_cartesian(
  #   ylim = c(min(alpha_df$shannon) - 0.1, 4.55)
    coord_cartesian(
      ylim = c(2.3, 4.4)
    ) +
  # Formatting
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

# Display plot
p_shannon

# Save figure
ggsave(
  "04-results/microbiome/shannon_diversity_blumeria_metagenomics.png",
  plot = p_shannon,
  width = 7,
  height = 6,
  dpi = 300,
  bg = "white"
)

# -----------------------------
# Beta diversity
# -----------------------------

# Calculate Bray-Curtis dissimilarity
bray <- vegdist(genus_mat, method = "bray")

# Global PERMANOVA
set.seed(42)
beta_perm <- adonis2(
  bray ~ Group,
  data = metadata2,
  permutations = 999
)

beta_perm

# Pairwise PERMANOVA
groups <- levels(metadata2$Group)
group_pairs <- combn(groups, 2, simplify = FALSE)
pairwise_results <- list()

for (i in seq_along(group_pairs)) {
  pair <- group_pairs[[i]]
  
  meta_sub <- metadata2 %>%
    filter(Group %in% pair) %>%
    droplevels()
  
  mat_sub <- genus_mat[
    meta_sub$Sample_ID,
    ,
    drop = FALSE
  ]
  
  bray_sub <- vegdist(mat_sub, method = "bray")
  
  set.seed(42)
  perm <- adonis2(
    bray_sub ~ Group,
    data = meta_sub,
    permutations = 999
  )
  
  pairwise_results[[i]] <- data.frame(
    Comparison = paste(pair[1], "vs", pair[2]),
    F_stat = perm$F[1],
    R2 = perm$R2[1],
    p_value = perm$`Pr(>F)`[1]
  )
}

beta_pairwise_df <- bind_rows(pairwise_results)

beta_pairwise_df$p_adj_bonferroni <- p.adjust(
  beta_pairwise_df$p_value,
  method = "bonferroni"
)

beta_pairwise_df

# -----------------------------
# Beta dispersion
# -----------------------------

bd <- betadisper(
  bray,
  metadata2$Group,
  type = "median",
  bias.adjust = TRUE
)

set.seed(42)
bd_perm <- permutest(bd, permutations = 999)

bd_perm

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

# -------------------------------------------------------------
# Pairwise PERMDISP: MCT-Water vs. MCT-Blumeria
# -------------------------------------------------------------

meta_mct <- metadata2 %>%
  filter(Group %in% c("MCT-Water", "MCT-Blumeria")) %>%
  droplevels()

mat_mct <- genus_mat[
  meta_mct$Sample_ID,
  ,
  drop = FALSE
]

bray_mct <- vegdist(mat_mct, method = "bray")

bd_mct <- betadisper(
  bray_mct,
  meta_mct$Group,
  type = "median",
  bias.adjust = TRUE
)

set.seed(42)

bd_mct_perm <- permutest(
  bd_mct,
  permutations = 9999
)

bd_mct_perm

# -----------------------------
# PCoA
# -----------------------------

pcoa <- wcmdscale(
  bray,
  k = 2,
  eig = TRUE,
  add = "lingoes"
)

pcoa_df <- data.frame(
  Sample_ID = rownames(genus_mat),
  PC1 = pcoa$points[, 1],
  PC2 = pcoa$points[, 2]
) %>%
  left_join(metadata2, by = "Sample_ID")

# p_beta <- ggplot(
#   pcoa_df,
#   aes(x = PC1, y = PC2, color = Group, fill = Group)
# ) +
#   geom_point(size = 3, alpha = 0.85) +
#   stat_ellipse(
#     type = "norm",
#     level = 0.95,
#     geom = "polygon",
#     alpha = 0.15,
#     color = NA,
#     show.legend = FALSE
#   ) +
#   coord_fixed() +
#   theme_classic() +
#   labs(
#     x = paste0(
#       "PCoA1 (",
#       round(100 * pcoa$eig[1] / sum(pcoa$eig), 1),
#       "%)"
#     ),
#     y = paste0(
#       "PCoA2 (",
#       round(100 * pcoa$eig[2] / sum(pcoa$eig), 1),
#       "%)"
#     ),
#     color = "Group",
#     fill = "Group"
#   )

# p_beta


# =============================================================
# Bray-Curtis PCoA - Final Presentation Figure
# =============================================================

# -----------------------------
# Define group colors
# -----------------------------
group_cols <- c(
  "Control"      = "#000000",
  "MCT-Water"    = "#E41A1C",
  "MCT-Blumeria" = "#984EA3"
)

# -----------------------------
# Calculate group centroids
# -----------------------------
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

# -----------------------------
# Statistical annotations
# -----------------------------
# stats_label <- paste0(
#   "PERMANOVA: R² = 0.166, p = 0.030\n",
#   "PERMDISP: p = 0.001"
# )
# stats_label <- paste0(
#   "PERMANOVA: R² = ",
#   sprintf("%.3f", beta_perm$R2[1]),
#   ", p = ",
#   sprintf("%.3f", beta_perm$`Pr(>F)`[1]),
#   "\nPERMDISP: p = ",
#   sprintf("%.3f", bd_perm$tab$`Pr(>F)`[1])
# )

# -------------------------------------------------------------
# Treatment comparison statistics
# -------------------------------------------------------------

mct_permanova <- beta_pairwise_df %>%
  filter(Comparison == "MCT-Water vs MCT-Blumeria")

stats_label <- paste0(
  "MCT-Water vs. MCT-*Blumeria*<br>",
  "PERMANOVA: R² = ",
  sprintf("%.3f", mct_permanova$R2),
  ", p = ",
  sprintf("%.3f", mct_permanova$p_value),
  "<br>PERMDISP: p = ",
  sprintf("%.3f", bd_mct_perm$tab$`Pr(>F)`[1])
)

# -----------------------------
# Create PCoA plot
# -----------------------------
p_beta <- ggplot(
  pcoa_plot_df,
  aes(x = PC1, y = PC2, color = Group)
) +
  
  # Lines connecting rats to group centroids
  geom_segment(
    aes(
      xend = centroid_PC1,
      yend = centroid_PC2
    ),
    alpha = 0.18,
    linewidth = 0.4,
    show.legend = FALSE
  ) +
  
  # Individual rats
  geom_point(
    size = 3.5,
    alpha = 0.95
  ) +
  
  # Group centroids (X markers)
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
  
  # Group colors
  scale_color_manual(
    values = group_cols,
    breaks = c("Control", "MCT-Water", "MCT-Blumeria"),
    labels = c("Control","MCT-Water","MCT-*Blumeria*")
    ) +
  
  # Equal scaling of PCoA axes
  coord_fixed() +
  
  # Labels
  labs(
    x = paste0(
      "PCoA1 (",
      round(100 * pcoa$eig[1] / sum(pcoa$eig), 1),
      "%)"
    ),
    y = paste0(
      "PCoA2 (",
      round(100 * pcoa$eig[2] / sum(pcoa$eig), 1),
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
    # legend.text = element_text(size = 12),
    legend.text = ggtext::element_markdown(size = 12),
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 15, color = "black"),
    plot.caption = element_text(
      size = 9,
      color = "grey35",
      hjust = 0.5,
      margin = margin(t = 10)
    ),
    plot.margin = margin(15, 20, 10, 10)
  )
# -----------------------------
# Display plot
# -----------------------------
p_beta

# -----------------------------
# Save figure
# -----------------------------
ggsave(
  "04-results/microbiome/beta_pcoa_blumeria_metagenomics.png",
  plot = p_beta,
  width = 7,
  height = 5.5,
  dpi = 300,
  bg = "white"
)


