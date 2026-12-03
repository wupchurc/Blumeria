# ==============================================================================
# Script:  04_visualization_and_abundance.R
# Purpose: Standardize cell-type metadata, generate publication-ready UMAPs
#          and stacked bar plots of relative abundances across experimental
#          conditions. Export sample- and condition-level relative abundances
#          and supplementary nuclei count tables. Save the finalized Seurat
#          object for downstream analyses.
# Input:   03-analysis/snRNA-seq/seu_annotated.rds
#          05-code/snRNA-seq/utils/celltype_config.R
# Output:  03-analysis/snRNA-seq/seu_final.rds
#          04-results/snRNA-seq/umap_combined.png
#          04-results/snRNA-seq/umap_rel_abundance.png
#          04-results/snRNA-seq/relative_abundance_per_sample.csv
#          04-results/snRNA-seq/relative_abundance_stats.csv
#          04-results/snRNA-seq/nuclei_counts_per_celltype.csv
# ==============================================================================

# 1. Load Required Libraries ----
library(Seurat)
library(dplyr)
library(ggplot2)
library(tidyr)
library(patchwork)
library(ggtext)

# Set R's global seed
set.seed(42)

# 2. Load Cell-Type Configuration ----
source("05-code/snRNA-seq/utils/celltype_config.R")

# 3. Load Annotated Seurat Object ----
message("Loading annotated Seurat object...")

seu_clean <- readRDS("03-analysis/snRNA-seq/seu_annotated.rds")

DefaultAssay(seu_clean) <- "RNA"

# Standardize experimental condition ordering
seu_clean$condition <- factor(
  seu_clean$condition,
  levels = c("Control", "MCT-Water", "MCT-Blumeria")
)

stopifnot(!anyNA(seu_clean$condition))

# 4. Standardize Cell-Type Metadata ----

# Reverse standard order for consistent stacking in ggplot
plot_order <- rev(celltype_order)

# Assign standardized cell-type metadata
seu_clean$cell_type <- factor(
  as.character(seu_clean$manual_annotation),
  levels = plot_order
)

stopifnot(!anyNA(seu_clean$cell_type))

# Set active cell-type identities
Idents(seu_clean) <- seu_clean$cell_type

# Assign cell-type abbreviations
seu_clean$cell_type_abbr <- unname(
  cell_abbr[as.character(seu_clean$cell_type)]
)

stopifnot(!anyNA(seu_clean$cell_type_abbr))

# Verify cell-type assignments
print(table(seu_clean$cell_type))

# 5. Define Mini-Axes and Themes for UMAPs ----
origin_x <- -15
origin_y <- -15
len      <- 5   

mini_axes <- data.frame(
  x    = c(origin_x, origin_x),
  y    = c(origin_y, origin_y),
  xend = c(origin_x + len, origin_x),
  yend = c(origin_y, origin_y + len)
)

# Common theme to apply to both UMAPs to keep code DRY
theme_umap <- theme(
  axis.line   = element_blank(),
  axis.ticks  = element_blank(),
  axis.text   = element_blank(),
  axis.title  = element_blank(),
  plot.margin = margin(t = 5, r = 5, b = -25, l = 30)
)

# 6. Create Combined UMAP (Full Names) ----
p_umap_combined <- DimPlot(
  seu_clean,
  reduction  = "umap.rpca",
  label      = TRUE,
  label.size = 5,
  cols       = cell_cols          
) +
  NoGrid() + NoLegend() + coord_cartesian(clip = "off") + theme_umap +
  geom_segment(
    data = mini_axes, aes(x = x, y = y, xend = xend, yend = yend),
    inherit.aes = FALSE, arrow = arrow(type = "closed", length = unit(3, "pt")), linewidth = 0.4
  ) +
  annotate("text", x = origin_x + len, y = origin_y, label = "UMAP1", vjust = 1.5, size = 3) +
  annotate("text", x = origin_x - 0.35, y = origin_y + len, label = "UMAP2", hjust = 0.5, angle = 90, size = 3)

# 7. Create Split UMAP (Abbreviations & Clean Labels) ----

# Extract UMAP coordinates
umap_coords <- as.data.frame(
  Embeddings(seu_clean, reduction = "umap.rpca")
)

colnames(umap_coords) <- c("UMAP1", "UMAP2")

# Verify alignment of nucleus barcodes
stopifnot(identical(
  rownames(seu_clean@meta.data),
  rownames(umap_coords)
))

# Combine metadata and UMAP coordinates
meta_df <- cbind(seu_clean@meta.data, umap_coords)

# Calculate label positions per condition, dropping groups with 0 cells
label_df <- meta_df %>%
  group_by(condition, cell_type_abbr) %>%
  summarize(
    n_cells = n(),
    UMAP1   = median(UMAP1),
    UMAP2   = median(UMAP2),
    .groups = "drop"
  ) %>%
  filter(n_cells > 0) # Safely drops groups with 0 cells

# Define clean display labels using markdown tags
condition_labels <- c(
  "Control"      = "Control",
  "MCT-Water"    = "MCT-Water",
  "MCT-Blumeria" = "MCT-*Blumeria*" # Or "MCT-*Blumeria*"
)

p_umap_split <- DimPlot(
  seu_clean,
  reduction  = "umap.rpca",
  split.by   = "condition",
  group.by   = "cell_type_abbr", 
  label      = FALSE,            # Turn off default Seurat labeling to prevent ghost labels
  cols       = cell_cols_abbr    
) +
  ggtitle(NULL) +                # Remove the "cell_type_abbr" global title
  geom_text(                     # Apply manual labels perfectly centered
    data = label_df, 
    aes(x = UMAP1, y = UMAP2, label = cell_type_abbr), 
    size = 5
  ) +
  facet_wrap(
    ~ condition, 
    nrow = 1, 
    labeller = as_labeller(condition_labels)
  ) +
  theme(strip.text = element_markdown(face = "bold", size = 14))+
  NoGrid() + 
  NoLegend() + 
  coord_cartesian(clip = "off") + 
  theme_umap +
  geom_segment(
    data = mini_axes, aes(x = x, y = y, xend = xend, yend = yend),
    inherit.aes = FALSE, arrow = arrow(type = "closed", length = unit(3, "pt")), linewidth = 0.4
  ) +
  annotate("text", x = origin_x + len, y = origin_y, label = "UMAP1", vjust = 1.5, size = 3) +
  annotate("text", x = origin_x - 0.35, y = origin_y + len, label = "UMAP2", hjust = 0.5, angle = 90, size = 3)

# 8. Calculate Sample-Level Proportions and Condition-Level Statistics ----

# Extract sample metadata
sample_meta <- seu_clean@meta.data %>%
  select(sample, condition) %>%
  distinct()

# Verify that each sample belongs to one experimental condition
stopifnot(!anyDuplicated(sample_meta$sample))
stopifnot(!anyNA(sample_meta$sample))

# Calculate relative abundance within each biological replicate
df_sample_props <- seu_clean@meta.data %>%
  count(sample, cell_type) %>%
  complete(sample, cell_type, fill = list(n = 0)) %>%
  group_by(sample) %>%
  mutate(
    total_cells = sum(n),
    proportion = n / total_cells,
    percentage = proportion * 100
  ) %>%
  ungroup() %>%
  left_join(sample_meta, by = "sample")

# Verify that relative abundances sum to 1 within each sample
sample_totals <- df_sample_props %>%
  group_by(sample) %>%
  summarize(
    total_prop = sum(proportion),
    .groups = "drop"
  )

stopifnot(all(abs(sample_totals$total_prop - 1) < 1e-8))

#Summarize relative abundances across biological replicates
df_condition_stats <- df_sample_props %>%
  group_by(condition, cell_type) %>%
  summarize(
    mean_prop = mean(proportion),
    sd_prop   = sd(proportion),
    mean_pct  = mean(percentage),
    sd_pct    = sd(percentage),
    .groups   = "drop"
  )

# Export sample-level relative abundances
write.csv(
  df_sample_props,
  file = "04-results/snRNA-seq/relative_abundance_per_sample.csv",
  row.names = FALSE
)

# Export condition-level summary statistics
write.csv(
  df_condition_stats,
  file = "04-results/snRNA-seq/relative_abundance_stats.csv",
  row.names = FALSE
)

# 9. Format Data for Bar Plot ----
df_bar_data <- df_condition_stats %>%
  # Rename columns to seamlessly fit your existing ggplot code
  dplyr::rename(
    Condition  = condition, 
    CellType   = cell_type, 
    Proportion = mean_prop, 
    Percentage = mean_pct
  ) %>%
  group_by(Condition) %>%
  # Normalize mean proportions so the stacked bars reach exactly 100% 
  # (averaging replicates can sometimes equal 0.999 or 1.001)
  mutate(Proportion = Proportion / sum(Proportion)) %>% 
  arrange(Condition, desc(CellType)) %>% 
  mutate(
    Percentage = round(Proportion * 100, 1),
    Label = paste0(cell_abbr[as.character(CellType)], "=", Percentage, "%")
  ) %>%
  ungroup()

df_labels <- df_bar_data %>% 
  group_by(Condition) %>%
  mutate(type_order = match(as.character(CellType), celltype_order)) %>%
  arrange(Condition, type_order) %>%
  mutate(
    idx     = row_number(),
    col_num = ((idx - 1) %% 4) + 1,
    row_num = ((idx - 1) %/% 4) + 1,
    
    # 4 Column Starting Points (evenly spaced at 0%, 25%, 50%, and 75% width)
    grid_col_point = case_when(
      col_num == 1 ~ 0.01,
      col_num == 2 ~ 0.26,
      col_num == 3 ~ 0.51,
      col_num == 4 ~ 0.76
    ),
    grid_col_text = grid_col_point + 0.032,
    
    # 4 Fixed Row Heights below the bar
    grid_row = case_when(
      row_num == 1 ~ 0.60,
      row_num == 2 ~ 0.42,
      row_num == 3 ~ 0.24,
      row_num == 4 ~ 0.06
    )
  ) %>%
  ungroup()

# 10. Create Bar Plot ----
p_bar <- ggplot(df_bar_data, aes(x = 1, y = Proportion, fill = CellType)) +
  geom_col(position = "stack", color = "black", width = 0.35) + 
  
  # Colored dots at exact grid coordinates
  geom_point(
    data = df_labels, 
    aes(x = grid_row, y = grid_col_point, color = CellType), 
    size = 2.5,
    inherit.aes = FALSE
  ) +
  
  # Text labels at exact grid coordinates
  geom_text(
    data = df_labels, 
    aes(x = grid_row, y = grid_col_text, label = Label), 
    hjust = 0, 
    vjust = 0.5,
    size = 3.8,
    inherit.aes = FALSE
  ) +
  
  # Coordinate flip with expanded xlim to fit the X-row grid cleanly
  coord_flip(xlim = c(-0.12, 1.25), ylim = c(0, 1), clip = "off") + 
  facet_wrap(~ Condition, nrow = 1) +
  scale_fill_manual(values = cell_cols, guide = "none") +
  scale_color_manual(values = cell_cols, guide = "none") +
  labs(title = "Relative Abundance (%)", x = NULL, y = NULL) +
  theme_minimal() +
  theme(
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 13),
    strip.background = element_blank(),
    strip.text       = element_blank(),
    panel.background = element_blank(),
    plot.background  = element_blank(),
    panel.grid       = element_blank(),
    axis.text.x      = element_blank(),
    axis.ticks.x     = element_blank(),
    axis.text.y      = element_blank(),
    axis.ticks.y     = element_blank(),
    plot.margin      = margin(t = 5, r = 10, b = 10, l = 10)
  )

# 11. Combine Figures and Export Outputs ----

p_final <- p_umap_split / p_bar +
  plot_layout(heights = c(5, 1))

print(p_final)

# Save condition-specific UMAPs and relative abundance plots
ggsave(
  filename = "04-results/snRNA-seq/umap_rel_abundance.png",
  plot     = p_final,
  width    = 24,
  height   = 10,
  units    = "in",
  dpi      = 300
)

# Save combined UMAP
ggsave(
  filename = "04-results/snRNA-seq/umap_combined.png",
  plot     = p_umap_combined,
  width    = 8,
  height   = 8.33,
  units    = "in",
  dpi      = 300
)

# 12. Supplementary Nuclei Summary Table ----
sample_order <- c(
  "Control11", "Control12", "Control14", "Control15",
  "Water1", "Water5", "Water6", "Water9",
  "Blumeria1", "Blumeria3", "Blumeria4", "Blumeria7"
)

# Verify that all expected biological replicates are present
stopifnot(setequal(
  unique(seu_clean$sample),
  sample_order
))

# 1. Summarize and force column order
celltype_sample_summary <- seu_clean@meta.data %>%
  group_by(cell_type, sample) %>%
  summarize(n_nuclei = n(), .groups = "drop") %>%
  pivot_wider(names_from = sample, values_from = n_nuclei, values_fill = 0) %>%
  select(cell_type, all_of(sample_order)) # Ensures correct left-to-right sample ordering

celltype_totals <- seu_clean@meta.data %>%
  group_by(cell_type) %>%
  summarize(
    Total_Nuclei = n(),
    Percent_of_Total = round((n() / nrow(seu_clean@meta.data)) * 100, 2),
    .groups = "drop"
  )

master_table <- left_join(celltype_totals, celltype_sample_summary, by = "cell_type") %>%
  mutate(cell_type = as.character(cell_type))

# 2. Build total summary row
sample_cols <- setdiff(colnames(master_table), c("cell_type", "Total_Nuclei", "Percent_of_Total"))

total_row <- data.frame(
  cell_type = "Total",
  Total_Nuclei = sum(master_table$Total_Nuclei),
  Percent_of_Total = round(sum(master_table$Percent_of_Total), 2)
)

for (col in sample_cols) {
  total_row[[col]] <- sum(master_table[[col]])
}

# 3. Combine and export cleanly ordered table
master_table_final <- bind_rows(master_table, total_row)

# Export supplementary nuclei count table
write.csv(
  master_table_final,
  file = "04-results/snRNA-seq/nuclei_counts_per_celltype.csv",
  row.names = FALSE
)

# 13. Save Finalized Seurat Object ----

# Retain the finalized Seurat object as a common input for downstream
# differential expression and ongoing cell-type subclustering analyses.
# TODO: Consolidate cell-type metadata into the annotation step once
# subclustering analyses are complete.

message("Saving finalized Seurat object...")

saveRDS(
  seu_clean,
  file = "03-analysis/snRNA-seq/seu_final.rds"
)

message("Done.")