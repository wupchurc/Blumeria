# ==============================================================================
# Script:  07_cellchat.R
# Purpose: Infer and visualize cell-cell communication networks in RV snRNA-seq
#          data using CellChat and rat-to-mouse ortholog mapping.
# Input:   03-analysis/snRNA-seq/seu_final.rds
# Output:  03-analysis/snRNA-seq/cellchat/
#          04-results/snRNA-seq/cellchat/
# ==============================================================================
# 1. Load Libraries and Configuration ----

library(Seurat)
library(CellChat)
library(orthogene)
library(tidyverse)

source("05-code/snRNA-seq/utils/celltype_config.R")

# File paths
input_file <- "03-analysis/snRNA-seq/seu_final.rds"
out_dir <- "03-analysis/snRNA-seq/cellchat"
fig_dir <- "04-results/snRNA-seq/cellchat"
log_dir <- "scratch/snRNA-seq"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

sink(
  file.path(log_dir, "cellchat-output.txt"),
  split = TRUE
)

# Analysis parameters
condition_use <- "MCT-Water"
max_cells_per_sample_type <- 250
min_cells <- 10
rerun_ortholog_mapping <- FALSE

signaling_categories <- c(
  "Secreted Signaling",
  "ECM-Receptor"
)

set.seed(42)

# 2. Load Annotated Seurat Object ----

seu_obj <- readRDS(input_file)
DefaultAssay(seu_obj) <- "RNA"

rat_genes <- rownames(seu_obj[["RNA"]])

stopifnot(
  all(c("cell_type", "condition", "sample") %in%
        colnames(seu_obj@meta.data)),
  "data" %in% Layers(seu_obj[["RNA"]]),
  all(as.character(seu_obj$cell_type) %in% celltype_order)
)

print(seu_obj)

# 3. Prepare CellChat Database ----

CellChatDB.use <- subsetDB(
  CellChatDB.mouse,
  search = signaling_categories,
  key = "annotation"
)

signaling_genes <- unique(
  CellChat::extractGene(CellChatDB.use)
)

print(table(CellChatDB.use$interaction$annotation))

# 4. Rat-to-Mouse Ortholog Mapping ----

mapping_file <- file.path(
  out_dir, "rat_mouse_orthogene_mapping.csv"
)

if (rerun_ortholog_mapping || !file.exists(mapping_file)) {

# Convert rat genes to mouse orthologs and exclude ambiguous mappings
  ortholog_map <- orthogene::convert_orthologs(
    gene_df = data.frame(gene = rat_genes),
    gene_input = "gene",
    gene_output = "columns",
    input_species = "rat",
    output_species = "mouse",
    method = "gprofiler",
    drop_nonorths = TRUE,
    non121_strategy = "drop_both_species",
    mthreshold = Inf
  ) %>%
    as_tibble() %>%
    select(
      rat_symbol = input_gene,
      mouse_symbol = ortholog_gene
    )

  write_csv(ortholog_map, mapping_file)

} else {
  
  message("Loading saved rat-to-mouse ortholog mapping...")
  
  ortholog_map <- read_csv(
    mapping_file,
    show_col_types = FALSE
  )
}
  
# Validate mapping
stopifnot(
  nrow(ortholog_map) > 0,
  !anyNA(ortholog_map),
  !anyDuplicated(ortholog_map$rat_symbol),
  !anyDuplicated(ortholog_map$mouse_symbol),
  all(ortholog_map$rat_symbol %in% rat_genes)
)

# Retain CellChat signaling genes
signaling_map <- ortholog_map %>%
  filter(mouse_symbol %in% signaling_genes)

# Summarize mapping and database coverage
mapping_summary <- tibble(
  total_genes = length(rat_genes),
  mapped_genes = nrow(ortholog_map),
  percent_mapped = 100 * nrow(ortholog_map) /
    length(rat_genes),
  total_signaling_genes = length(signaling_genes),
  mapped_signaling_genes = nrow(signaling_map),
  percent_coverage = 100 * nrow(signaling_map) /
    length(signaling_genes)
)

print(mapping_summary, width = Inf)

write_csv(
  mapping_summary,
  file.path(out_dir, "orthogene_mapping_summary.csv")
)

# 5. Prepare CellChat Input ----

# Select metadata for the experimental condition
meta <- seu_obj@meta.data %>%
  select(cell_type, condition, sample) %>%
  filter(condition == condition_use)

stopifnot(nrow(meta) > 0, !anyNA(meta))

# Downsample within each animal and cell type
set.seed(42)

cell_groups <- split(
  rownames(meta),
  interaction(meta$sample, meta$cell_type, drop = TRUE)
)

cells_use <- unlist(
  lapply(cell_groups, function(cells) {
    sample(
      cells,
      size = min(length(cells), max_cells_per_sample_type)
    )
  }),
  use.names = FALSE
)

# Extract normalized RNA expression
data.input <- LayerData(
  seu_obj[["RNA"]],
  layer = "data"
)[signaling_map$rat_symbol, cells_use, drop = FALSE]

# Convert rat gene names to mouse orthologs
rownames(data.input) <- signaling_map$mouse_symbol

# Align metadata with expression matrix
meta <- meta[colnames(data.input), , drop = FALSE]

# Apply standardized cell-type ordering
meta$cell_type <- factor(
  meta$cell_type,
  levels = celltype_order
)

meta$cell_type <- droplevels(meta$cell_type)

# Preserve biological replicate information
meta$samples <- factor(meta$sample)

# Validate CellChat input
stopifnot(
  identical(colnames(data.input), rownames(meta)),
  !anyNA(meta$cell_type),
  !anyDuplicated(rownames(data.input)),
  nrow(data.input) > 0,
  min(data.input) >= 0
)

print(dim(data.input))
print(table(meta$cell_type, meta$samples))


# 6. Run CellChat Inference ----

future::plan(future::sequential)

# Initialize CellChat object
cellchat <- createCellChat(
  object = data.input,
  meta = meta,
  group.by = "cell_type"
)

cellchat@DB <- CellChatDB.use

# Identify signaling genes and ligand-receptor interactions
cellchat <- subsetData(cellchat)

cellchat <- identifyOverExpressedGenes(
  cellchat,
  do.fast = requireNamespace("presto", quietly = TRUE)
)

cellchat <- identifyOverExpressedInteractions(cellchat)

# Infer communication probabilities
cellchat <- computeCommunProb(
  cellchat,
  type = "triMean",
  raw.use = TRUE,
  population.size = FALSE,
  nboot = 100,
  seed.use = 42
)

cellchat <- filterCommunication(
  cellchat,
  min.cells = min_cells
)

# Calculate pathway-level and aggregate networks
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

# Save CellChat object
saveRDS(
  cellchat,
  file.path(
    out_dir,
    paste0("cellchat_", condition_use, "_pilot.rds")
  )
)

# Export inferred interactions
write_csv(
  subsetCommunication(cellchat),
  file.path(
    out_dir,
    paste0("interactions_", condition_use, "_pilot.csv")
  )
)

# Summarize incoming and outgoing signaling
signaling_summary <- tibble(
  cell_type = rownames(cellchat@net$count),
  outgoing_count = rowSums(cellchat@net$count),
  incoming_count = colSums(cellchat@net$count),
  outgoing_strength = rowSums(cellchat@net$weight),
  incoming_strength = colSums(cellchat@net$weight)
) %>%
  arrange(desc(outgoing_strength))

print(signaling_summary, n = Inf, width = Inf)

write_csv(
  signaling_summary,
  file.path(
    out_dir,
    paste0("signaling_summary_", condition_use, ".csv")
  )
)

# 7. Visualize Communication Networks ----

# Order cell types consistently
cell_order <- intersect(
  celltype_order,
  rownames(cellchat@net$count)
)

# Extract network matrices in standardized order
net_count <- cellchat@net$count[cell_order, cell_order]
net_weight <- cellchat@net$weight[cell_order, cell_order]

# Apply cell-type abbreviations for visualization only
dimnames(net_count) <- list(
  cell_abbr[cell_order],
  cell_abbr[cell_order]
)

dimnames(net_weight) <- dimnames(net_count)

# Cell-type colors in matching order
plot_cols <- cell_cols_abbr[rownames(net_count)]

# Equal node sizes for the downsampled analysis
group_size <- rep(1, length(cell_order))

# 7a. Circle Plots ----
grDevices::cairo_pdf(
  file.path(
    fig_dir,
    paste0("cellchat_circle_", condition_use, ".pdf")
  ),
  width = 12,
  height = 6
)
par(mfrow = c(1, 2), xpd = TRUE)

netVisual_circle(
  net_count,
  color.use = plot_cols,
  vertex.weight = group_size,
  weight.scale = TRUE,
  label.edge = FALSE,
  vertex.label.cex = 0.9,
  vertex.size.max = 8,
  edge.width.max = 3,
  arrow.width = 0.5,
  arrow.size = 0.1,
  alpha.edge = 0.5,
  top = 0.25,
  title.name = "Number of interactions"
)

netVisual_circle(
  net_weight,
  color.use = plot_cols,
  vertex.weight = group_size,
  weight.scale = TRUE,
  label.edge = FALSE,
  vertex.label.cex = 0.9,
  vertex.size.max = 8,
  edge.width.max = 3,
  arrow.width = 0.5,
  arrow.size = 0.1,
  alpha.edge = 0.5,
  top = 0.25,
  title.name = "Interaction strength"
)

dev.off()

# 7b. Interaction Heatmaps ----

heatmap_cols <- cell_cols[cell_order]

# Number of interactions
ht_count <- netVisual_heatmap(
  cellchat,
  measure = "count",
  color.use = heatmap_cols,
  color.heatmap = "Blues",
  row.show = cell_order,
  col.show = cell_order,
  cluster.rows = FALSE,
  cluster.cols = FALSE,
  font.size = 9,
  title.name = "Number of interactions"
)

# Interaction strength
ht_weight <- netVisual_heatmap(
  cellchat,
  measure = "weight",
  color.use = heatmap_cols,
  color.heatmap = "Reds",
  row.show = cell_order,
  col.show = cell_order,
  cluster.rows = FALSE,
  cluster.cols = FALSE,
  font.size = 9,
  title.name = "Interaction strength"
)

# Display heatmaps
ComplexHeatmap::draw(ht_count)
ComplexHeatmap::draw(ht_weight)

# Save count heatmap
grDevices::cairo_pdf(
  file.path(
    fig_dir,
    paste0("cellchat_heatmap_count_", condition_use, ".pdf")
  ),
  width = 10,
  height = 9
)

ComplexHeatmap::draw(ht_count)
dev.off()

# Save strength heatmap
grDevices::cairo_pdf(
  file.path(
    fig_dir,
    paste0("cellchat_heatmap_weight_", condition_use, ".pdf")
  ),
  width = 10,
  height = 9
)

ComplexHeatmap::draw(ht_weight)
dev.off()


# 8. Explore Fibroblast Signaling ----

targets_use <- c(
  "Cardiomyocyte",
  "Macrophage",
  "Vascular EC",
  "Endocardial EC"
)

# Extract fibroblast interactions
fb_interactions <- subsetCommunication(
  cellchat,
  sources.use = "Fibroblast",
  targets.use = targets_use
)

# Select the 20 strongest unique ligand-receptor pairs
top_pairs <- fb_interactions %>%
  arrange(desc(prob)) %>%
  distinct(interaction_name) %>%
  slice_head(n = 20) %>%
  as.data.frame()

# Visualize selected interactions
p_fb <- netVisual_bubble(
  cellchat,
  sources.use = "Fibroblast",
  targets.use = targets_use,
  pairLR.use = top_pairs,
  remove.isolate = TRUE,
  color.heatmap = "viridis",
  font.size = 9,
  angle.x = 45,
  title.name = "Top fibroblast interactions"
)

print(p_fb)

ggsave(
  file.path(
    fig_dir,
    paste0("fibroblast_top20_", condition_use, ".pdf")
  ),
  plot = p_fb,
  width = 9,
  height = 8
)

sink()
