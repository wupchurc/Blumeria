# ==============================================================================
# Script:  07_cellchat.R
# Purpose: Infer and visualize cell-cell communication networks in RV snRNA-seq
#          data using CellChat and rat-to-mouse ortholog mapping.
# Input:   03-analysis/snRNA-seq/seu_final.rds
# Output:  03-analysis/snRNA-seq/cellchat/
#          04-results/snRNA-seq/cellchat/
# ==============================================================================

# 1. Load Libraries ----

library(Seurat)
library(CellChat)
library(orthogene)
library(tidyverse)

# 2. Configuration ----

input_file <- "03-analysis/snRNA-seq/seu_final.rds"
out_dir <- "03-analysis/snRNA-seq/cellchat"
fig_dir <- "04-results/snRNA-seq/cellchat"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(42)

# 3. Load Annotated Seurat Object ----

seu_obj <- readRDS(input_file)

DefaultAssay(seu_obj) <- "RNA"

rat_genes <- rownames(seu_obj[["RNA"]])

# Verify required metadata and normalized RNA layer
stopifnot(
  all(c("cell_type", "condition", "sample") %in%
        colnames(seu_obj@meta.data)),
  "data" %in% Layers(seu_obj[["RNA"]])
)

print(seu_obj)

# 4. Prepare CellChat Database ----

data(CellChatDB.mouse)

CellChatDB.use <- subsetDB(
  CellChatDB.mouse,
  search = c("Secreted Signaling", "ECM-Receptor"),
  key = "annotation"
)

signaling_genes <- unique(
  CellChat::extractGene(CellChatDB.use)
)

print(table(CellChatDB.use$interaction$annotation))

# 5. Rat-to-Mouse Ortholog Mapping ----

mapping_file <- file.path(
  out_dir, "rat_mouse_orthologs_raw.csv"
)

# Generate mapping only if not already available
if (file.exists(mapping_file)) {
  
  message("Loading existing ortholog mapping...")
  
  orthologs_raw <- read_csv(
    mapping_file,
    show_col_types = FALSE
  )
  
} else {
  
  orthologs_raw <- orthogene::map_orthologs(
    genes = rat_genes,
    input_species = "rat",
    output_species = "mouse",
    method = "gprofiler",
    mthreshold = Inf,
    verbose = TRUE
  )
  
  write_csv(orthologs_raw, mapping_file)
}

# Retain unique, unambiguous mappings
ortholog_map <- orthologs_raw %>%
  transmute(
    rat_symbol = input_gene,
    mouse_symbol = ortholog_gene
  ) %>%
  filter(
    !is.na(rat_symbol),
    !is.na(mouse_symbol),
    rat_symbol != "",
    mouse_symbol != "",
    rat_symbol %in% rat_genes
  ) %>%
  distinct() %>%
  add_count(rat_symbol, name = "n_mouse_matches") %>%
  add_count(mouse_symbol, name = "n_rat_matches") %>%
  filter(
    n_mouse_matches == 1,
    n_rat_matches == 1
  ) %>%
  select(rat_symbol, mouse_symbol)

stopifnot(
  nrow(ortholog_map) > 0,
  !anyDuplicated(ortholog_map$rat_symbol),
  !anyDuplicated(ortholog_map$mouse_symbol)
)

write_csv(
  ortholog_map,
  file.path(out_dir, "rat_mouse_orthologs_filtered.csv")
)

# Summarize mapping
mapping_summary <- tibble(
  total_genes = length(rat_genes),
  mapped_genes = nrow(ortholog_map),
  unmapped_genes = length(rat_genes) - nrow(ortholog_map),
  percent_mapped = 100 * nrow(ortholog_map) /
    length(rat_genes),
  identical_symbols = sum(
    ortholog_map$rat_symbol == ortholog_map$mouse_symbol
  ),
  renamed_symbols = sum(
    ortholog_map$rat_symbol != ortholog_map$mouse_symbol
  )
)

print(mapping_summary)

write_csv(
  mapping_summary,
  file.path(out_dir, "ortholog_mapping_summary.csv")
)

write_csv(
  tibble(rat_symbol = setdiff(
    rat_genes, ortholog_map$rat_symbol
  )),
  file.path(out_dir, "unmapped_rat_genes.csv")
)


# 6. Evaluate CellChat Database Coverage ----

direct_overlap <- intersect(
  signaling_genes,
  rat_genes
)

mapped_overlap <- intersect(
  signaling_genes,
  ortholog_map$mouse_symbol
)

missing_signaling_genes <- setdiff(
  signaling_genes,
  mapped_overlap
)

coverage_summary <- tibble(
  total_signaling_genes = length(signaling_genes),
  direct_symbol_matches = length(direct_overlap),
  mapped_signaling_genes = length(mapped_overlap),
  missing_signaling_genes = length(missing_signaling_genes),
  percent_coverage = 100 * length(mapped_overlap) /
    length(signaling_genes)
)

print(coverage_summary)

write_csv(
  coverage_summary,
  file.path(out_dir, "database_coverage_summary.csv")
)

write_csv(
  tibble(gene = missing_signaling_genes),
  file.path(out_dir, "missing_signaling_genes.csv")
)


# 7. Prepare CellChat Input ----

# Configuration for initial pilot analysis
condition_use <- "MCT-Water"
max_cells_per_sample_type <- 250

# Extract metadata
metadata <- seu_obj@meta.data %>%
  select(cell_type, condition, sample)

stopifnot(!anyNA(metadata))

# Inspect cell-type representation
print(table(metadata$cell_type, metadata$condition))
print(table(metadata$cell_type, metadata$sample))

# Select experimental condition
meta <- metadata[
  metadata$condition == condition_use, ,
  drop = FALSE
]

stopifnot(nrow(meta) > 0)

# Downsample within each animal and cell type
set.seed(42)

cell_groups <- split(
  rownames(meta),
  interaction(meta$sample, meta$cell_type, drop = TRUE)
)

cells_use <- unlist(
  lapply(cell_groups, function(cells) {
    if (length(cells) > max_cells_per_sample_type) {
      sample(cells, max_cells_per_sample_type)
    } else {
      cells
    }
  }),
  use.names = FALSE
)

# Retain orthologs relevant to CellChat
signaling_map <- ortholog_map %>%
  filter(mouse_symbol %in% signaling_genes)

# Extract normalized RNA expression
data.input <- LayerData(
  seu_obj[["RNA"]],
  layer = "data"
)

data.input <- data.input[
  signaling_map$rat_symbol,
  cells_use,
  drop = FALSE
]

# Replace rat symbols with mouse orthologs
rownames(data.input) <- signaling_map$mouse_symbol

# Align metadata with expression matrix
meta <- meta[colnames(data.input), , drop = FALSE]

meta$cell_type <- factor(meta$cell_type)
meta$samples <- factor(meta$sample)

stopifnot(
  identical(colnames(data.input), rownames(meta)),
  !anyDuplicated(rownames(data.input)),
  nrow(data.input) > 0,
  min(data.input) >= 0
)

# Inspect prepared data
print(dim(data.input))
print(table(meta$cell_type))
print(table(meta$cell_type, meta$samples))
print(object.size(data.input), units = "MB")


# 8. Run CellChat Inference ----

# Start with sequential processing to limit memory use
future::plan(future::sequential)

# Create CellChat object
cellchat <- createCellChat(
  object = data.input,
  meta = meta,
  group.by = "cell_type"
)

# Assign ligand-receptor database
cellchat@DB <- CellChatDB.use

# Prepare signaling data
cellchat <- subsetData(cellchat)

# Identify overexpressed signaling genes
cellchat <- identifyOverExpressedGenes(
  cellchat,
  do.fast = requireNamespace("presto", quietly = TRUE)
)

# Identify candidate ligand-receptor interactions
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

# Filter interactions involving rare cell populations
cellchat <- filterCommunication(
  cellchat,
  min.cells = 10
)

# Infer pathway-level communication
cellchat <- computeCommunProbPathway(cellchat)

# Aggregate communication networks
cellchat <- aggregateNet(cellchat)

# Save CellChat object
saveRDS(
  cellchat,
  file.path(
    out_dir,
    paste0("cellchat_", condition_use, "_pilot.rds")
  )
)

# Export inferred ligand-receptor interactions
interactions <- subsetCommunication(cellchat)

write_csv(
  interactions,
  file.path(
    out_dir,
    paste0("interactions_", condition_use, "_pilot.csv")
  )
)


# 9. Visualize Communication Networks ----

# Use equal node sizes for the downsampled pilot
group_size <- rep(1, nlevels(cellchat@idents))

# Check inferred networks
print(cellchat@net$count)
print(cellchat@net$weight)

# Plot number and strength of interactions
par(mfrow = c(1, 2), xpd = TRUE)

netVisual_circle(
  cellchat@net$count,
  vertex.weight = group_size,
  weight.scale = TRUE,
  label.edge = FALSE,
  title.name = "Number of interactions"
)

netVisual_circle(
  cellchat@net$weight,
  vertex.weight = group_size,
  weight.scale = TRUE,
  label.edge = FALSE,
  title.name = "Interaction strength"
)

par(mfrow = c(1, 1))

# Number of interactions
netVisual_heatmap(
  cellchat,
  measure = "count",
  color.heatmap = "Blues"
)

# Interaction strength
netVisual_heatmap(
  cellchat,
  measure = "weight",
  color.heatmap = "Reds"
)
