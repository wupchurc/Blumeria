# ==============================================================================
# Script: 03b_resolve_cycling_lineages.R
# Purpose: Identify the cell lineages of the original cycling cluster
# ==============================================================================

library(Seurat)
library(dplyr)
library(ggplot2)

set.seed(42)

# Load original non-regressed object
seu_original <- readRDS(
  "03-analysis_scratch/seu_v5_azimuth_no_mt_filter.rds"
)

# Load newly regressed object
seu_ccreg <- readRDS(
  "03-analysis_scratch/seu_v5_rpca_ccreg.rds"
)

DefaultAssay(seu_ccreg) <- "RNA"

# Both objects use resolution 0.8
Idents(seu_original) <- "rpca_snn_res.0.8"
Idents(seu_ccreg) <- "rpca_snn_res.1"

# Identify the ORIGINAL cycling nuclei
cycling_cells <- WhichCells(
  seu_original,
  idents = "24"
)

cat("Original cycling nuclei:", length(cycling_cells), "\n")

# Confirm the barcodes exist in the regressed object
stopifnot(
  all(cycling_cells %in% Cells(seu_ccreg))
)

# Determine their new cluster assignments
cycling_clusters <- seu_ccreg@meta.data[
  cycling_cells,
  "rpca_snn_res.1"
]

sort(table(cycling_clusters), decreasing = TRUE)

round(
  100 * prop.table(table(cycling_clusters)),
  2
)

# Overall regressed clustering
DimPlot(
  seu_ccreg,
  reduction = "umap.rpca",
  group.by = "rpca_snn_res.0.4",
  label = TRUE,
  repel = TRUE
)

# Highlight nuclei that belonged to original cluster 24
DimPlot(
  seu_ccreg,
  reduction = "umap.rpca",
  cells.highlight = cycling_cells,
  cols = "grey85",
  cols.highlight = "red",
  sizes.highlight = 0.8
) +
  ggtitle("Original Cycling Nuclei After Cell-Cycle Regression")

Idents(seu_ccreg) <- "rpca_snn_res.0.8"

cells12 <- WhichCells(seu_ccreg, idents = "12")

DimPlot(
  seu_ccreg,
  reduction = "umap.rpca",
  cells.highlight = cells12,
  cols = "grey85",
  cols.highlight = "red",
  sizes.highlight = 0.7
) + ggtitle("Cluster 12")

# Choose a cluster identified in the previous step
target_cluster <- "0"  # Replace with cluster of interest

Idents(seu_ccreg) <- "rpca_snn_res.0.8"

cluster_markers <- FindConservedMarkers(
  object = seu_ccreg,
  ident.1 = target_cluster,
  grouping.var = "condition",
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

top_markers <- cluster_markers %>%
  filter(max_pval < 0.05)

print(head(top_markers, 50))

cat(
  paste(rownames(head(top_markers, 100)), collapse = ", "),
  "\n"
)