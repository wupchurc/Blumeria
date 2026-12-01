
# ==============================================================================
# Script: 08c_macrophage_subclustering.R
# Purpose: Subcluster RV macrophages to characterize transcriptional
#          heterogeneity across experimental conditions.
# Input:   03-analysis_scratch/seu_after_visualization.rds
# Output:  Macrophage-specific Seurat object and exploratory UMAPs
# ==============================================================================

# ---- 1. Load Required Libraries ----
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

set.seed(42)

# ---- 2. Load and Subset Macrophages ----
seu_obj <- readRDS(
  "03-analysis_scratch/seu_after_visualization.rds"
)

Idents(seu_obj) <- "cell_type"

macro_data <- subset(
  seu_obj,
  idents = "Macrophage"
)

DefaultAssay(macro_data) <- "RNA"

# Verify macrophage counts per animal
table(macro_data$sample, macro_data$condition)

# Inspect existing RNA assay layers
Layers(macro_data[["RNA"]])

# ---- 3. Macrophage-Specific Preprocessing ----

# Ensure the RNA expression layers are joined
macro_data <- JoinLayers(
  macro_data,
  assay = "RNA"
)

macro_data <- macro_data %>%
  NormalizeData(verbose = FALSE) %>%
  FindVariableFeatures(nfeatures = 2000, verbose = FALSE) %>%
  ScaleData(verbose = FALSE) %>%
  RunPCA(npcs = 50, verbose = FALSE)

# Examine macrophage-specific PCs
ElbowPlot(macro_data, ndims = 50)

# ---- 4. Graphing, Clustering, and UMAP ----

# Starting selection; refine after reviewing elbow plot
pcs_use <- 1:20

macro_data <- FindNeighbors(
  macro_data,
  reduction = "pca",
  dims = pcs_use,
  graph.name = c("macro_nn", "macro_snn")
)

macro_data <- FindClusters(
  macro_data,
  graph.name = "macro_snn",
  resolution = c(0.1, 0.2, 0.3)
)

macro_data <- RunUMAP(
  macro_data,
  reduction = "pca",
  dims = pcs_use,
  reduction.name = "umap.macro",
  seed.use = 42
)

# Set primary identity resolution
Idents(macro_data) <- "macro_snn_res.0.3"

# ---- 5. Initial Visualizations ----

# Macrophage-specific clusters
DimPlot(
  macro_data,
  reduction = "umap.macro",
  label = TRUE,
  repel = TRUE
)

# Macrophage clusters by treatment
DimPlot(
  macro_data,
  reduction = "umap.macro",
  split.by = "condition",
  label = TRUE
)

# Check for sample-driven clusters
DimPlot(
  macro_data,
  reduction = "umap.macro",
  group.by = "sample",
  split.by = "sample"
)

# Original RV UMAP coordinates
DimPlot(
  macro_data,
  reduction = "umap.rpca",
  group.by = "macro_snn_res.0.3",
  label = TRUE
)
