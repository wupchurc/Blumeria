# ==============================================================================
# Script:  01_integration_umap.R
# Purpose: Perform RPCA integration across samples, construct nearest-neighbor
#          graphs, perform clustering at multiple resolutions, and generate UMAP 
#          embeddings. Join RNA assay layers and prepare the Seurat object for 
#          downstream cell-type annotations.
# Input:   03-analysis/snRNA-seq/seu_preintegration.rds
# Output:  03-analysis/snRNA-seq/seu_rpca_checkpoint.rds
#          03-analysis/snRNA-seq/seu_integrated.rds
# ==============================================================================

# 1. Load Required Libraries ----
library(Seurat)

# Set R's global seed
set.seed(42)

# 2. Load Preprocessed Seurat Object ----
seu_rpca <- readRDS("03-analysis/snRNA-seq/seu_preintegration.rds")

# 3. Assess Principal Components ----
ElbowPlot(
  seu_rpca,
  ndims = 50
)

# 4. Perform RPCA Integration ----
seu_rpca <- IntegrateLayers(
  object = seu_rpca,
  method = RPCAIntegration,
  orig.reduction = "pca",
  new.reduction = "integrated.rpca",
  assay = "RNA",
  dims = 1:20,
  verbose = FALSE
)

# 5. Save Integration Checkpoint ----
saveRDS(seu_rpca,"03-analysis/snRNA-seq/seu_rpca_checkpoint.rds")

# Reload checkpoint if resuming analysis
# seu_rpca <- readRDS("03-analysis/snRNA-seq/seu_rpca_checkpoint.rds")

# 6. Construct Neighbor Graphs & Cluster Nuclei ----
seu_rpca <- FindNeighbors(
  seu_rpca,
  reduction = "integrated.rpca",
  dims = 1:20,
  graph.name = c("rpca_nn", "rpca_snn")
)

seu_rpca <- FindClusters(
  seu_rpca,
  graph.name = "rpca_snn",
  resolution = c(0.1, 0.2, 0.3, 0.4, 0.5)
)

# 7. Generate UMAP Embeddings ----
seu_rpca <- RunUMAP(
  seu_rpca,
  reduction = "integrated.rpca",
  dims = 1:20,
  reduction.name = "umap.rpca"
)

# 8. Visualize Integrated Clusters ----
DimPlot(
  seu_rpca,
  reduction = "umap.rpca",
  group.by = "condition",
  split.by = "condition",
  label = FALSE
)

DimPlot(
  seu_rpca,
  reduction = "umap.rpca",
  group.by = "rpca_snn_res.0.3",
  split.by = "condition",
  label = TRUE
)

# 9. Prepare Seurat Object for Downstream Analysis 
DefaultAssay(seu_rpca) <- "RNA"
seu_rpca <- JoinLayers(seu_rpca, assay = "RNA")

Idents(seu_rpca) <- "rpca_snn_res.0.3"

# 10. Save Integrated Seurat Object ----
saveRDS(seu_rpca, file = "03-analysis/snRNA-seq/seu_integrated.rds")