# ==============================================================================
# Script:  01_integration_umap.R
# Purpose: Perform RPCA integration across samples, construct nearest-neighbor
#          graphs, perform clustering at several resolutions and generate UMAP 
#          embeddings. Join RNA assay layers and prepare the Seurat object for 
#          downstream cell-type annotations.
# Input:   03-analysis_scratch/seu_v5_preintegration.rds
# Output:  03-analysis_scratch/seu_v5_rpca.rds
# ==============================================================================

# load libraries 
library(Seurat)

# Set R's global seed
set.seed(42)

# Load processed seurat object
# seu_rpca <- readRDS("03-analysis_scratch/seu_v5_preintegration_ccreg.rds")
# seu_rpca <- readRDS("03-analysis_scratch/seu_v5_preintegration_no_mt_filter.rds")
seu_rpca <- readRDS("03-analysis/snRNA-seq/seu_preintegration.rds")

ElbowPlot(
  seu_rpca,
  ndims = 50
)

# Integrate with RPCA
seu_rpca <- IntegrateLayers(
  object = seu_rpca,
  method = RPCAIntegration,
  orig.reduction = "pca",
  new.reduction = "integrated.rpca",
  assay = "RNA",
  dims = 1:20,
  verbose = FALSE
)

# saveRDS(seu_rpca,"03-analysis_scratch/seu_v5_rpca_20PC_integrated_checkpoint.rds")
# seu_rpca <- readRDS("03-analysis_scratch/seu_v5_rpca_20PC_integrated_checkpoint.rds")
saveRDS(seu_rpca,"03-analysis/snRNA-seq/seu_rpca_checkpoint.rds")
seu_rpca <- readRDS("03-analysis/snRNA-seq/seu_rpca_checkpoint.rds")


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

seu_rpca <- RunUMAP(
  seu_rpca,
  reduction = "integrated.rpca",
  dims = 1:20,
  reduction.name = "umap.rpca"
)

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
  group.by = "rpca_snn_res.0.5",
  split.by = "condition",
  label = TRUE
)


# use RNA counts/normalized data for DE
DefaultAssay(seu_rpca) <- "RNA"
seu_rpca <- JoinLayers(seu_rpca, assay = "RNA")

Idents(seu_rpca) <- "rpca_snn_res.0.3"

# saveRDS(seu_rpca, file = "03-analysis_scratch/seu_v5_rpca_no_mt_filter.rds")
saveRDS(seu_rpca, file = "03-analysis/snRNA-seq/seu_integrated.rds")