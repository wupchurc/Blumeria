# ==============================================================================
# Script: 01b_integration_umap_ccreg.R
# Purpose: 
# Input:   
# Output:  
# ==============================================================================

# load libraries 
library(Seurat)
library(DESeq2)
library(tidyverse)
library(patchwork)

# Set R's global seed
set.seed(42)

# Load cell-cycle-regressed preintegration object
seu_rpca_ccreg <- readRDS(
  "03-analysis_scratch/seu_v5_preintegration_ccreg.rds"
)

ElbowPlot(seu_rpca_ccreg, ndims = 50)


seu_rpca_ccreg <- IntegrateLayers(
  object = seu_rpca_ccreg,
  method = RPCAIntegration,
  orig.reduction = "pca",
  new.reduction = "integrated.rpca",
  assay = "RNA",
  dims = 1:25,
  verbose = FALSE
)

seu_rpca_ccreg <- FindNeighbors(
  seu_rpca_ccreg,
  reduction = "integrated.rpca",
  dims = 1:25,
  graph.name = "rpca_snn"
)

seu_rpca_ccreg <- FindClusters(
  seu_rpca_ccreg,
  graph.name = "rpca_snn",
  resolution = c(0.4, 0.6, 0.8, 1.0)
)

seu_rpca_ccreg <- RunUMAP(
  seu_rpca_ccreg,
  reduction = "integrated.rpca",
  dims = 1:25,
  reduction.name = "umap.rpca"
)

DimPlot(
  seu_rpca_ccreg,
  reduction = "umap.rpca",
  group.by = "rpca_snn_res.0.8",
  # split.by = "condition",
  label = TRUE
)

# Join RNA layers for subsequent marker analysis
DefaultAssay(seu_rpca_ccreg) <- "RNA"
seu_rpca_ccreg <- JoinLayers(seu_rpca_ccreg, assay = "RNA")

Idents(seu_rpca_ccreg) <- "rpca_snn_res.0.8"

saveRDS(
  seu_rpca_ccreg,
  file = "03-analysis_scratch/seu_v5_rpca_ccreg.rds"
)
