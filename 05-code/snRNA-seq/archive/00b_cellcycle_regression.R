# ==============================================================================
# Script: 00b_cellcycle_regression.R
# Purpose: Regress cell-cycle effects for secondary lineage annotation
# Input:   03-analysis_scratch/seu_v5_preintegration_no_mt_filter.rds
# Output:  03-analysis_scratch/seu_v5_preintegration_ccreg.rds
# ==============================================================================

library(Seurat)
library(tidyverse)

set.seed(42)

# Load saved post-QC, post-DoubletFinder object ----
seu_ccreg <- readRDS(
  "03-analysis_scratch/seu_v5_preintegration_no_mt_filter.rds"
)

DefaultAssay(seu_ccreg) <- "RNA"

# Examine existing RNA layers
print(Layers(seu_ccreg[["RNA"]]))

# Join layers so CellCycleScoring can access all nuclei ----
seu_ccreg <- JoinLayers(seu_ccreg, assay = "RNA")

# Match cell-cycle genes to rat gene symbols ----
s.genes.rat <- unique(na.omit(unname(CaseMatch(
  search = cc.genes.updated.2019$s.genes,
  match = rownames(seu_ccreg)
))))

g2m.genes.rat <- unique(na.omit(unname(CaseMatch(
  search = cc.genes.updated.2019$g2m.genes,
  match = rownames(seu_ccreg)
))))

cat("S genes matched:", length(s.genes.rat), "\n")
cat("G2M genes matched:", length(g2m.genes.rat), "\n")

stopifnot(
  length(s.genes.rat) >= 10,
  length(g2m.genes.rat) >= 10
)

# Score cell-cycle activity ----
seu_ccreg <- CellCycleScoring(
  seu_ccreg,
  s.features = s.genes.rat,
  g2m.features = g2m.genes.rat,
  set.ident = FALSE
)

# Restore sample-specific layers for RPCA integration ----
seu_ccreg[["RNA"]] <- split(
  seu_ccreg[["RNA"]],
  f = seu_ccreg$sample
)

# Recalculate preprocessing with cell-cycle regression ----
seu_ccreg <- NormalizeData(seu_ccreg)

seu_ccreg <- FindVariableFeatures(seu_ccreg)

seu_ccreg <- ScaleData(
  seu_ccreg,
  vars.to.regress = c("S.Score", "G2M.Score")
)

# PCA based on cell-cycle-regressed scaled expression ----
seu_ccreg <- RunPCA(
  seu_ccreg,
  npcs = 50,
  verbose = FALSE
)

ElbowPlot(seu_ccreg, ndims = 50)

# Save secondary object ----
saveRDS(
  seu_ccreg,
  file = "03-analysis_scratch/seu_v5_preintegration_ccreg.rds"
)
