# ==============================================================================
# Script: 00_qc_preprocessing.R
# Purpose: 
# Input:   Cell Ranger count matrices
# Output:  03-analysis_scratch/seu_v5_preintegration.rds
# ==============================================================================

library(Seurat)
library(ggplot2)
library(tidyr)
library(gridExtra)
library(tidyverse)
library(DoubletFinder)

# Set R's global seed
set.seed(42)

# Load count matrix data from CellRanger ----
# Control
ctrl.11.mtx <- Read10X(data.dir = "02-processed/cellranger_Control_SP_11_GEX_FL-Z0041/filtered_feature_bc_matrix/")
ctrl.12.mtx <- Read10X(data.dir = "02-processed/cellranger_Control_SP_12_GEX_FL-Z0044/filtered_feature_bc_matrix/")
ctrl.14.mtx <- Read10X(data.dir = "02-processed/cellranger_Control_SP_14_GEX_FL-Z0047/filtered_feature_bc_matrix/")
ctrl.15.mtx <- Read10X(data.dir = "02-processed/cellranger_Control_SP_15_GEX_FL-Z0054/filtered_feature_bc_matrix/")

# MCT-Water
water.1.mtx <- Read10X(data.dir = "02-processed/cellranger_MCT_Water_1_GEX_FL-Z0043/filtered_feature_bc_matrix/")
water.5.mtx <- Read10X(data.dir = "02-processed/cellranger_MCT_Water_5_GEX_FL-Z0046/filtered_feature_bc_matrix/")
water.6.mtx <- Read10X(data.dir = "02-processed/cellranger_MCT_Water_6_GEX_FL-Z0053/filtered_feature_bc_matrix/")
water.9.mtx <- Read10X(data.dir = "02-processed/cellranger_MCT_Water_9_GEX_FL-Z0056/filtered_feature_bc_matrix/")

# MCT-Blumeria
blum.1.mtx <- Read10X(data.dir = "02-processed/cellranger_MCT_Blumeria_1_GEX_FL-Z0042/filtered_feature_bc_matrix/")
blum.3.mtx <- Read10X(data.dir = "02-processed/cellranger_MCT_Blumeria_3_GEX_FL-Z0045/filtered_feature_bc_matrix/")
blum.4.mtx <- Read10X(data.dir = "02-processed/cellranger_MCT_Blumeria_4_GEX_FL-Z0048/filtered_feature_bc_matrix/")
blum.7.mtx <- Read10X(data.dir = "02-processed/cellranger_MCT_Blumeria_7_GEX_FL-Z0055/filtered_feature_bc_matrix/")

# Create Seurat Objects from Count Matrices ----
ctrl.11.seu <- CreateSeuratObject(counts = ctrl.11.mtx, min.cells = 3,
                                  min.features = 200, project = "Control11")
ctrl.12.seu <- CreateSeuratObject(counts = ctrl.12.mtx, min.cells = 3,
                                  min.features = 200, project = "Control12")
ctrl.14.seu <- CreateSeuratObject(counts = ctrl.14.mtx, min.cells = 3,
                                  min.features = 200, project = "Control14")
ctrl.15.seu <- CreateSeuratObject(counts = ctrl.15.mtx, min.cells = 3,
                                  min.features = 200, project = "Control15")
water.1.seu <- CreateSeuratObject(counts = water.1.mtx, min.cells = 3,
                                  min.features = 200, project = "Water1")
water.5.seu <- CreateSeuratObject(counts = water.5.mtx, min.cells = 3,
                                  min.features = 200, project = "Water5")
water.6.seu <- CreateSeuratObject(counts = water.6.mtx, min.cells = 3,
                                  min.features = 200, project = "Water6")
water.9.seu <- CreateSeuratObject(counts = water.9.mtx, min.cells = 3,
                                  min.features = 200, project = "Water9")
blum.1.seu <- CreateSeuratObject(counts = blum.1.mtx, min.cells = 3,
                                 min.features = 200, project = "Blumeria1")
blum.3.seu <- CreateSeuratObject(counts = blum.3.mtx, min.cells = 3,
                                 min.features = 200, project = "Blumeria3")
blum.4.seu <- CreateSeuratObject(counts = blum.4.mtx, min.cells = 3,
                                 min.features = 200, project = "Blumeria4")
blum.7.seu <- CreateSeuratObject(counts = blum.7.mtx, min.cells = 3,
                                 min.features = 200, project = "Blumeria7")

# Filtering ----
# Organize Seurat objects 
seu_list <- list(
  "Ctrl_11" = ctrl.11.seu,
  "Ctrl_12" = ctrl.12.seu,
  "Ctrl_14" = ctrl.14.seu,
  "Ctrl_15" = ctrl.15.seu,
  "Water_1" = water.1.seu,
  "Water_5" = water.5.seu,
  "Water_6" = water.6.seu,
  "Water_9" = water.9.seu,
  "Blum_1" = blum.1.seu,
  "Blum_3" = blum.3.seu,
  "Blum_4" = blum.4.seu,
  "Blum_7" = blum.7.seu
)

# Set QC thresholds
min_features <- 200
max_features <- 5000
max_counts <- 30000
mt_cutoff <- 100  # Current workflow: MT filtering disabled

# Calculate mitochondrial percentages
seu_list <- lapply(seu_list, function(obj) {
  obj[["percent.mt"]] <- PercentageFeatureSet(
    obj,
    pattern = "^Mt-"
  )
  obj
})

# Extract pre-QC metadata
meta_pre <- purrr::imap_dfr(
  seu_list,
  function(obj, sample) {
    obj@meta.data %>%
      mutate(Sample = sample)
  }
)

# Calculate QC statistics 
qc_summary <- meta_pre %>%
  group_by(Sample) %>%
  summarize(
    Nuclei_Before = n(),
    
    Below_200_Features =
      sum(nFeature_RNA < min_features),
    
    Above_5000_Features =
      sum(nFeature_RNA >= max_features),
    
    Above_30000_Counts =
      sum(nCount_RNA >= max_counts),
    
    Above_MT_Cutoff =
      sum(percent.mt > mt_cutoff),
    
    Nuclei_Retained = sum(
      nFeature_RNA >= min_features &
        nFeature_RNA < max_features &
        nCount_RNA < max_counts &
        percent.mt < mt_cutoff
    ),
    
    .groups = "drop"
  ) %>%
  mutate(
    Nuclei_Removed = Nuclei_Before - Nuclei_Retained,
    Percent_Retained = round(
      100 * Nuclei_Retained / Nuclei_Before, 2
    )
  )

print(as.data.frame(qc_summary))

# Filter Seurat objects
filter_sample_qc <- function(obj) {
  subset(
    obj,
    subset =
      nFeature_RNA >= min_features &
      nFeature_RNA < max_features &
      nCount_RNA < max_counts &
      percent.mt <= mt_cutoff
  )
}

# Confirm every sample has nuclei passing the filters
if (any(qc_summary$Nuclei_Retained == 0)) {
  stop("At least one sample has zero nuclei passing QC.")
}

seu_list_filtered <- lapply(
  seu_list,
  filter_sample_qc
)

# Verify filtering results
qc_summary$Nuclei_After <- vapply(
  seu_list_filtered,
  ncol,
  numeric(1)
)[qc_summary$Sample]

stopifnot(
  all(qc_summary$Nuclei_After ==
        qc_summary$Nuclei_Retained)
)

print(
  as.data.frame(
    qc_summary %>%
      select(
        Sample,
        Nuclei_Before,
        Nuclei_After,
        Nuclei_Removed,
        Percent_Retained
      )
  )
)

# Extract post-QC metadata ----
meta_post <- purrr::imap_dfr(
  seu_list_filtered,
  function(obj, sample) {
    obj@meta.data %>%
      mutate(Sample = sample)
  }
)

# Plot QC metrics before and after filtering
plot_qc <- function(meta, plot_title) {
  
  meta_long <- meta %>%
    select(
      Sample,
      nFeature_RNA,
      nCount_RNA,
      percent.mt
    ) %>%
    pivot_longer(
      cols = c(nFeature_RNA, nCount_RNA, percent.mt),
      names_to = "Feature",
      values_to = "Value"
    )
  
  ggplot(
    meta_long,
    aes(x = Sample, y = Value, fill = Sample)
  ) +
    geom_violin(
      scale = "width",
      trim = TRUE,
      linewidth = 0.5
    ) +
    facet_wrap(
      ~ Feature,
      scales = "free_y",
      ncol = 3
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      ),
      legend.position = "none",
      strip.background = element_blank(),
      strip.text = element_text(
        face = "bold",
        size = 12
      )
    ) +
    labs(
      x = "Sample",
      y = "Value",
      title = plot_title
    )
}

p_pre <- plot_qc(meta_pre, "Pre-QC Metrics per Sample")
p_post <- plot_qc(meta_post, "Post-QC Metrics per Sample")

print(p_pre)
print(p_post)

ggplot(
  meta_pre,
  aes(x = nCount_RNA, y = nFeature_RNA)
) +
  geom_point(size = 0.1, alpha = 0.15) +
  geom_vline(
    xintercept = max_counts,
    color = "red",
    linetype = "dashed"
  ) +
  geom_hline(
    yintercept = max_features,
    color = "red",
    linetype = "dashed"
  ) +
  facet_wrap(~ Sample, ncol = 4) +
  theme_classic() +
  labs(
    title = "Pre-QC RNA Counts vs Features",
    x = "nCount_RNA",
    y = "nFeature_RNA"
  )

# Assign filtered Seurat objects back to original variable names ----

ctrl.11.seu <- seu_list_filtered[["Ctrl_11"]]
ctrl.12.seu <- seu_list_filtered[["Ctrl_12"]]
ctrl.14.seu <- seu_list_filtered[["Ctrl_14"]]
ctrl.15.seu <- seu_list_filtered[["Ctrl_15"]]

water.1.seu <- seu_list_filtered[["Water_1"]]
water.5.seu <- seu_list_filtered[["Water_5"]]
water.6.seu <- seu_list_filtered[["Water_6"]]
water.9.seu <- seu_list_filtered[["Water_9"]]

blum.1.seu <- seu_list_filtered[["Blum_1"]]
blum.3.seu <- seu_list_filtered[["Blum_3"]]
blum.4.seu <- seu_list_filtered[["Blum_4"]]
blum.7.seu <- seu_list_filtered[["Blum_7"]]

# Normalize, FindVariableFeatures, ScaleData, PCA (pK optimization needs this) ----
ctrl.11.seu <- NormalizeData(ctrl.11.seu) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
ElbowPlot(ctrl.11.seu, ndims = 50)
ctrl.12.seu <- NormalizeData(ctrl.12.seu) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
ElbowPlot(ctrl.12.seu, ndims = 50)
ctrl.14.seu <- NormalizeData(ctrl.14.seu) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
ElbowPlot(ctrl.14.seu, ndims = 50)
ctrl.15.seu <- NormalizeData(ctrl.15.seu) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
ElbowPlot(ctrl.15.seu, ndims = 50)
water.1.seu <- NormalizeData(water.1.seu) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
ElbowPlot(water.1.seu, ndims = 50)
water.5.seu <- NormalizeData(water.5.seu) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
ElbowPlot(water.5.seu, ndims = 50)
water.6.seu <- NormalizeData(water.6.seu) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
ElbowPlot(water.6.seu, ndims = 50)
water.9.seu <- NormalizeData(water.9.seu) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
ElbowPlot(water.9.seu, ndims = 50)
blum.1.seu <- NormalizeData(blum.1.seu) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
ElbowPlot(blum.1.seu, ndims = 50)
blum.3.seu <- NormalizeData(blum.3.seu) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
ElbowPlot(blum.3.seu, ndims = 50)
blum.4.seu <- NormalizeData(blum.4.seu) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
ElbowPlot(blum.4.seu, ndims = 50)
blum.7.seu <- NormalizeData(blum.7.seu) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
ElbowPlot(blum.7.seu, ndims = 50)

# Cluster ----

ctrl.11.seu <- FindNeighbors(ctrl.11.seu, dims = 1:25) %>% FindClusters() %>% RunUMAP(dims = 1:25)
ctrl.12.seu <- FindNeighbors(ctrl.12.seu, dims = 1:25) %>% FindClusters() %>% RunUMAP(dims = 1:25)
ctrl.14.seu <- FindNeighbors(ctrl.14.seu, dims = 1:25) %>% FindClusters() %>% RunUMAP(dims = 1:25)
ctrl.15.seu <- FindNeighbors(ctrl.15.seu, dims = 1:25) %>% FindClusters() %>% RunUMAP(dims = 1:25)
water.1.seu <- FindNeighbors(water.1.seu, dims = 1:25) %>% FindClusters() %>% RunUMAP(dims = 1:25)
water.5.seu <- FindNeighbors(water.5.seu, dims = 1:25) %>% FindClusters() %>% RunUMAP(dims = 1:25)
water.6.seu <- FindNeighbors(water.6.seu, dims = 1:25) %>% FindClusters() %>% RunUMAP(dims = 1:25)
water.9.seu <- FindNeighbors(water.9.seu, dims = 1:25) %>% FindClusters() %>% RunUMAP(dims = 1:25)
blum.1.seu <- FindNeighbors(blum.1.seu, dims = 1:25) %>% FindClusters() %>% RunUMAP(dims = 1:25)
blum.3.seu <- FindNeighbors(blum.3.seu, dims = 1:25) %>% FindClusters() %>% RunUMAP(dims = 1:25)
blum.4.seu <- FindNeighbors(blum.4.seu, dims = 1:25) %>% FindClusters() %>% RunUMAP(dims = 1:25)
blum.7.seu <- FindNeighbors(blum.7.seu, dims = 1:25) %>% FindClusters() %>% RunUMAP(dims = 1:25)

# Doublets ----

# Control11
sweep.res <- paramSweep(ctrl.11.seu, PCs = 1:25, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
ggplot(bcmvn, aes(pK, BCmetric, group=1)) + geom_point() + geom_line()

pK <- bcmvn %>%
  filter(BCmetric == max(BCmetric)) %>%
  select(pK)
pK <- as.numeric(as.character(pK[[1]]))
# pK <- 0.005

annotations <- ctrl.11.seu@meta.data$seurat_clusters
homotypic.prop <- modelHomotypic(annotations)
nExp_poi <- round(0.074*length(Cells(ctrl.11.seu))) #GEM-X: 18.498 x 0.4% = 7.4%

nExp_poi.adj <- round(nExp_poi*(1- homotypic.prop))

ctrl.11.seu <- doubletFinder(ctrl.11.seu, PCs = 1:25, pN = 0.25, pK = pK,
                             nExp = nExp_poi.adj, reuse.pANN = NULL, sct = FALSE)

df_col <- grep("^DF\\.classifications_", colnames(ctrl.11.seu@meta.data), value = TRUE)

DimPlot(ctrl.11.seu, reduction = 'umap', group.by = df_col, raster = FALSE)
table(ctrl.11.seu@meta.data[[df_col]])

#subset data to keep only singlets
ctrl.11.seu <- ctrl.11.seu[, ctrl.11.seu@meta.data[[df_col]] == "Singlet"]

table(ctrl.11.seu@meta.data[[df_col]])

# Control12
sweep.res <- paramSweep(ctrl.12.seu, PCs = 1:25, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
ggplot(bcmvn, aes(pK, BCmetric, group=1)) + geom_point() + geom_line()

pK <- bcmvn %>%
  filter(BCmetric == max(BCmetric)) %>%
  select(pK)
pK <- as.numeric(as.character(pK[[1]]))
# pK <- 0.005

annotations <- ctrl.12.seu@meta.data$seurat_clusters
homotypic.prop <- modelHomotypic(annotations)
nExp_poi <- round(0.083*length(Cells(ctrl.12.seu))) #GEM-X: 20.749 x 0.4% = 8.3%

nExp_poi.adj <- round(nExp_poi*(1- homotypic.prop))

ctrl.12.seu <- doubletFinder(ctrl.12.seu, PCs = 1:25, pN = 0.25, pK = pK,
                             nExp = nExp_poi.adj, reuse.pANN = NULL, sct = FALSE)

df_col <- grep("^DF\\.classifications_", colnames(ctrl.12.seu@meta.data), value = TRUE)

DimPlot(ctrl.12.seu, reduction = 'umap', group.by = df_col, raster = FALSE)
table(ctrl.12.seu@meta.data[[df_col]])

#subset data to keep only singlets
ctrl.12.seu <- ctrl.12.seu[, ctrl.12.seu@meta.data[[df_col]] == "Singlet"]

table(ctrl.12.seu@meta.data[[df_col]])

# Control14
sweep.res <- paramSweep(ctrl.14.seu, PCs = 1:25, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
ggplot(bcmvn, aes(pK, BCmetric, group=1)) + geom_point() + geom_line()

pK <- bcmvn %>%
  filter(BCmetric == max(BCmetric)) %>%
  select(pK)
pK <- as.numeric(as.character(pK[[1]]))
# pK <- 0.005
# pK <- 0.06

annotations <- ctrl.14.seu@meta.data$seurat_clusters
homotypic.prop <- modelHomotypic(annotations)
nExp_poi <- round(0.095*length(Cells(ctrl.14.seu))) #GEM-X: 23.743 x 0.4% = 9.5%

nExp_poi.adj <- round(nExp_poi*(1- homotypic.prop))

ctrl.14.seu <- doubletFinder(ctrl.14.seu, PCs = 1:25, pN = 0.25, pK = pK,
                             nExp = nExp_poi.adj, reuse.pANN = NULL, sct = FALSE)

df_col <- grep("^DF\\.classifications_", colnames(ctrl.14.seu@meta.data), value = TRUE)
# df_col <- "DF.classifications_0.25_0.06_2031"
# df_col <- "DF.classifications_0.25_0.005_2031"


DimPlot(ctrl.14.seu, reduction = 'umap', group.by = df_col, raster = FALSE)
table(ctrl.14.seu@meta.data[[df_col]])

#subset data to keep only singlets
ctrl.14.seu <- ctrl.14.seu[, ctrl.14.seu@meta.data[[df_col]] == "Singlet"]

table(ctrl.14.seu@meta.data[[df_col]])

# Control15
sweep.res <- paramSweep(ctrl.15.seu, PCs = 1:25, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
ggplot(bcmvn, aes(pK, BCmetric, group=1)) + geom_point() + geom_line()

pK <- bcmvn %>%
  filter(BCmetric == max(BCmetric)) %>%
  select(pK)
pK <- as.numeric(as.character(pK[[1]]))
# pK <- 0.005
# pK <- 0.12

annotations <- ctrl.15.seu@meta.data$seurat_clusters
homotypic.prop <- modelHomotypic(annotations)
nExp_poi <- round(0.102*length(Cells(ctrl.15.seu))) #GEM-X: 25.397 x 0.4% = 10.2%

nExp_poi.adj <- round(nExp_poi*(1- homotypic.prop))

ctrl.15.seu <- doubletFinder(ctrl.15.seu, PCs = 1:25, pN = 0.25, pK = pK,
                             nExp = nExp_poi.adj, reuse.pANN = NULL, sct = FALSE)

df_col <- grep("^DF\\.classifications_", colnames(ctrl.15.seu@meta.data), value = TRUE)
# df_col <- "DF.classifications_0.25_0.12_2337" 

DimPlot(ctrl.15.seu, reduction = 'umap', group.by = df_col, raster = FALSE)
table(ctrl.15.seu@meta.data[[df_col]])

#subset data to keep only singlets
ctrl.15.seu <- ctrl.15.seu[, ctrl.15.seu@meta.data[[df_col]] == "Singlet"]

table(ctrl.15.seu@meta.data[[df_col]])

# Water1
sweep.res <- paramSweep(water.1.seu, PCs = 1:25, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
ggplot(bcmvn, aes(pK, BCmetric, group=1)) + geom_point() + geom_line()

pK <- bcmvn %>%
  filter(BCmetric == max(BCmetric)) %>%
  select(pK)
pK <- as.numeric(as.character(pK[[1]]))
pK <- 0.005

annotations <- water.1.seu@meta.data$seurat_clusters
homotypic.prop <- modelHomotypic(annotations)
nExp_poi <- round(0.077*length(Cells(water.1.seu))) #GEM-X: 19.167 x 0.4% = 7.7%

nExp_poi.adj <- round(nExp_poi*(1- homotypic.prop))

water.1.seu <- doubletFinder(water.1.seu, PCs = 1:25, pN = 0.25, pK = pK,
                             nExp = nExp_poi.adj, reuse.pANN = NULL, sct = FALSE)

df_col <- grep("^DF\\.classifications_", colnames(water.1.seu@meta.data), value = TRUE)
df_col <- "DF.classifications_0.25_0.005_1355"

DimPlot(water.1.seu, reduction = 'umap', group.by = df_col, raster = FALSE)
table(water.1.seu@meta.data[[df_col]])

#subset data to keep only singlets
water.1.seu <- water.1.seu[, water.1.seu@meta.data[[df_col]] == "Singlet"]

table(water.1.seu@meta.data[[df_col]])

# Water5
sweep.res <- paramSweep(water.5.seu, PCs = 1:25, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
ggplot(bcmvn, aes(pK, BCmetric, group=1)) + geom_point() + geom_line()

pK <- bcmvn %>%
  filter(BCmetric == max(BCmetric)) %>%
  select(pK)
pK <- as.numeric(as.character(pK[[1]]))

# pK <- 0.005
# pK <- 0.12


annotations <- water.5.seu@meta.data$seurat_clusters
homotypic.prop <- modelHomotypic(annotations)
nExp_poi <- round(0.097*length(Cells(water.5.seu))) #GEM-X: 24.180 x 0.4% = 9.7%

nExp_poi.adj <- round(nExp_poi*(1- homotypic.prop))

water.5.seu <- doubletFinder(water.5.seu, PCs = 1:25, pN = 0.25, pK = pK,
                             nExp = nExp_poi.adj, reuse.pANN = NULL, sct = FALSE)

df_col <- grep("^DF\\.classifications_", colnames(water.5.seu@meta.data), value = TRUE)
# df_col <- "DF.classifications_0.25_0.005_2109"
# df_col <- "DF.classifications_0.25_0.005_2151"
# df_col <- "DF.classifications_0.25_0.12_2151"


DimPlot(water.5.seu, reduction = 'umap', group.by = df_col, raster = FALSE)
table(water.5.seu@meta.data[[df_col]])

#subset data to keep only singlets
water.5.seu <- water.5.seu[, water.5.seu@meta.data[[df_col]] == "Singlet"]

table(water.5.seu@meta.data[[df_col]])

# Water6
sweep.res <- paramSweep(water.6.seu, PCs = 1:25, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
ggplot(bcmvn, aes(pK, BCmetric, group=1)) + geom_point() + geom_line()

pK <- bcmvn %>%
  filter(BCmetric == max(BCmetric)) %>%
  select(pK)
pK <- as.numeric(as.character(pK[[1]]))
# pK <- 0.005

annotations <- water.6.seu@meta.data$seurat_clusters
homotypic.prop <- modelHomotypic(annotations)
nExp_poi <- round(0.088*length(Cells(water.6.seu))) #GEN-X: 22.004 x 0.4% = 8.8%
 
nExp_poi.adj <- round(nExp_poi*(1- homotypic.prop))

water.6.seu <- doubletFinder(water.6.seu, PCs = 1:25, pN = 0.25, pK = pK,
                             nExp = nExp_poi.adj, reuse.pANN = NULL, sct = FALSE)

df_col <- grep("^DF\\.classifications_", colnames(water.6.seu@meta.data), value = TRUE)

DimPlot(water.6.seu, reduction = 'umap', group.by = df_col, raster = FALSE)
table(water.6.seu@meta.data[[df_col]])

#subset data to keep only singlets
water.6.seu <- water.6.seu[, water.6.seu@meta.data[[df_col]] == "Singlet"]

table(water.6.seu@meta.data[[df_col]])

# Water9
sweep.res <- paramSweep(water.9.seu, PCs = 1:25, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
ggplot(bcmvn, aes(pK, BCmetric, group=1)) + geom_point() + geom_line()

pK <- bcmvn %>%
  filter(BCmetric == max(BCmetric)) %>%
  select(pK)
pK <- as.numeric(as.character(pK[[1]]))
# pK <- 0.005

annotations <- water.9.seu@meta.data$seurat_clusters
homotypic.prop <- modelHomotypic(annotations)
nExp_poi <- round(0.082*length(Cells(water.9.seu))) #GEN-X: 20.491 x 0.4% = 8.2%

nExp_poi.adj <- round(nExp_poi*(1- homotypic.prop))

water.9.seu <- doubletFinder(water.9.seu, PCs = 1:25, pN = 0.25, pK = pK,
                             nExp = nExp_poi.adj, reuse.pANN = NULL, sct = FALSE)

df_col <- grep("^DF\\.classifications_", colnames(water.9.seu@meta.data), value = TRUE)

DimPlot(water.9.seu, reduction = 'umap', group.by = df_col, raster = FALSE)
table(water.9.seu@meta.data[[df_col]])

#subset data to keep only singlets
water.9.seu <- water.9.seu[, water.9.seu@meta.data[[df_col]] == "Singlet"]

table(water.9.seu@meta.data[[df_col]])

# Blumeria1
sweep.res <- paramSweep(blum.1.seu, PCs = 1:25, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
ggplot(bcmvn, aes(pK, BCmetric, group=1)) + geom_point() + geom_line()

pK <- bcmvn %>%
  filter(BCmetric == max(BCmetric)) %>%
  select(pK)
pK <- as.numeric(as.character(pK[[1]]))
# pK <- 0.18
# pK <- 0.005

annotations <- blum.1.seu@meta.data$seurat_clusters
homotypic.prop <- modelHomotypic(annotations)
nExp_poi <- round(0.084*length(Cells(blum.1.seu))) #GEN-X: 20.962 x 0.4% = 8.4%

nExp_poi.adj <- round(nExp_poi*(1- homotypic.prop))

blum.1.seu <- doubletFinder(blum.1.seu, PCs = 1:25, pN = 0.25, pK = pK,
                            nExp = nExp_poi.adj, reuse.pANN = NULL, sct = FALSE)

df_col <- grep("^DF\\.classifications_", colnames(blum.1.seu@meta.data), value = TRUE)
# df_col <- "DF.classifications_0.25_0.005_1582"

DimPlot(blum.1.seu, reduction = 'umap', group.by = df_col, raster = FALSE)
table(blum.1.seu@meta.data[[df_col]])

#subset data to keep only singlets
blum.1.seu <- blum.1.seu[, blum.1.seu@meta.data[[df_col]] == "Singlet"]

table(blum.1.seu@meta.data[[df_col]])

# Blumeria3
sweep.res <- paramSweep(blum.3.seu, PCs = 1:25, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
ggplot(bcmvn, aes(pK, BCmetric, group=1)) + geom_point() + geom_line()

pK <- bcmvn %>%
  filter(BCmetric == max(BCmetric)) %>%
  select(pK)
pK <- as.numeric(as.character(pK[[1]]))
# pK <- 0.005

annotations <- blum.3.seu@meta.data$seurat_clusters
homotypic.prop <- modelHomotypic(annotations)
nExp_poi <- round(0.088*length(Cells(blum.3.seu))) #GEN-X: 22.026 x 0.4% = 8.8%

nExp_poi.adj <- round(nExp_poi*(1- homotypic.prop))

blum.3.seu <- doubletFinder(blum.3.seu, PCs = 1:25, pN = 0.25, pK = pK,
                            nExp = nExp_poi.adj, reuse.pANN = NULL, sct = FALSE)

df_col <- grep("^DF\\.classifications_", colnames(blum.3.seu@meta.data), value = TRUE)

DimPlot(blum.3.seu, reduction = 'umap', group.by = df_col, raster = FALSE)
table(blum.3.seu@meta.data[[df_col]])

#subset data to keep only singlets
blum.3.seu <- blum.3.seu[, blum.3.seu@meta.data[[df_col]] == "Singlet"]

table(blum.3.seu@meta.data[[df_col]])

# Blumeria4
sweep.res <- paramSweep(blum.4.seu, PCs = 1:25, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
ggplot(bcmvn, aes(pK, BCmetric, group=1)) + geom_point() + geom_line()

pK <- bcmvn %>%
  filter(BCmetric == max(BCmetric)) %>%
  select(pK)
pK <- as.numeric(as.character(pK[[1]]))
# pK <- 0.005

annotations <- blum.4.seu@meta.data$seurat_clusters
homotypic.prop <- modelHomotypic(annotations)
nExp_poi <- round(0.08*length(Cells(blum.4.seu))) #GEN-X: 20.057 x 0.4% = 8.0%

nExp_poi.adj <- round(nExp_poi*(1- homotypic.prop))

blum.4.seu <- doubletFinder(blum.4.seu, PCs = 1:25, pN = 0.25, pK = pK,
                            nExp = nExp_poi.adj, reuse.pANN = NULL, sct = FALSE)

df_col <- grep("^DF\\.classifications_", colnames(blum.4.seu@meta.data), value = TRUE)

DimPlot(blum.4.seu, reduction = 'umap', group.by = df_col, raster = FALSE)
table(blum.4.seu@meta.data[[df_col]])

#subset data to keep only singlets
blum.4.seu <- blum.4.seu[, blum.4.seu@meta.data[[df_col]] == "Singlet"]

table(blum.4.seu@meta.data[[df_col]])

# Blumeria7
sweep.res <- paramSweep(blum.7.seu, PCs = 1:25, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
ggplot(bcmvn, aes(pK, BCmetric, group=1)) + geom_point() + geom_line()

pK <- bcmvn %>%
  filter(BCmetric == max(BCmetric)) %>%
  select(pK)
pK <- as.numeric(as.character(pK[[1]]))
# pK <- 0.01
# pK <- 0.005

annotations <- blum.7.seu@meta.data$seurat_clusters
homotypic.prop <- modelHomotypic(annotations)
nExp_poi <- round(0.10*length(Cells(blum.7.seu))) #GEN-X: 25.072 x 0.4% = 10.0%

nExp_poi.adj <- round(nExp_poi*(1- homotypic.prop))

blum.7.seu <- doubletFinder(blum.7.seu, PCs = 1:25, pN = 0.25, pK = pK,
                            nExp = nExp_poi.adj, reuse.pANN = NULL, sct = FALSE)

df_col <- grep("^DF\\.classifications_", colnames(blum.7.seu@meta.data), value = TRUE)

DimPlot(blum.7.seu, reduction = 'umap', group.by = df_col, raster = FALSE)
table(blum.7.seu@meta.data[[df_col]])

#subset data to keep only singlets
blum.7.seu <- blum.7.seu[, blum.7.seu@meta.data[[df_col]] == "Singlet"]

table(blum.7.seu@meta.data[[df_col]])


# Add metadata ----

ctrl.11.seu$sample <- "Control11"
ctrl.11.seu$condition <- "Control"

ctrl.12.seu$sample <- "Control12"
ctrl.12.seu$condition <- "Control"

ctrl.14.seu$sample <- "Control14"
ctrl.14.seu$condition <- "Control"

ctrl.15.seu$sample <- "Control15"
ctrl.15.seu$condition <- "Control"

water.1.seu$sample <- "Water1"
water.1.seu$condition <- "MCT-Water"

water.5.seu$sample <- "Water5"
water.5.seu$condition <- "MCT-Water"

water.6.seu$sample <- "Water6"
water.6.seu$condition <- "MCT-Water"

water.9.seu$sample <- "Water9"
water.9.seu$condition <- "MCT-Water"

blum.1.seu$sample <- "Blumeria1"
blum.1.seu$condition <- "MCT-Blumeria"

blum.3.seu$sample <- "Blumeria3"
blum.3.seu$condition <- "MCT-Blumeria"

blum.4.seu$sample <- "Blumeria4"
blum.4.seu$condition <- "MCT-Blumeria"

blum.7.seu$sample <- "Blumeria7"
blum.7.seu$condition <- "MCT-Blumeria"

# Combine and prepare for Seurat v5 integration ----

seu_merge <- merge(
  x = ctrl.11.seu,
  y = list(
    ctrl.12.seu, ctrl.14.seu, ctrl.15.seu,
    water.1.seu, water.5.seu, water.6.seu, water.9.seu,
    blum.1.seu, blum.3.seu, blum.4.seu, blum.7.seu
  ),
  add.cell.ids = c(
    "Control11", "Control12", "Control14", "Control15",
    "Water1", "Water5", "Water6", "Water9",
    "Blumeria1", "Blumeria3", "Blumeria4", "Blumeria7"
  ),
  project = "All.Samples"
)

seu_merge$condition <- factor(
  seu_merge$condition,
  levels = c("Control", "MCT-Water", "MCT-Blumeria")
)

seu_merge$sample <- as.character(seu_merge$sample)

seu_merge <- NormalizeData(seu_merge) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
# saveRDS(seu_merge,file = "03-analysis_scratch/seu_v5_preintegration.rds")
saveRDS(seu_merge,file = "03-analysis_scratch/seu_v5_preintegration_no_mt_filter.rds")

# Normalize and find variable genes
# seu_merge <- NormalizeData(seu_merge)
# seu_merge <- FindVariableFeatures(seu_merge)

# Match cell-cycle genes to rat symbols
# s.genes.rat <- unname(
  # CaseMatch(
    # search = cc.genes.updated.2019$s.genes,
    # match = rownames(seu_merge)
  # )
# )

# g2m.genes.rat <- unname(
  # CaseMatch(
    # search = cc.genes.updated.2019$g2m.genes,
    # match = rownames(seu_merge)
  # )
# )

# Score cell cycle
# seu_merge <- CellCycleScoring(
#   seu_merge,
#   s.features = s.genes.rat,
#   g2m.features = g2m.genes.rat,
#   set.ident = FALSE
# )

# Regress cell-cycle variation
# seu_merge <- ScaleData(
#   seu_merge,
#   vars.to.regress = c("S.Score", "G2M.Score")
# )

# PCA now uses cell-cycle-regressed scaled expression
# seu_merge <- RunPCA(seu_merge)

# saveRDS(seu_merge,file = "03-analysis_scratch/seu_v5_preintegration_ccreg.rds")
