# ==============================================================================
# Script:  03_markers_annotation.R
# Purpose: Identify conserved cluster marker genes, manually annotate cell
#          types using canonical markers and Azimuth predictions, and remove
#          suspected doublets and low-quality nuclei. Validate cell-type
#          annotations using a canonical marker gene expression heatmap.
# Input:   03-analysis/snRNA-seq/seu_azimuth.rds
# Output:  03-analysis/snRNA-seq/seu_annotated.rds
#          04-results/snRNA-seq/annotation_validation_heatmap.png
# ==============================================================================

# 1. Load Required Libraries ----
library(Seurat)
library(dplyr)
library(ggplot2)

# Set R's global seed
set.seed(42)

# 2. Load the Azimuth-Mapped Seurat Object ----
message("Loading Azimuth-mapped Seurat object...")

seu_rpca <- readRDS("03-analysis/snRNA-seq/seu_azimuth.rds")

DefaultAssay(seu_rpca) <- "RNA"

# Set primary clustering identity
Idents(seu_rpca) <- "rpca_snn_res.0.3"

# 3. Inspect Unsupervised Clusters ----

# Visualize clusters across experimental conditions
DimPlot(
  seu_rpca,
  reduction = "umap.rpca",
  group.by = "rpca_snn_res.0.3",
  split.by = "condition",
  label = TRUE
)

# Inspect cluster-level QC metrics
VlnPlot(
  seu_rpca,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  group.by = "rpca_snn_res.0.3",
  pt.size = 0,
  ncol = 3
)

# Compare unsupervised clusters with Azimuth predictions
table(Idents(seu_rpca), seu_rpca$azimuth_l1)

# 4. Identify Conserved Cluster Markers ----

# Enable when investigating individual cluster identities
run_marker_analysis <- FALSE
target_cluster <- "0"

if (run_marker_analysis) {
  
  message("Finding conserved markers for Cluster ", target_cluster, "...")
  
  cluster_markers <- FindConservedMarkers(
    object = seu_rpca,
    ident.1 = target_cluster,
    grouping.var = "condition", 
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.25
  )
  
  # Filter conserved markers
  top_markers <- cluster_markers %>%
    filter(max_pval < 0.05)
  
  # Display top markers
  print(head(top_markers, 50))
  cat(paste(rownames(head(top_markers, 100)), collapse = ", "), "\n")
 
}

# 5. Manually Annotate Clusters ----

# Define cluster-to-cell-type annotation dictionary
cluster_annotations <- c(
  seu_rpca,
  "0" = "Fibroblast",
  "1" = "Cardiomyocyte",
  "2" = "Vascular EC",
  "3" = "Cardiomyocyte",
  "4" = "Macrophage",
  "5" = "Pericyte",
  "6" = "Vascular EC",
  "7" = "T cell",
  "8" = "Endocardial EC",
  "9" = "NK cell",
  "10" = "Low quality", # flag for exclusion
  "11" = "Dendritic cell",
  "12" = "Lymphatic EC",
  "13" = "B cell",
  "14" = "Monocyte",
  "15" = "Neutrophil",
  "16" = "Neuronal",
  "17" = "Vascular smooth muscle cell",
  "18" = "Suspected doublet", # flag for exclusion
  "19" = "Suspected doublet", # flag
  "20" = "Suspected doublet", # flag
  "21" = "Cardiomyocyte",
  "22" = "Suspected doublet", # flag
  "23" = "Macrophage", # cycling
  "24" = "Pericyte", # cycling
  "25" = "Suspected doublet", # flag
  "26" = "Suspected doublet", # flag
  "27" = "Neutrophil",
  "28" = "Suspected doublet", # flag
  "29" = "B cell",
  "30" = "Lymphatic EC",
  "31" = "Suspected doublet", # flag
  "32" = "Suspected doublet", # flag
  "33" = "Suspected doublet" # flag
)

# Verify that all clusters are accounted for
stopifnot(setequal(
  levels(Idents(seu_rpca)),
  names(cluster_annotations)
))

# Assign manual annotations
seu_rpca$manual_annotation <- unname(
  cluster_annotations[as.character(Idents(seu_rpca))]
)

stopifnot(!anyNA(seu_rpca$manual_annotation))

Idents(seu_rpca) <- "manual_annotation"

# Confirm annotation counts
print(table(seu_rpca$manual_annotation))

# Visualize annotations before exclusion
DimPlot(
  seu_rpca,
  reduction = "umap.rpca",
  label = TRUE,
  raster = FALSE
) + NoLegend()

# 6. Remove Suspected Doublets and Low-Quality Nuclei ----

excluded_types <- c("Suspected doublet", "Low quality")

# Record nuclei counts before filtering
nuclei_before <- ncol(seu_rpca)

print(table(
  seu_rpca$manual_annotation,
  seu_rpca$condition
))

# Remove excluded populations
seu_rpca <- subset(
  seu_rpca,
  idents = excluded_types,
  invert = TRUE
)

# Summarize filtering
nuclei_after <- ncol(seu_rpca)
nuclei_removed <- nuclei_before - nuclei_after

message("Nuclei before filtering: ", nuclei_before)
message("Nuclei after filtering: ", nuclei_after)
message("Nuclei removed: ", nuclei_removed)
message(
  "Percent removed: ",
  round(100 * nuclei_removed / nuclei_before, 2),
  "%"
)

# Verify removal
stopifnot(!any(seu_rpca$manual_annotation %in% excluded_types))

# 7. Standardize Cell-Type Metadata ---- 

celltype_order <- c(
  "Cardiomyocyte",
  "Fibroblast",
  "Macrophage",
  "Monocyte",
  "Dendritic cell",
  "Neutrophil",
  "T cell",
  "B cell",
  "NK cell",
  "Pericyte",
  "Vascular smooth muscle cell",
  "Vascular EC",
  "Endocardial EC",
  "Lymphatic EC",
  "Neuronal"
)

# Verify that all annotations are represented
stopifnot(all(
  unique(seu_rpca$manual_annotation) %in% celltype_order
))

# Apply consistent cell-type ordering
seu_rpca$manual_annotation <- factor(
  seu_rpca$manual_annotation,
  levels = celltype_order
)

stopifnot(!anyNA(seu_rpca$manual_annotation))

Idents(seu_rpca) <- "manual_annotation"

print(table(seu_rpca$manual_annotation, useNA = "ifany"))

# 8. Save Annotated Seurat Object ----
message("Saving annotated Seurat object...")

saveRDS(
  seu_rpca,
  file = "03-analysis/snRNA-seq/seu_annotated.rds"
)

# 9. Define Heatmap Aesthetics ----

cell_cols <- c(
  "Cardiomyocyte"               = "#BA1C30",
  "Fibroblast"                  = "#5FA641",
  
  # Myeloid cells
  "Macrophage"                  = "#702C8C",
  "Monocyte"                    = "#B565A7",
  "Dendritic cell"              = "#D06B70",
  "Neutrophil"                  = "#D55E00",
  
  
  "T cell"                      = "#2878B5",
  "B cell"                      = "#159895",
  "NK cell"                     = "#6675CF",
  
  # Mural cells
  "Pericyte"                    = "#967B48",
  "Vascular smooth muscle cell" = "#A65A31",
  
  # Endothelial cells
  "Vascular EC"                 = "#D9B800",
  "Endocardial EC"              = "#009E73",
  "Lymphatic EC"                = "#56B4E9",
  
  # "Mesothelial cell"            = "#E78AC3",
  "Neuronal"                    = "#555555"
)


cell_abbr <- c(
  "Cardiomyocyte"  = "CM",      
  "Fibroblast"     = "FB",
  "Macrophage"     = "M\u03A6", 
  "Monocyte"       = "Mono",
  "Dendritic cell" = "DC",      
  "Neutrophil"     = "Neu",
  "T cell"         = "T",       
  "B cell"         = "B",
  "NK cell"        = "NK",      
  "Pericyte"       = "Peri",
  "Vascular smooth muscle cell" = "VSMC",
  "Vascular EC"    = "V EC",     
  "Endocardial EC" = "E EC",
  "Lymphatic EC"   = "L EC", 
  # "Mesothelial cell"            = "Meso",
  "Neuronal"       = "Neur"
)
# Align colors with abbreviated names
cell_cols_abbr <- setNames(cell_cols, cell_abbr[names(cell_cols)])
seu_rpca$cell_type_abbr <- unname(cell_abbr[as.character(seu_rpca$manual_annotation)])
abbr_order <- unname(cell_abbr[celltype_order])
seu_rpca$cell_type_abbr <- factor(seu_rpca$cell_type_abbr, levels = abbr_order)

# 10. Define & Scale Canonical Markers ----

DefaultAssay(seu_rpca) <- "RNA"

validation_markers <- c(
  "Tnnt2", "Myh6", "Ryr2",     # Cardiomyocyte
  "Pdgfra", "Col1a1", "Dcn",   # Fibroblast
  
  "Mrc1", "Mertk", "C1qa",     # Macrophage
  "Plac8", "Itgal", "Spn",     # Monocyte
  "Flt3", "Ciita", "Wdfy4",    # Dendritic Cell
  "S100a8", "S100a9", "Csf3r", # Neutrophil
  
  "Cd3e", "Cd4", "Cd8a",       # T Cell
  "Ms4a1", "Cd79a", "Pax5",    # B Cell
  "Ncr1", "Klrk1",             # NK Cell
  
  "Kcnj8", "Pdgfrb", "Rgs5",   # Pericyte
  "Myh11", "Acta2", "Lmod1",     # Vascular smooth muscle cell
  
  "Fabp4", "Aqp1", "Sox17",    # Vascular EC
  "Npr3", "Pkhd1l1", "Nrg1",   # Endocardial EC
  "Prox1", "Pdpn", "Ccl21",    # Lymphatic EC
  
  # "Msln", "Upk1b", "Wt1",        # Mesothelial cell
  "Cdh19", "Scn7a", "Lgi4"     # Neuronal
)

valid_features <- intersect(validation_markers, rownames(seu_rpca))

missing_features <- setdiff(
  validation_markers,
  rownames(seu_rpca)
)

message(
  "Validation markers retained: ",
  length(valid_features),
  " / ",
  length(validation_markers)
)

if (length(missing_features) > 0) {
  message(
    "Missing markers: ",
    paste(missing_features, collapse = ", ")
  )
}

seu_rpca <- ScaleData(
  seu_rpca,
  features = valid_features,
  verbose = FALSE
)

# 11. Generate and Save Marker Validation Heatmap ----

# Downsample to 100 nuclei per cell type
set.seed(42)

Idents(seu_rpca) <- "cell_type_abbr"

seu_heatmap_sub <- subset(
  seu_rpca,
  downsample = 100
)

p_heatmap <- DoHeatmap(
  object           = seu_heatmap_sub,
  features         = valid_features,
  group.by         = "cell_type_abbr",
  group.colors     = cell_cols_abbr,
  size             = 4,
  angle            = 0,            # Keeps text horizontal inside top bar
  hjust            = 0.5,          # Centers text horizontally
  vjust            = -1.75,          # Centers text vertically in the color bar
  group.bar.height = 0.05,
  draw.lines       = TRUE,
  disp.min         = -2.5, 
  disp.max         = 2.5
) + 
  guides(color = "none") +  
  scale_fill_gradient2(
    low      = "magenta", 
    mid      = "black", 
    high     = "yellow", 
    midpoint = 0, 
    # limits   = c(-2.5, 2.5),
    name     = "Z-score"
  ) +
  theme(
    axis.text.y = element_text(size = 9, face = "italic")
  )

print(p_heatmap)

# Save figure
ggsave(
  filename = "04-results/snRNA-seq/annotation_validation_heatmap.png",
  plot     = p_heatmap,
  width    = 12,
  height   = 9,
  units    = "in",
  dpi      = 300
)

message("Done.")