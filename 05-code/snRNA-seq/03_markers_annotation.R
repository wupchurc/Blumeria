# ==============================================================================
# Script: 03_markers_annotation.R
# Purpose: Manually query individual unsupervised clusters to extract top 
#          rat marker genes for biological verification of Azimuth labels.
# Input:   03-analysis_scratch/seu_v5_azimuth.rds
# Output:  Targeted marker lists and annotated Seurat object
#          Heatmap of cell markers
# ==============================================================================

# 1. Load Required Libraries ----
library(Seurat)
library(dplyr)
library(ggplot2)

# 2. Load the Azimuth-Mapped Object ----
message("Loading Azimuth-mapped Seurat object...")
# seu_rpca <- readRDS("03-analysis_scratch/seu_v5_azimuth.rds")
seu_rpca <- readRDS("03-analysis_scratch/seu_v5_azimuth_no_mt_filter.rds")

# Ensure default assay is RNA for accurate raw expression testing
DefaultAssay(seu_rpca) <- "RNA"

# Set the active identity to your unsupervised clusters
Idents(seu_rpca) <- "rpca_snn_res.0.3"

DimPlot(
  seu_rpca,
  reduction = "umap.rpca",
  group.by = "rpca_snn_res.0.3",
  split.by = "condition",
  label = TRUE
)

VlnPlot(seu_rpca,features = "nFeature_RNA",group.by = "rpca_snn_res.0.3",pt.size = 0)
VlnPlot(seu_rpca,features = "nCount_RNA",group.by = "rpca_snn_res.0.3",pt.size = 0)


# 3. Manually Query a Specific Cluster for Conserved Markers ----
target_cluster <- "33"

message(paste("Finding conserved markers for Cluster", target_cluster, "..."))
cluster_markers <- FindConservedMarkers(
  object = seu_rpca,
  ident.1 = target_cluster,
  grouping.var = "condition", # Ensures markers are present in all experimental groups
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

# 4. View and Save the Top Markers ----
# FindConservedMarkers automatically calculates a 'max_pval' across your groups.
# We filter for genes that are significantly upregulated in ALL conditions.
top_markers <- cluster_markers %>% filter(max_pval < 0.05) 

# Print the top genes to the console. 
# Note: The output will have columns for each of your conditions (e.g., Control_avg_log2FC)
print(head(top_markers, 50))
cat(paste(rownames(head(top_markers, 100)), collapse = ", "), "\n")


# ==============================================================================
# Annotate Non-Regressed Object ----
# ==============================================================================

DefaultAssay(seu_rpca) <- "RNA"
Idents(seu_rpca) <- "rpca_snn_res.0.3"

# Build your dictionary as you identify each cluster
seu_rpca <- RenameIdents(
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


# seu_rpca <- RenameIdents(
#     seu_rpca,
#     "0" = "Fibroblast",
#     "1" = "Cardiomyocyte",
#     "2" = "Vascular EC",
#     "3" = "Vascular EC",
#     "4" = "Pericyte",
#     "5" = "Fibroblast",
#     "6" = "Cardiomyocyte",
#     "7" = "Cardiomyocyte",
#     "8" = "Macrophage",
#     "9" = "Macrophage",
#     "10" = "Fibroblast",
#     "11" = "Fibroblast",
#     "12" = "Vascular EC",
#     "13" = "Endocardial EC",
#     "14" = "T cell",
#     "15" = "Cardiomyocyte",
#     "16" = "NK cell",
#     "17" = "Fibroblast",
#     "18" = "Unassigned", # suspected low-quality or ambient-contaminated nuclei
#     "19" = "Lymphatic EC",
#     "20" = "Dendritic cell",
#     "21" = "B cell",
#     "22" = "Monocyte",
#     "23" = "Neutrophil",
#     "24" = "Neuronal",
#     "25" = "T cell",
#     "26" = "Vascular smooth muscle cell",
#     "27" = "Dendritic cell",
#     "28" = "T cell",
#     "29" = "Macrophage",
#     "30" = "Mesothelial cell",
#     "31" = "Suspected doublet", #Suspected doublet (EC–Fibroblast)
#     "32" = "Suspected doublet",
#     "33" = "Vascular EC"
# )
# 


DimPlot(
  seu_rpca,
  reduction = "umap.rpca",
  label = TRUE,
  raster = FALSE
) + NoLegend()

# Save the current non-regressed annotations
seu_rpca$manual_annotation <- as.character(Idents(seu_rpca))

# Confirm annotation counts
print(table(seu_rpca$manual_annotation))


# # Original non-regressed cycling population
# cycling_cells <- Cells(seu_rpca)[
#   seu_rpca$rpca_snn_res.0.6 == "21"
# ]
# 
# length(cycling_cells)

# ==============================================================================
# Remove Suspected Doublets and Unassigned Nuclei ----
# ==============================================================================

# Preserve the complete annotated object
Idents(seu_rpca) <- "manual_annotation"

# Remove both populations
seu_rpca <- subset(
  seu_rpca,
  idents = c("Suspected doublet", "Low quality"),
  invert = TRUE
)

# Verify removal
table(Idents(seu_rpca))


# ==============================================================================
# Resolve Cycling Cell Lineages Using Cell-Cycle-Regressed Object ----
# ==============================================================================
# message("Loading cell-cycle-regressed Seurat object...")
# 
# seu_ccreg <- readRDS("03-analysis_scratch/seu_v5_rpca_ccreg.rds")
# 
# DefaultAssay(seu_ccreg) <- "RNA"
# Idents(seu_ccreg) <- "rpca_snn_res.0.8"
# 
# stopifnot(all(cycling_cells %in% Cells(seu_ccreg)))
# 
# DimPlot(
#   seu_ccreg,
#   reduction = "umap.rpca",
#   group.by = "rpca_snn_res.0.8",
#   label = TRUE
# ) + NoLegend()
# 
# 
# # Manually Query a Specific Cluster for Conserved Markers ----
# target_cluster <- "1"
# message(paste("Finding conserved markers for Cluster", target_cluster, "..."))
# cluster_markers <- FindConservedMarkers(
#   object = seu_ccreg,
#   ident.1 = target_cluster,
#   grouping.var = "condition", # Ensures markers are present in all experimental groups
#   only.pos = TRUE,
#   min.pct = 0.25,
#   logfc.threshold = 0.25
# )
# # View the Top Markers
# # FindConservedMarkers automatically calculates a 'max_pval' across your groups.
# # We filter for genes that are significantly upregulated in ALL conditions.
# top_markers <- cluster_markers %>% filter(max_pval < 0.05) 
# # Print the top genes to the console. 
# # Note: The output will have columns for each of your conditions (e.g., Control_avg_log2FC)
# print(head(top_markers, 50))
# cat(paste(rownames(head(top_markers, 50)), collapse = ", "), "\n")
# 
# # Build your dictionary as you identify each cluster
# seu_ccreg <- RenameIdents(
#   seu_ccreg,
#   "0" = "Fibroblast",
#   "1" = "Cardiomyocyte",
#   "2" = "Fibroblast",
#   "3" = "Vascular EC",
#   "4" = "Pericyte", 
#   "5" = "Vascular EC", 
#   "6" = "Cardiomyocyte",
#   "7" = "Fibroblast",
#   "8" = "Vascular EC",
#   "9" = "Macrophage",
#   "10" = "Macrophage",
#   "11" = "Cardiomyocyte",
#   "12" = "T cell",
#   "13" = "Endocardial EC",
#   "14" = "Fibroblast",
#   "15" = "NK cell",
#   "16" = "Monocyte",
#   "17" = "Dendritic cell",
#   "18" = "Lymphatic EC",
#   "19" = "B cell",
#   "20" = "Neutrophil",
#   "21" = "Neuronal",
#   "22" = "Vascular smooth muscle cell",
#   "23" = "Vascular EC",
#   "24" = "Macrophage",
#   "25" = "Pericyte",
#   "26" = "Mesothelial cell",
#   "27" = "Endocardial EC",
#   "28" = "Pericyte",
#   "29" = "Macrophage",
#   "30" = "T cell",
#   "31" = "Cardiomyocyte", #possible CM–pericyte doublets?
#   "32" = "Fibroblast"
# )
# 
# seu_ccreg$manual_annotation <- as.character(Idents(seu_ccreg))
# 
# DimPlot(
#   seu_ccreg,
#   reduction = "umap.rpca",
#   label = TRUE
# ) + NoLegend()
# 
# cycling_lineage <- seu_ccreg$manual_annotation[
#   match(cycling_cells, Cells(seu_ccreg))
# ]
# 
# table(cycling_lineage)
# 
# round(
#   prop.table(table(cycling_lineage)) * 100,
#   2
# )
# 
# # Replace "Cycling cell" in the original annotation
# seu_rpca$manual_annotation[
#   match(cycling_cells, Cells(seu_rpca))
# ] <- cycling_lineage
# 
# table(seu_rpca$manual_annotation)
# 
# sum(seu_rpca$manual_annotation == "Cycling cell")
# 
# Idents(seu_rpca) <- "manual_annotation"
# 
# DimPlot(
#   seu_rpca,
#   reduction = "umap.rpca",
#   group.by = "manual_annotation",
#   label = TRUE,
#   repel = TRUE
# ) + NoLegend()
# 
# DimPlot(
#   seu_rpca,
#   reduction = "umap.rpca",
#   group.by = "manual_annotation",
#   split.by = "condition",
#   label = FALSE,
#   repel = TRUE
# ) 


# ==============================================================================
# Save Annotations & Order Metadata ----
# ==============================================================================
# Save annotations to metadata slot
# seu_rpca$manual_annotation <- Idents(seu_rpca)

# Subset to remove doublets for clean downstream comparison
# seu_clean <- subset(seu_rpca, idents = "Doublet", invert = TRUE)

# Set clean factor levels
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
  # "Mesothelial cell",
  "Neuronal"
)

# Check that every annotation is included in celltype_order
missing_celltypes <- setdiff(
  unique(seu_rpca$manual_annotation),
  celltype_order
)

print(missing_celltypes)

stopifnot(length(missing_celltypes) == 0)

# Convert annotation to an ordered factor
seu_rpca$manual_annotation <- factor(
  seu_rpca$manual_annotation,
  levels = celltype_order
)

Idents(seu_rpca) <- "manual_annotation"

table(
  seu_rpca$manual_annotation,
  useNA = "ifany"
)

# Save cleaned and ordered object
saveRDS(seu_rpca, "03-analysis_scratch/seu_annotated_no_mt_filter.rds")

# ==============================================================================
# 7. Generate Marker Heatmap for Annotation Validation ----
# ==============================================================================

# 1. Define Aesthetics (Matching Script 04 Palette and Order) ----
cell_cols <- c(
  "Cardiomyocyte"  = "#BA1C30",
  "Fibroblast"     = "#5FA641", 
  "Macrophage"     = "#702C8C",
  "Monocyte"       = "#CC79A7",
  "Dendritic cell" = "#D06B70", 
  "Neutrophil"     = "#D55E00",
  "T cell"         = "#999999", 
  "B cell"         = "#4DAF4A", 
  "NK cell"        = "#377EB8", 
  "Pericyte"       = "#0072B2",
  "Vascular smooth muscle cell" = "#E41A1C",
  "Vascular EC"    = "#F0E442",
  "Endocardial EC" = "#009E73",
  "Lymphatic EC"   = "#56B4E9", 
  # "Mesothelial cell"            = "#F781BF",
  "Neuronal"       = "#E69F00"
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

# 3. Define & Scale Canonical Markers ----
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
seu_rpca <- ScaleData(seu_rpca, features = valid_features, verbose = FALSE)

# 4. Downsample & Generate Heatmap ----
Idents(seu_rpca) <- "cell_type_abbr"
seu_heatmap_sub <- subset(seu_rpca, downsample = 100)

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
  filename = "04-results/annotation_validation_heatmap_no_mt_filter.png",
  plot     = p_heatmap,
  width    = 12,
  height   = 9,
  units    = "in",
  dpi      = 300
)
