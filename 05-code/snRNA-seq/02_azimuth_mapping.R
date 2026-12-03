# ==============================================================================
# Script:  02_azimuth_mapping.R
# Purpose: Convert rat gene symbols to human orthologs and perform Azimuth  
#          reference mapping against the Human Heart Cell Atlas. Transfer
#          predicted cell-type labels and confidence scores to the original
#          rat Seurat object to guide downstream manual annotation.
# Input:   03-analysis/snRNA-seq/seu_integrated.rds
# Output:  03-analysis/snRNA-seq/seu_azimuth.rds
#          04-results/snRNA-seq/umap_azimuth.png
# ==============================================================================

# 1. Load Required Libraries ----
library(Seurat)
library(Azimuth)
library(orthogene)
library(ggplot2)

# Set R's global seed
set.seed(42)

# 2. Load Integrated Seurat Object ----
message("Loading integrated Seurat object...")

seu_rpca <- readRDS("03-analysis/snRNA-seq/seu_integrated.rds")

DefaultAssay(seu_rpca) <- "RNA"

# 3. Convert Rat Gene Symbols to Human Orthologs ----
message("Extracting raw rat count matrix...")

# Extract the raw count data rather than passing the whole Seurat object
rat_counts <- LayerData(seu_rpca, assay = "RNA", layer = "counts")

stopifnot(identical(colnames(rat_counts), Cells(seu_rpca)))

message("Converting rat gene features to human orthologs...")

# Convert the matrix row names from rat to human
human_counts <- orthogene::convert_orthologs(
  gene_df = rat_counts,
  gene_input = "rownames", 
  input_species = "rat",
  output_species = "human",
  method = "gprofiler",
  non121_strategy = "drop_both_species" # Safely drops ambiguous multi-mapped genes
)

# Verify ortholog conversion
stopifnot(setequal(colnames(rat_counts), colnames(human_counts)))

message("Rat genes: ", nrow(rat_counts))
message("Human orthologs: ", nrow(human_counts))

# Create temporary human Seurat object for Azimuth
seu_human <- CreateSeuratObject(counts = human_counts)

# Verify conversion (ensure row names look like human HGNC symbols, e.g., "TRIM63")
print(head(rownames(seu_human)))

# 4. Run Azimuth Reference Mapping ----
# We use "heartref" corresponding to the Human Heart Cell Atlas reference
message("Running Azimuth mapping against 'heartref'...")

seu_human <- RunAzimuth(
  query = seu_human,
  reference = "heartref"
)

# 5. Transfer Annotations Back to Original Object ----
message("Transferring predictions back to the rat Seurat object...")

# Verify that both objects contain the same nuclei
stopifnot(setequal(Cells(seu_rpca), Cells(seu_human)))

# Extract Azimuth metadata in the original nucleus order
azimuth_meta <- seu_human@meta.data[Cells(seu_rpca), , drop = FALSE]

# Transfer predicted cell types and confidence scores
seu_rpca$azimuth_l1 <- azimuth_meta$predicted.celltype.l1
seu_rpca$azimuth_l2 <- azimuth_meta$predicted.celltype.l2
seu_rpca$azimuth_score <- azimuth_meta$predicted.celltype.l2.score

# Summarize predicted cell types and prediction scores
print(table(seu_rpca$azimuth_l1, useNA = "ifany"))
print(table(seu_rpca$azimuth_l2, useNA = "ifany"))
print(summary(seu_rpca$azimuth_score))

# 6. Visualize Predictions ----
# Plot original unsupervised clusters vs Azimuth predictions side-by-side
p1 <- DimPlot(seu_rpca, reduction = "umap.rpca", group.by = "rpca_snn_res.0.5", label = TRUE) + 
  ggtitle("Unsupervised Clusters (Res 0.5)")

p2 <- DimPlot(seu_rpca, reduction = "umap.rpca", group.by = "azimuth_l1", label = TRUE, repel = FALSE) + 
  # ggtitle("Azimuth Predicted Cell Types") + NoLegend()
  ggtitle("") + NoLegend()

# Display plot
p1 
p2

# Optional: Save visualization to file
# ggsave("03-analysis_scratch/umap_azimuth_predictions.pdf", plot = (p1 / p2), width = 10, height = 10)
# ggsave("03-analysis_scratch/umap_azimuth.png", plot = p2, width = 8,
#        height = 8.33,units    = "in", dpi      = 300)
ggsave("04-results/snRNA-seq/umap_azimuth_no_mt_filter.png", plot = p2, width = 8,
       height = 8.33,units    = "in", dpi      = 300)

# 7. Save the Updated Object ----
message("Saving updated Seurat object...")
# saveRDS(seu_rpca, file = "03-analysis_scratch/seu_v5_azimuth.rds")
saveRDS(seu_rpca, file = "03-analysis/snRNA-seq/seu_azimuth.rds")
message("Done.")
