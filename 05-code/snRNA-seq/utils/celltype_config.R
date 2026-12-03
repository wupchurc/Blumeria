# ==============================================================================
# Script:  celltype_config.R
# Purpose: Define standardized cell-type ordering, colors, and abbreviations
#          for snRNA-seq analyses and visualizations.
# ==============================================================================

# 1. Cell-Type Ordering ----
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

# 2. Cell-Type Color Palette ----
cell_cols <- c(
  "Cardiomyocyte"               = "#BA1C30",
  "Fibroblast"                  = "#5FA641",
  
  # Myeloid cells
  "Macrophage"                  = "#702C8C",
  "Monocyte"                    = "#B565A7",
  "Dendritic cell"              = "#D06B70",
  "Neutrophil"                  = "#D55E00",
  
  # Lymphoid cells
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
  
  # Neuronal cells
  "Neuronal"                    = "#555555"
)

# 3. Cell-Type Abbreviations ----
cell_abbr <- c(
  "Cardiomyocyte"               = "CM",
  "Fibroblast"                  = "FB",
  "Macrophage"                  = "M\u03A6",
  "Monocyte"                    = "Mono",
  "Dendritic cell"              = "DC",
  "Neutrophil"                  = "Neu",
  "T cell"                      = "T",
  "B cell"                      = "B",
  "NK cell"                     = "NK",
  "Pericyte"                    = "Peri",
  "Vascular smooth muscle cell" = "VSMC",
  "Vascular EC"                 = "V EC",
  "Endocardial EC"              = "E EC",
  "Lymphatic EC"                = "L EC",
  "Neuronal"                    = "Neur"
)

# 4. Validate Cell-Type Definitions ----
stopifnot(!anyDuplicated(celltype_order))
stopifnot(setequal(names(cell_cols), celltype_order))
stopifnot(setequal(names(cell_abbr), celltype_order))
stopifnot(!anyDuplicated(unname(cell_abbr)))

# 5. Abbreviated Color Palette ----
cell_cols_abbr <- setNames(
  cell_cols,
  cell_abbr[names(cell_cols)]
)