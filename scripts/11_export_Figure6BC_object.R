############################################################
## 11_export_Figure6BC_object.R
##
## Export a compact Seurat object for local reproduction
## of Singh et al. Figure 6B/C.
##
## Retains:
##   - our 17 clean myeloid clusters
##   - RNA assay
##   - raw counts
##   - normalized RNA data
##   - relevant metadata
##
## Does NOT alter cluster identities.
############################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
})

options(
  error = function() {
    traceback(2)
    quit(save = "no", status = 1)
  }
)

set.seed(1234)

## ---------------------------------------------------------
## Input
## ---------------------------------------------------------

input_candidates <- c(
  "checkpoints/figure6A_identity_matching/01_Figure6A_identity_scored.rds",
  "checkpoints/figure6A_clean/03_clean_myeloid_with_markers.rds",
  "output/NHP_Figure6A_clean_myeloid.rds"
)

input_file <- input_candidates[
  file.exists(input_candidates)
][1]

if (is.na(input_file)) {
  stop("Could not locate clean myeloid Seurat object.")
}

cat("Using:", input_file, "\n")

obj <- readRDS(input_file)

## ---------------------------------------------------------
## Cluster column
## ---------------------------------------------------------

if ("clean_cluster" %in% colnames(obj@meta.data)) {
  
  cluster_column <- "clean_cluster"
  
} else if ("seurat_clusters" %in% colnames(obj@meta.data)) {
  
  cluster_column <- "seurat_clusters"
  
} else {
  
  stop("No clean_cluster or seurat_clusters column found.")
}

obj$figure6_cluster <- as.character(
  obj@meta.data[[cluster_column]]
)

retained_clusters <- c(
  "0","1","2","3","4","5","6","7","8",
  "9","10","11","12","13","14","15","19"
)

obj <- subset(
  obj,
  subset = figure6_cluster %in% retained_clusters
)

obj$figure6_cluster <- factor(
  obj$figure6_cluster,
  levels = retained_clusters
)

Idents(obj) <- "figure6_cluster"

cat("Cells retained:", ncol(obj), "\n")
cat("Clusters:", levels(Idents(obj)), "\n")

## ---------------------------------------------------------
## RNA assay
## ---------------------------------------------------------

if (!"RNA" %in% Assays(obj)) {
  stop("RNA assay is absent.")
}

DefaultAssay(obj) <- "RNA"

## ---------------------------------------------------------
## Check whether normalized RNA data exist.
## ---------------------------------------------------------

rna_layers <- Layers(obj[["RNA"]])

cat(
  "RNA layers:",
  paste(rna_layers, collapse = ", "),
  "\n"
)

## If no normalized data layer exists, normalize here.
##
## This does NOT change clustering. It simply creates
## log-normalized RNA expression for DotPlot/Violin plots.

if (!"data" %in% rna_layers) {
  
  cat("RNA data layer absent. Running NormalizeData...\n")
  
  obj <- NormalizeData(
    obj,
    assay = "RNA",
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = TRUE
  )
}

## ---------------------------------------------------------
## Keep only RNA assay
## ---------------------------------------------------------

for (assay_name in setdiff(Assays(obj), "RNA")) {
  obj[[assay_name]] <- NULL
}

DefaultAssay(obj) <- "RNA"

## ---------------------------------------------------------
## Remove dimensional reductions/graphs because Figure 6B/C
## does not require PCA/UMAP/SNN objects.
## ---------------------------------------------------------

for (reduction_name in Reductions(obj)) {
  obj[[reduction_name]] <- NULL
}

## ---------------------------------------------------------
## Compact object
## ---------------------------------------------------------

obj <- DietSeurat(
  obj,
  assays = "RNA",
  dimreducs = NULL,
  graphs = NULL,
  misc = FALSE
)

## ---------------------------------------------------------
## Save
## ---------------------------------------------------------

dir.create(
  "output/Figure6BC_local",
  recursive = TRUE,
  showWarnings = FALSE
)

output_file <- paste0(
  "output/Figure6BC_local/",
  "Figure6BC_myeloid17_compact.rds"
)

saveRDS(
  obj,
  output_file,
  compress = TRUE
)

cat("\nSaved:", output_file, "\n")

file_info <- file.info(output_file)

cat(
  "File size:",
  round(file_info$size / 1024^2, 1),
  "MB\n"
)

cat("\nExport complete.\n")