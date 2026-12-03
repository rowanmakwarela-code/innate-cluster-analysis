############################################################
## NHP BAL scRNA-seq
## Figure 6A - Clean innate/myeloid compartment
##
## PURPOSE
## ---------------------------------------------------------
## 1. Load the previously generated myeloid object
## 2. Remove contaminating / low-quality clusters
## 3. Retain bona fide innate/myeloid cells
## 4. Re-run dimensional reduction and clustering
## 5. Generate UMAP/tSNE
## 6. Find markers for the CLEANED clusters
## 7. Generate Figure 6 marker-validation DotPlot
## 8. Save cleaned object for Figure 6A annotation
##
## IMPORTANT:
## - Does NOT rerun raw data import
## - Does NOT rerun QC
## - Does NOT rerun SCTransform
## - Does NOT perform lymphoid analysis
## - Does NOT force exactly 17 clusters
############################################################


## =========================================================
## 0. Packages
## =========================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(ggplot2)
  library(future)
})


## =========================================================
## 1. Reproducibility / error handling
## =========================================================

options(
  error = function() {
    message("\n========== FATAL R ERROR ==========")
    traceback(2)
    message("===================================\n")
    quit(save = "no", status = 1)
  },
  stringsAsFactors = FALSE
)

set.seed(1234)

## Sequential is deliberate:
## avoids exporting large Seurat objects to future workers.
plan(sequential)

options(
  future.globals.maxSize = 50 * 1024^3
)

message(
  "Clean Figure 6A innate/myeloid pipeline started: ",
  Sys.time()
)

message(
  "Working directory: ",
  getwd()
)


## =========================================================
## 2. Paths
## =========================================================

input_file <- file.path(
  "checkpoints",
  "figure6A",
  "06_myeloid_reclustered.rds"
)

checkpoint_dir <- file.path(
  "checkpoints",
  "figure6A_clean"
)

output_dir <- file.path(
  "output",
  "figure6A_clean"
)

marker_dir <- file.path(
  output_dir,
  "markers"
)

dir.create(
  checkpoint_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  marker_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


if (!file.exists(input_file)) {
  stop(
    "Input myeloid object not found: ",
    input_file
  )
}


## =========================================================
## 3. Utility function
## =========================================================

save_pdf <- function(
    filename,
    plot_object,
    width = 10,
    height = 8) {
  
  pdf(
    filename,
    width = width,
    height = height,
    useDingbats = FALSE
  )
  
  tryCatch(
    print(plot_object),
    finally = dev.off()
  )
}


get_present_markers <- function(
    object,
    marker_list,
    assay = DefaultAssay(object)) {
  
  available <- rownames(
    object[[assay]]
  )
  
  filtered <- lapply(
    marker_list,
    function(x) {
      intersect(
        x,
        available
      )
    }
  )
  
  filtered[lengths(filtered) > 0]
}


## =========================================================
## 4. Load original candidate-myeloid object
## =========================================================

message(
  "\n===== Loading candidate myeloid object ====="
)

myeloid <- readRDS(
  input_file
)

message(
  "Cells in candidate myeloid object: ",
  ncol(myeloid)
)

message(
  "Features: ",
  nrow(myeloid)
)


## Make sure identities correspond to the original
## myeloid clustering.

if (!"seurat_clusters" %in% colnames(myeloid@meta.data)) {
  stop(
    "seurat_clusters column is absent from the object."
  )
}

Idents(myeloid) <- "seurat_clusters"


original_clusters <- sort(
  unique(
    as.character(
      Idents(myeloid)
    )
  )
)

message(
  "Original candidate myeloid clusters: ",
  paste(
    original_clusters,
    collapse = ", "
  )
)


## =========================================================
## 5. Define contaminating clusters
## =========================================================
##
## Based on our marker review:
##
## 0, 9
##   T/NK contamination
##
## 12, 13
##   ciliated / airway epithelial
##
## 20
##   airway epithelial / secretory
##
## 4, 14, 16, 18, 24, 27
##   mitochondrial / low-quality populations
##
## Cluster 25:
##   mast-cell population
##   RETAINED at this stage because it represents a genuine
##   innate immune population.
##
## =========================================================

contaminant_clusters <- c(
  "0",
  "4",
  "9",
  "12",
  "13",
  "14",
  "16",
  "18",
  "20",
  "24",
  "27"
)


## Check that all requested clusters actually exist.

missing_contaminants <- setdiff(
  contaminant_clusters,
  original_clusters
)


if (length(missing_contaminants) > 0) {
  
  stop(
    "These contaminant clusters were not found in the object: ",
    paste(
      missing_contaminants,
      collapse = ", "
    )
  )
}


retained_clusters <- setdiff(
  original_clusters,
  contaminant_clusters
)


message(
  "\nClusters to REMOVE: ",
  paste(
    contaminant_clusters,
    collapse = ", "
  )
)


message(
  "Clusters to RETAIN: ",
  paste(
    retained_clusters,
    collapse = ", "
  )
)


## =========================================================
## 6. Record cluster sizes BEFORE filtering
## =========================================================

cluster_counts_before <- myeloid@meta.data |>
  mutate(
    original_myeloid_cluster =
      as.character(seurat_clusters)
  ) |>
  count(
    original_myeloid_cluster,
    name = "n_cells"
  ) |>
  mutate(
    decision = ifelse(
      original_myeloid_cluster %in%
        contaminant_clusters,
      "Remove",
      "Retain"
    )
  )


write.csv(
  cluster_counts_before,
  file.path(
    output_dir,
    "01_original_cluster_filtering_decisions.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 7. Preserve original cluster identity
## =========================================================

myeloid$original_myeloid_cluster <- as.character(
  Idents(myeloid)
)


## =========================================================
## 8. Remove contaminants
## =========================================================

cells_before <- ncol(
  myeloid
)


myeloid_clean <- subset(
  myeloid,
  idents = retained_clusters
)


cells_after <- ncol(
  myeloid_clean
)


cells_removed <- cells_before - cells_after


message(
  "\n===== Contaminant removal ====="
)

message(
  "Cells before filtering: ",
  cells_before
)

message(
  "Cells removed: ",
  cells_removed
)

message(
  "Cells retained: ",
  cells_after
)

message(
  "Percentage retained: ",
  round(
    100 *
      cells_after /
      cells_before,
    2
  ),
  "%"
)


if (cells_after == 0L) {
  stop(
    "No cells remain after contaminant removal."
  )
}


## =========================================================
## 9. Save cleaned object BEFORE reclustering
## =========================================================

saveRDS(
  myeloid_clean,
  file.path(
    checkpoint_dir,
    "01_clean_myeloid_before_reclustering.rds"
  )
)


## =========================================================
## 10. Cell representation by sample
## =========================================================

representation <- myeloid_clean@meta.data |>
  count(
    sample_id,
    original_myeloid_cluster,
    name = "n_cells"
  )


write.csv(
  representation,
  file.path(
    output_dir,
    "02_retained_cells_by_sample_original_cluster.csv"
  ),
  row.names = FALSE
)


sample_totals <- myeloid_clean@meta.data |>
  count(
    sample_id,
    name = "n_myeloid_cells"
  )


write.csv(
  sample_totals,
  file.path(
    output_dir,
    "03_clean_myeloid_cells_by_sample.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 11. Re-run dimensional reduction and clustering
##
## IMPORTANT:
## We intentionally do not force 17 clusters.
##
## resolution = 0.5 is retained initially so that biological
## structure can be inspected before changing resolution.
## =========================================================

recluster_checkpoint <- file.path(
  checkpoint_dir,
  "02_clean_myeloid_reclustered.rds"
)


if (file.exists(recluster_checkpoint)) {
  
  message(
    "\nLoading existing clean reclustering checkpoint."
  )
  
  myeloid_clean <- readRDS(
    recluster_checkpoint
  )
  
} else {
  
  message(
    "\n===== Reclustering cleaned myeloid cells ====="
  )
  
  
  DefaultAssay(
    myeloid_clean
  ) <- "SCT"
  
  
  ## Remove old dimensional reductions / graph structures.
  ##
  ## This ensures that the cleaned population is reclustered
  ## independently rather than using the geometry generated
  ## before contaminant removal.
  
  reductions_to_remove <- intersect(
    c(
      "pca",
      "umap",
      "tsne"
    ),
    names(
      myeloid_clean@reductions
    )
  )
  
  
  for (red in reductions_to_remove) {
    myeloid_clean@reductions[[red]] <- NULL
  }
  
  
  ## Remove old graph objects.
  
  if (length(myeloid_clean@graphs) > 0) {
    myeloid_clean@graphs <- list()
  }
  
  
  ## PCA
  
  message(
    "Running PCA..."
  )
  
  myeloid_clean <- RunPCA(
    myeloid_clean,
    assay = "SCT",
    npcs = 30,
    verbose = FALSE
  )
  
  
  ## Nearest-neighbour graph
  
  message(
    "Finding neighbours..."
  )
  
  myeloid_clean <- FindNeighbors(
    myeloid_clean,
    reduction = "pca",
    dims = 1:20,
    verbose = FALSE
  )
  
  
  ## Reclustering
  
  message(
    "Finding clusters..."
  )
  
  myeloid_clean <- FindClusters(
    myeloid_clean,
    resolution = 0.5,
    random.seed = 1234,
    verbose = FALSE
  )
  
  
  ## UMAP
  
  message(
    "Running UMAP..."
  )
  
  myeloid_clean <- RunUMAP(
    myeloid_clean,
    reduction = "pca",
    dims = 1:20,
    seed.use = 1234,
    verbose = FALSE
  )
  
  
  ## tSNE
  
  message(
    "Running tSNE..."
  )
  
  myeloid_clean <- RunTSNE(
    myeloid_clean,
    reduction = "pca",
    dims = 1:20,
    seed.use = 1234,
    check_duplicates = FALSE,
    verbose = FALSE
  )
  
  
  saveRDS(
    myeloid_clean,
    recluster_checkpoint
  )
}


## =========================================================
## 12. Report CLEAN cluster solution
## =========================================================

Idents(
  myeloid_clean
) <- "seurat_clusters"


clean_clusters <- levels(
  Idents(
    myeloid_clean
  )
)


message(
  "\n========================================"
)

message(
  "Clean innate/myeloid clusters generated: ",
  length(clean_clusters)
)

message(
  "Cluster IDs: ",
  paste(
    clean_clusters,
    collapse = ", "
  )
)

message(
  "========================================"
)


## =========================================================
## 13. Clean UMAP
## =========================================================

clean_umap <- DimPlot(
  myeloid_clean,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE,
  raster = TRUE
) +
  ggtitle(
    "Clean innate/myeloid clusters"
  )


save_pdf(
  file.path(
    output_dir,
    "04_clean_myeloid_UMAP.pdf"
  ),
  clean_umap,
  width = 13,
  height = 10
)


## =========================================================
## 14. Clean tSNE
## =========================================================

clean_tsne <- DimPlot(
  myeloid_clean,
  reduction = "tsne",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE,
  raster = TRUE
) +
  ggtitle(
    "Clean innate/myeloid clusters"
  )


save_pdf(
  file.path(
    output_dir,
    "05_clean_myeloid_tSNE.pdf"
  ),
  clean_tsne,
  width = 13,
  height = 10
)


## =========================================================
## 15. New cluster sizes
## =========================================================

clean_cluster_sizes <- myeloid_clean@meta.data |>
  count(
    seurat_clusters,
    name = "n_cells"
  ) |>
  arrange(
    as.numeric(
      as.character(
        seurat_clusters
      )
    )
  )


write.csv(
  clean_cluster_sizes,
  file.path(
    output_dir,
    "06_clean_cluster_sizes.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 16. Find markers for CLEAN clusters
## =========================================================

marker_file <- file.path(
  marker_dir,
  "07_clean_myeloid_cluster_markers.csv"
)


if (file.exists(marker_file)) {
  
  message(
    "\nLoading existing clean marker table."
  )
  
  clean_markers <- read.csv(
    marker_file,
    stringsAsFactors = FALSE
  )
  
} else {
  
  message(
    "\n===== Finding CLEAN myeloid cluster markers ====="
  )
  
  
  DefaultAssay(
    myeloid_clean
  ) <- "RNA"
  
  
  ## Required for merged Seurat v5 RNA layers.
  
  if (
    "JoinLayers" %in%
    getNamespaceExports(
      "SeuratObject"
    )
  ) {
    
    myeloid_clean <- JoinLayers(
      myeloid_clean,
      assay = "RNA"
    )
  }
  
  
  ## Generate log-normalised RNA expression for marker testing.
  
  myeloid_clean <- NormalizeData(
    myeloid_clean,
    assay = "RNA",
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
  )
  
  
  Idents(
    myeloid_clean
  ) <- "seurat_clusters"
  
  
  ## Keep marker testing sequential for memory safety.
  
  plan(
    sequential
  )
  
  
  clean_markers <- FindAllMarkers(
    object = myeloid_clean,
    assay = "RNA",
    only.pos = TRUE,
    min.pct = 0.20,
    logfc.threshold = 0.25,
    test.use = "wilcox",
    verbose = TRUE
  )
  
  
  write.csv(
    clean_markers,
    marker_file,
    row.names = FALSE
  )
}


## =========================================================
## 17. Top 30 markers per CLEAN cluster
## =========================================================

## Seurat versions may use avg_log2FC or avg_logFC.

fc_column <- if (
  "avg_log2FC" %in%
  colnames(clean_markers)
) {
  
  "avg_log2FC"
  
} else if (
  "avg_logFC" %in%
  colnames(clean_markers)
) {
  
  "avg_logFC"
  
} else {
  
  stop(
    "Could not identify the log-fold-change column ",
    "in the marker table."
  )
}


top30_markers <- clean_markers |>
  group_by(
    cluster
  ) |>
  arrange(
    desc(
      .data[[fc_column]]
    ),
    .by_group = TRUE
  ) |>
  slice_head(
    n = 30
  ) |>
  ungroup()


write.csv(
  top30_markers,
  file.path(
    marker_dir,
    "08_top30_markers_per_clean_cluster.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 18. Figure 6 / innate marker panel
##
## Expanded slightly to help identify residual contamination.
## =========================================================

figure6_markers <- list(
  
  `Macrophage core` = c(
    "CD163",
    "MRC1",
    "MARCO",
    "APOE",
    "C1QA",
    "C1QB",
    "C1QC"
  ),
  
  `Inflammatory myeloid` = c(
    "IL1B",
    "CXCL8",
    "S100A8",
    "S100A9",
    "CCL3"
  ),
  
  `IFN myeloid` = c(
    "IFI27",
    "ISG15",
    "IFI6",
    "IFIT3",
    "IFIT5",
    "CXCL10"
  ),
  
  `pDC` = c(
    "GZMB",
    "JCHAIN",
    "IRF7",
    "DERL3"
  ),
  
  `cDC1` = c(
    "CLEC9A",
    "FLT3",
    "BATF3",
    "XCR1"
  ),
  
  `cDC2/cDC3` = c(
    "FCER1A",
    "CD1C",
    "TMEM176A",
    "TMEM176B",
    "IDO1"
  ),
  
  `Mast cells` = c(
    "CPA3",
    "MS4A2",
    "KIT",
    "CMA1",
    "GATA2"
  ),
  
  `Proliferation` = c(
    "MKI67",
    "TOP2A",
    "STMN1"
  ),
  
  ## Negative-control markers.
  ## These help identify any residual contamination.
  
  `T/NK check` = c(
    "CD3D",
    "CD3E",
    "TRAC",
    "CD8A",
    "NKG7"
  ),
  
  `Epithelial check` = c(
    "EPCAM",
    "KRT8",
    "KRT18",
    "SCGB1A1",
    "AQP5"
  )
)


## =========================================================
## 19. Remove duplicated marker names
##
## A marker can occur in only one DotPlot group.
## =========================================================

seen_markers <- character(0)


figure6_markers_unique <- lapply(
  figure6_markers,
  function(x) {
    
    x <- x[
      !x %in% seen_markers
    ]
    
    seen_markers <<- c(
      seen_markers,
      x
    )
    
    x
  }
)


figure6_markers_unique <- figure6_markers_unique[
  lengths(
    figure6_markers_unique
  ) > 0
]


## =========================================================
## 20. Keep only markers actually present
## =========================================================

DefaultAssay(
  myeloid_clean
) <- "SCT"


figure6_markers_present <- get_present_markers(
  myeloid_clean,
  figure6_markers_unique,
  assay = "SCT"
)


message(
  "\nMarker groups retained for DotPlot: ",
  paste(
    names(
      figure6_markers_present
    ),
    collapse = ", "
  )
)


## =========================================================
## 21. CLEAN marker DotPlot
## =========================================================

clean_dotplot <- DotPlot(
  myeloid_clean,
  features = figure6_markers_present,
  assay = "SCT",
  group.by = "seurat_clusters"
) +
  RotatedAxis() +
  ggtitle(
    "Clean Figure 6 innate/myeloid marker validation"
  ) +
  theme(
    axis.text.x = element_text(
      size = 8
    ),
    axis.text.y = element_text(
      size = 9
    )
  )


save_pdf(
  file.path(
    output_dir,
    "09_clean_Figure6_marker_dotplot.pdf"
  ),
  clean_dotplot,
  width = 24,
  height = 11
)


## =========================================================
## 22. Save final CLEAN object
## =========================================================

saveRDS(
  myeloid_clean,
  file.path(
    checkpoint_dir,
    "03_clean_myeloid_with_markers.rds"
  )
)


saveRDS(
  myeloid_clean,
  file.path(
    "output",
    "NHP_Figure6A_clean_myeloid.rds"
  )
)


## =========================================================
## 23. Cell-level table
## =========================================================

cell_table <- myeloid_clean@meta.data |>
  tibble::rownames_to_column(
    "cell_barcode"
  ) |>
  select(
    cell_barcode,
    sample_id,
    original_myeloid_cluster,
    seurat_clusters,
    nCount_RNA,
    nFeature_RNA,
    percent.mt
  )


write.csv(
  cell_table,
  file.path(
    output_dir,
    "10_clean_myeloid_cell_annotations.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 24. Finish
## =========================================================

plan(
  sequential
)


message(
  "\n=================================================="
)

message(
  "CLEAN FIGURE 6A MYELOID PIPELINE COMPLETE"
)

message(
  "Original candidate-myeloid cells: ",
  cells_before
)

message(
  "Contaminating/low-quality cells removed: ",
  cells_removed
)

message(
  "Clean innate/myeloid cells retained: ",
  cells_after
)

message(
  "New clusters generated: ",
  length(
    levels(
      Idents(
        myeloid_clean
      )
    )
  )
)

message(
  "=================================================="
)

message(
  "Completed: ",
  Sys.time()
)


quit(
  save = "no",
  status = 0
)