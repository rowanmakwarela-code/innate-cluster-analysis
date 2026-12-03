############################################################
## 03_FinalFigure4A.R
##
## Purpose:
##   1. Load the lymphocyte-only clustered Seurat object.
##   2. Remove clearly non-lymphoid / low-quality clusters.
##   3. Retain the ten curated Figure 4A candidate clusters.
##   4. Recalculate PCA, UMAP and t-SNE on cleaned cells
##      without reclustering.
##   5. Generate focused CD8/NK validation outputs for
##      clusters 3, 5 and 9.
##   6. Apply the finalized CD8/NK subtype mapping.
##   7. Apply all ten Figure 4A labels and save final outputs.
##
## Finalized CD8/NK assignments:
##   cluster 3 = CD8a+/NK
##   cluster 5 = CD8b+/NK
##   cluster 9 = CD8ab+/NK
##
## Note:
##   Cluster 5 is retained as the best available inferred
##   CD8b+/NK match. CD8B itself is absent from the RNA
##   feature set, so this assignment is lower-confidence and
##   should be documented as an inferred transcriptional match.
##
## Expected project root:
##   ~/projects/nhp_work
############################################################


## =========================================================
## 0. Packages
## =========================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(tibble)
  library(future)
})

set.seed(1234)

options(
  stringsAsFactors = FALSE,
  future.globals.maxSize = 20 * 1024^3,
  error = function() {
    message("\n========== FATAL R ERROR ==========")
    traceback(2)
    message("===================================\n")
    quit(save = "no", status = 1)
  }
)

message("Final Figure 4A workflow started: ", Sys.time())
message("Working directory: ", getwd())


## =========================================================
## 1. User configuration
## =========================================================

input_object_file <- file.path(
  "checkpoints",
  "figure4A",
  "06_lymphoid_clustered.rds"
)

output_dir <- file.path(
  "output",
  "figure4A_final"
)

plot_dir <- file.path(
  output_dir,
  "plots"
)

marker_dir <- file.path(
  output_dir,
  "markers"
)

checkpoint_dir <- file.path(
  "checkpoints",
  "figure4A_final"
)


## Clusters identified as non-lymphoid or low-information.
clusters_to_exclude <- c(
  "2",   # macrophage-like
  "4",   # inflammatory / IDO1+ myeloid-like
  "6",   # epithelial
  "7",   # mitochondrial / low-information
  "12",  # inflammatory macrophage-like
  "14"   # mitochondrial / inflammatory low-quality
)


## Ten retained numeric clusters.
clusters_to_retain <- c(
  "0",
  "1",
  "3",
  "5",
  "8",
  "9",
  "10",
  "11",
  "13",
  "15"
)


## Known Figure 4A assignments supported by current markers.
known_cluster_map <- c(
  "0"  = "CD4+ T cells-1",
  "1"  = "T cell doublets",
  "8"  = "B cells",
  "10" = "Proliferative T cells",
  "11" = "gamma-delta T cells",
  "13" = "IFN responsive T cells",
  "15" = "CD4+ T cells-2"
)


## Clusters requiring focused CD8/NK subtype review.
cd8_nk_clusters <- c(
  "3",
  "5",
  "9"
)


## ---------------------------------------------------------
## Finalized CD8/NK subtype mapping
##
## These assignments were selected after RNA-based review of
## all 16 lymphocyte clusters, focused marker inspection, and
## candidate ranking. Cluster 5 is the lower-confidence
## inferred CD8b+/NK assignment because CD8B is absent from
## the RNA feature set.
## ---------------------------------------------------------

cd8_nk_cluster_map <- c(
  "3" = "CD8a+/NK",
  "5" = "CD8b+/NK",
  "9" = "CD8ab+/NK"
)


## Dimensional-reduction settings for the cleaned object.
npcs <- 30L
dims_to_use <- 1:20

## Parallel workers are used only for dimensional reduction.
n_workers <- suppressWarnings(
  as.integer(
    Sys.getenv(
      "SLURM_CPUS_PER_TASK",
      unset = "1"
    )
  )
)

if (is.na(n_workers) || n_workers < 1L) {
  n_workers <- 1L
}


## =========================================================
## 2. Directories and input validation
## =========================================================

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  plot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  marker_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  checkpoint_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(input_object_file)) {
  stop(
    "Input lymphocyte object was not found: ",
    input_object_file
  )
}


## =========================================================
## 3. Helper functions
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


configure_parallel_plan <- function(workers) {
  
  if (.Platform$OS.type == "unix" && workers > 1L) {
    plan(
      multicore,
      workers = workers
    )
  } else {
    plan(sequential)
  }
}


join_rna_layers_if_needed <- function(object) {
  
  DefaultAssay(object) <- "RNA"
  
  if (
    "Layers" %in%
    getNamespaceExports("SeuratObject")
  ) {
    
    count_layers <- Layers(
      object[["RNA"]],
      search = "^counts"
    )
    
    if (length(count_layers) > 1L) {
      object <- JoinLayers(
        object,
        assay = "RNA"
      )
    }
  }
  
  object
}


run_pairwise_marker_test <- function(
    object,
    ident_1,
    ident_2,
    output_file) {
  
  marker_result <- FindMarkers(
    object = object,
    ident.1 = ident_1,
    ident.2 = ident_2,
    assay = "RNA",
    slot = "data",
    test.use = "wilcox",
    min.pct = 0.10,
    logfc.threshold = 0.10,
    only.pos = FALSE,
    densify = FALSE,
    verbose = TRUE
  )
  
  marker_result$gene <- rownames(
    marker_result
  )
  
  marker_result$comparison <- paste0(
    ident_1,
    "_vs_",
    ident_2
  )
  
  marker_result <- marker_result |>
    relocate(
      gene,
      comparison
    )
  
  write.csv(
    marker_result,
    output_file,
    row.names = FALSE
  )
  
  marker_result
}


## =========================================================
## 4. Load and validate lymphocyte object
## =========================================================

lymphoid <- readRDS(
  input_object_file
)

if (!("seurat_clusters" %in% colnames(lymphoid@meta.data))) {
  stop(
    "The object does not contain seurat_clusters metadata."
  )
}

available_clusters <- sort(
  unique(
    as.character(
      lymphoid$seurat_clusters
    )
  )
)

message(
  "Available clusters: ",
  paste(available_clusters, collapse = ", ")
)

unknown_retain_clusters <- setdiff(
  clusters_to_retain,
  available_clusters
)

if (length(unknown_retain_clusters) > 0L) {
  stop(
    "These retained clusters are absent from the object: ",
    paste(unknown_retain_clusters, collapse = ", ")
  )
}

unknown_exclude_clusters <- setdiff(
  clusters_to_exclude,
  available_clusters
)

if (length(unknown_exclude_clusters) > 0L) {
  warning(
    "These exclusion clusters are absent from the object: ",
    paste(unknown_exclude_clusters, collapse = ", ")
  )
}

overlap_clusters <- intersect(
  clusters_to_retain,
  clusters_to_exclude
)

if (length(overlap_clusters) > 0L) {
  stop(
    "The retain and exclusion lists overlap: ",
    paste(overlap_clusters, collapse = ", ")
  )
}

if (length(clusters_to_retain) != 10L) {
  stop(
    "Exactly ten clusters must be retained. Current number: ",
    length(clusters_to_retain)
  )
}

Idents(lymphoid) <- "seurat_clusters"


## =========================================================
## 5. Create cleaned ten-cluster object
## =========================================================

cleaned_checkpoint <- file.path(
  checkpoint_dir,
  "01_cleaned_ten_clusters.rds"
)

if (file.exists(cleaned_checkpoint)) {
  
  message(
    "Loading cleaned ten-cluster checkpoint: ",
    cleaned_checkpoint
  )
  
  cleaned <- readRDS(
    cleaned_checkpoint
  )
  
} else {
  
  cleaned <- subset(
    lymphoid,
    idents = clusters_to_retain
  )
  
  cleaned$original_numeric_cluster <- as.character(
    cleaned$seurat_clusters
  )
  
  cleaned$curation_status <- "Retained for Figure 4A"
  
  saveRDS(
    cleaned,
    cleaned_checkpoint,
    compress = FALSE
  )
}

message(
  "Cleaned object: ",
  nrow(cleaned),
  " genes x ",
  ncol(cleaned),
  " cells"
)

cleaned_cluster_counts <- cleaned@meta.data |>
  count(
    original_numeric_cluster,
    name = "n_cells"
  ) |>
  mutate(
    cluster_order = as.integer(
      original_numeric_cluster
    )
  ) |>
  arrange(cluster_order) |>
  select(-cluster_order)

write.csv(
  cleaned_cluster_counts,
  file.path(
    output_dir,
    "cleaned_cluster_cell_counts.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 6. Recalculate PCA, UMAP and t-SNE without reclustering
## =========================================================

reduced_checkpoint <- file.path(
  checkpoint_dir,
  "02_cleaned_reduced.rds"
)

if (file.exists(reduced_checkpoint)) {
  
  message(
    "Loading cleaned reduction checkpoint: ",
    reduced_checkpoint
  )
  
  cleaned <- readRDS(
    reduced_checkpoint
  )
  
} else {
  
  DefaultAssay(cleaned) <- "SCT"
  
  scaled_features <- rownames(
    GetAssayData(
      cleaned,
      assay = "SCT",
      layer = "scale.data"
    )
  )
  
  pca_features <- intersect(
    VariableFeatures(cleaned),
    scaled_features
  )
  
  if (length(pca_features) < 100L) {
    warning(
      "Fewer than 100 variable features were found in scale.data. ",
      "Using all scaled SCT features for PCA."
    )
    
    pca_features <- scaled_features
  }
  
  if (length(pca_features) == 0L) {
    stop(
      "No scaled SCT features are available for PCA."
    )
  }
  
  configure_parallel_plan(
    n_workers
  )
  
  cleaned <- RunPCA(
    object = cleaned,
    assay = "SCT",
    features = pca_features,
    npcs = npcs,
    reduction.name = "pca.cleaned",
    reduction.key = "PCclean_",
    seed.use = 1234,
    verbose = TRUE
  )
  
  cleaned <- RunUMAP(
    object = cleaned,
    reduction = "pca.cleaned",
    dims = dims_to_use,
    reduction.name = "umap.cleaned",
    reduction.key = "UMAPclean_",
    seed.use = 1234,
    verbose = TRUE
  )
  
  cleaned <- RunTSNE(
    object = cleaned,
    reduction = "pca.cleaned",
    dims = dims_to_use,
    reduction.name = "tsne.cleaned",
    reduction.key = "tSNEclean_",
    seed.use = 1234,
    check_duplicates = FALSE,
    verbose = TRUE
  )
  
  plan(sequential)
  
  saveRDS(
    cleaned,
    reduced_checkpoint,
    compress = FALSE
  )
}

Idents(cleaned) <- "original_numeric_cluster"


## =========================================================
## 7. Cleaned numeric-cluster plots
## =========================================================

numeric_umap <- DimPlot(
  object = cleaned,
  reduction = "umap.cleaned",
  group.by = "original_numeric_cluster",
  label = TRUE,
  repel = TRUE,
  raster = TRUE
) +
  labs(
    title = "Cleaned Figure 4A candidate clusters",
    subtitle = "Ten retained numeric clusters"
  )

save_pdf(
  file.path(
    plot_dir,
    "01_cleaned_numeric_UMAP.pdf"
  ),
  numeric_umap,
  width = 11,
  height = 9
)

numeric_tsne <- DimPlot(
  object = cleaned,
  reduction = "tsne.cleaned",
  group.by = "original_numeric_cluster",
  label = TRUE,
  repel = TRUE,
  raster = TRUE
) +
  labs(
    title = "Cleaned Figure 4A candidate clusters",
    subtitle = "Ten retained numeric clusters"
  )

save_pdf(
  file.path(
    plot_dir,
    "02_cleaned_numeric_tSNE.pdf"
  ),
  numeric_tsne,
  width = 11,
  height = 9
)


## =========================================================
## 8. Focused CD8/NK subtype validation
## =========================================================

cd8_review <- subset(
  cleaned,
  idents = cd8_nk_clusters
)

DefaultAssay(cd8_review) <- "SCT"

cd8_nk_marker_panel <- list(
  
  `T-cell identity` = c(
    "CD3D",
    "CD3E",
    "CD3G",
    "TRAC",
    "CD247",
    "LCK"
  ),
  
  `CD8 coreceptors` = c(
    "CD8A",
    "CD8B"
  ),
  
  `Early cytotoxic / memory` = c(
    "GZMA",
    "GZMK",
    "CST7",
    "CTSW"
  ),
  
  `Terminal cytotoxic / NK` = c(
    "NKG7",
    "GNLY",
    "KLRD1",
    "KLRK1",
    "GZMB",
    "PRF1"
  ),
  
  `NK receptor / signaling` = c(
    "HCST",
    "TYROBP",
    "FCER1G",
    "IL2RB",
    "KLRC1",
    "KLRC2"
  ),
  
  `Activation / trafficking` = c(
    "CD69",
    "CXCR3",
    "CCL5",
    "XCL1",
    "XCL2"
  )
)

available_sct_features <- rownames(
  cd8_review[["SCT"]]
)

cd8_nk_marker_panel <- lapply(
  cd8_nk_marker_panel,
  function(marker_vector) {
    intersect(
      marker_vector,
      available_sct_features
    )
  }
)

cd8_nk_marker_panel <- cd8_nk_marker_panel[
  lengths(cd8_nk_marker_panel) > 0L
]

## Remove genes repeated across groups to prevent DotPlot errors.
genes_seen <- character(0)

cd8_nk_marker_panel <- lapply(
  cd8_nk_marker_panel,
  function(marker_vector) {
    
    marker_vector <- unique(
      marker_vector
    )
    
    keep_markers <- marker_vector[
      !marker_vector %in% genes_seen
    ]
    
    genes_seen <<- c(
      genes_seen,
      keep_markers
    )
    
    keep_markers
  }
)

cd8_nk_marker_panel <- cd8_nk_marker_panel[
  lengths(cd8_nk_marker_panel) > 0L
]

cd8_dotplot <- DotPlot(
  object = cd8_review,
  features = cd8_nk_marker_panel,
  assay = "SCT",
  group.by = "original_numeric_cluster",
  dot.scale = 7
) +
  RotatedAxis() +
  labs(
    title = "Focused CD8/NK subtype validation",
    subtitle = "Numeric clusters 3, 5 and 9",
    x = "Marker",
    y = "Numeric cluster"
  )

save_pdf(
  file.path(
    plot_dir,
    "03_CD8_NK_subtype_validation.pdf"
  ),
  cd8_dotplot,
  width = 17,
  height = 6
)


## =========================================================
## 9. Pairwise CD8/NK marker comparisons
## =========================================================

pairwise_checkpoint <- file.path(
  checkpoint_dir,
  "03_cd8_nk_pairwise_markers.rds"
)

if (file.exists(pairwise_checkpoint)) {
  
  message(
    "Loading existing CD8/NK pairwise marker results."
  )
  
  pairwise_cd8_markers <- readRDS(
    pairwise_checkpoint
  )
  
} else {
  
  ## Use sequential processing to avoid exporting a large object.
  plan(sequential)
  
  cd8_de_object <- join_rna_layers_if_needed(
    cd8_review
  )
  
  cd8_de_object <- NormalizeData(
    object = cd8_de_object,
    assay = "RNA",
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = TRUE
  )
  
  Idents(cd8_de_object) <- "original_numeric_cluster"
  
  pairwise_cd8_markers <- list(
    
    cluster3_vs_5 = run_pairwise_marker_test(
      object = cd8_de_object,
      ident_1 = "3",
      ident_2 = "5",
      output_file = file.path(
        marker_dir,
        "CD8_cluster3_vs_5.csv"
      )
    ),
    
    cluster3_vs_9 = run_pairwise_marker_test(
      object = cd8_de_object,
      ident_1 = "3",
      ident_2 = "9",
      output_file = file.path(
        marker_dir,
        "CD8_cluster3_vs_9.csv"
      )
    ),
    
    cluster5_vs_9 = run_pairwise_marker_test(
      object = cd8_de_object,
      ident_1 = "5",
      ident_2 = "9",
      output_file = file.path(
        marker_dir,
        "CD8_cluster5_vs_9.csv"
      )
    )
  )
  
  saveRDS(
    pairwise_cd8_markers,
    pairwise_checkpoint,
    compress = FALSE
  )
  
  rm(cd8_de_object)
  invisible(gc())
}


## =========================================================
## 10. Export current annotation template
## =========================================================

annotation_template <- data.frame(
  numeric_cluster = clusters_to_retain,
  current_assignment = unname(
    known_cluster_map[
      clusters_to_retain
    ]
  ),
  stringsAsFactors = FALSE
)

annotation_template$current_assignment[
  annotation_template$numeric_cluster %in%
    cd8_nk_clusters
] <- NA_character_

annotation_template$review_status <- ifelse(
  annotation_template$numeric_cluster %in%
    cd8_nk_clusters,
  "Resolve using focused CD8/NK outputs",
  "Provisionally assigned"
)

write.csv(
  annotation_template,
  file.path(
    output_dir,
    "Figure4A_annotation_template.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 11. Stop after CD8/NK review when mapping is absent
## =========================================================

if (
  is.null(cd8_nk_cluster_map) ||
  length(cd8_nk_cluster_map) == 0L
) {
  
  message(
    "\n====================================================\n",
    "CLEANED TEN-CLUSTER OBJECT AND CD8/NK REVIEW COMPLETE.\n\n",
    "Inspect:\n",
    file.path(
      plot_dir,
      "03_CD8_NK_subtype_validation.pdf"
    ),
    "\n",
    file.path(
      marker_dir,
      "CD8_cluster3_vs_5.csv"
    ),
    "\n",
    file.path(
      marker_dir,
      "CD8_cluster3_vs_9.csv"
    ),
    "\n",
    file.path(
      marker_dir,
      "CD8_cluster5_vs_9.csv"
    ),
    "\n\nAssign clusters 3, 5 and 9 exactly once to:\n",
    "  CD8a+/NK\n",
    "  CD8b+/NK\n",
    "  CD8ab+/NK\n\n",
    "Then enter that named vector in cd8_nk_cluster_map ",
    "and rerun this script.\n",
    "===================================================="
  )
  
  plan(sequential)
  
  quit(
    save = "no",
    status = 0
  )
}


## =========================================================
## 12. Validate CD8/NK mapping
## =========================================================

expected_cd8_labels <- c(
  "CD8a+/NK",
  "CD8b+/NK",
  "CD8ab+/NK"
)

if (is.null(names(cd8_nk_cluster_map))) {
  stop(
    "cd8_nk_cluster_map must be a named character vector."
  )
}

missing_cd8_clusters <- setdiff(
  cd8_nk_clusters,
  names(cd8_nk_cluster_map)
)

extra_cd8_clusters <- setdiff(
  names(cd8_nk_cluster_map),
  cd8_nk_clusters
)

if (length(missing_cd8_clusters) > 0L) {
  stop(
    "CD8/NK mapping is missing clusters: ",
    paste(missing_cd8_clusters, collapse = ", ")
  )
}

if (length(extra_cd8_clusters) > 0L) {
  stop(
    "CD8/NK mapping contains unexpected clusters: ",
    paste(extra_cd8_clusters, collapse = ", ")
  )
}

missing_cd8_labels <- setdiff(
  expected_cd8_labels,
  unname(cd8_nk_cluster_map)
)

unexpected_cd8_labels <- setdiff(
  unname(cd8_nk_cluster_map),
  expected_cd8_labels
)

if (length(missing_cd8_labels) > 0L) {
  stop(
    "CD8/NK mapping is missing labels: ",
    paste(missing_cd8_labels, collapse = ", ")
  )
}

if (length(unexpected_cd8_labels) > 0L) {
  stop(
    "CD8/NK mapping contains unsupported labels: ",
    paste(unexpected_cd8_labels, collapse = ", ")
  )
}

if (anyDuplicated(unname(cd8_nk_cluster_map))) {
  stop(
    "Each CD8/NK label must be used exactly once."
  )
}


## =========================================================
## 13. Construct and apply final ten-label mapping
## =========================================================

final_cluster_map <- c(
  known_cluster_map,
  cd8_nk_cluster_map
)

missing_final_clusters <- setdiff(
  clusters_to_retain,
  names(final_cluster_map)
)

extra_final_clusters <- setdiff(
  names(final_cluster_map),
  clusters_to_retain
)

if (length(missing_final_clusters) > 0L) {
  stop(
    "Final mapping is missing clusters: ",
    paste(missing_final_clusters, collapse = ", ")
  )
}

if (length(extra_final_clusters) > 0L) {
  stop(
    "Final mapping contains unexpected clusters: ",
    paste(extra_final_clusters, collapse = ", ")
  )
}

figure4_celltype_order <- c(
  "CD4+ T cells-1",
  "CD8a+/NK",
  "CD8b+/NK",
  "CD4+ T cells-2",
  "CD8ab+/NK",
  "T cell doublets",
  "Proliferative T cells",
  "B cells",
  "gamma-delta T cells",
  "IFN responsive T cells"
)

missing_figure4_labels <- setdiff(
  figure4_celltype_order,
  unname(final_cluster_map)
)

unexpected_figure4_labels <- setdiff(
  unname(final_cluster_map),
  figure4_celltype_order
)

if (length(missing_figure4_labels) > 0L) {
  stop(
    "Final mapping is missing Figure 4A labels: ",
    paste(missing_figure4_labels, collapse = ", ")
  )
}

if (length(unexpected_figure4_labels) > 0L) {
  stop(
    "Final mapping contains unsupported labels: ",
    paste(unexpected_figure4_labels, collapse = ", ")
  )
}

if (anyDuplicated(unname(final_cluster_map))) {
  stop(
    "Each of the ten Figure 4A labels must be used exactly once."
  )
}

cleaned$cell_type <- unname(
  final_cluster_map[
    cleaned$original_numeric_cluster
  ]
)

if (anyNA(cleaned$cell_type)) {
  stop(
    "At least one retained cell received an NA cell-type label."
  )
}

cleaned$cell_type <- factor(
  cleaned$cell_type,
  levels = figure4_celltype_order
)

## Preserve annotation confidence in metadata.
cleaned$annotation_confidence <- "high"
cleaned$annotation_confidence[
  cleaned$original_numeric_cluster == "5"
] <- "lower-confidence inferred CD8b+/NK"

Idents(cleaned) <- "cell_type"


## =========================================================
## 14. Final annotated plots
## =========================================================

final_umap <- DimPlot(
  object = cleaned,
  reduction = "umap.cleaned",
  group.by = "cell_type",
  label = TRUE,
  repel = TRUE,
  label.size = 3,
  raster = TRUE
) +
  labs(
    title = "Figure 4A lymphocyte populations"
  )

save_pdf(
  file.path(
    plot_dir,
    "04_Figure4A_final_UMAP.pdf"
  ),
  final_umap,
  width = 14,
  height = 10
)

final_tsne <- DimPlot(
  object = cleaned,
  reduction = "tsne.cleaned",
  group.by = "cell_type",
  label = TRUE,
  repel = TRUE,
  label.size = 3,
  raster = TRUE
) +
  labs(
    title = "Figure 4A lymphocyte populations"
  )

save_pdf(
  file.path(
    plot_dir,
    "05_Figure4A_final_tSNE.pdf"
  ),
  final_tsne,
  width = 14,
  height = 10
)


## =========================================================
## 15. Final marker-validation dot plot
## =========================================================

final_marker_panel <- list(
  
  `Pan-T` = c(
    "CD3D",
    "CD3E",
    "TRAC",
    "CD247",
    "LCK"
  ),
  
  `CD4 states` = c(
    "CD4",
    "IL7R",
    "LTB",
    "KLRB1",
    "HOPX",
    "S100A4"
  ),
  
  `CD8/NK states` = c(
    "CD8A",
    "CD8B",
    "GZMA",
    "GZMK",
    "NKG7",
    "KLRD1",
    "GZMB",
    "PRF1"
  ),
  
  `Regulatory / activated` = c(
    "FOXP3",
    "IL2RA",
    "CTLA4",
    "TIGIT",
    "TNFRSF4",
    "TNFRSF18"
  ),
  
  `Gamma-delta` = c(
    "TRDC",
    "TRGC1",
    "TRGC2"
  ),
  
  `B-cell` = c(
    "MS4A1",
    "CD19",
    "CD79A",
    "CD79B",
    "BANK1",
    "IGHM"
  ),
  
  `Proliferation` = c(
    "MKI67",
    "TOP2A",
    "STMN1",
    "UBE2C"
  ),
  
  `IFN response` = c(
    "ISG15",
    "IFI6",
    "IFI27",
    "IFIT3",
    "MX1",
    "MX2"
  )
)

available_final_features <- rownames(
  cleaned[["SCT"]]
)

final_marker_panel <- lapply(
  final_marker_panel,
  function(marker_vector) {
    intersect(
      marker_vector,
      available_final_features
    )
  }
)

final_marker_panel <- final_marker_panel[
  lengths(final_marker_panel) > 0L
]

## Remove duplicated genes across groups.
genes_seen <- character(0)

final_marker_panel <- lapply(
  final_marker_panel,
  function(marker_vector) {
    
    marker_vector <- unique(
      marker_vector
    )
    
    retained_markers <- marker_vector[
      !marker_vector %in% genes_seen
    ]
    
    genes_seen <<- c(
      genes_seen,
      retained_markers
    )
    
    retained_markers
  }
)

final_marker_panel <- final_marker_panel[
  lengths(final_marker_panel) > 0L
]

final_dotplot <- DotPlot(
  object = cleaned,
  features = final_marker_panel,
  assay = "SCT",
  group.by = "cell_type",
  dot.scale = 7
) +
  RotatedAxis() +
  labs(
    title = "Figure 4A final marker validation",
    x = "Marker",
    y = "Cell type"
  )

save_pdf(
  file.path(
    plot_dir,
    "06_Figure4A_final_marker_dotplot.pdf"
  ),
  final_dotplot,
  width = 20,
  height = 9
)


## =========================================================
## 16. Save final annotation tables and object
## =========================================================

final_annotation_table <- data.frame(
  numeric_cluster = names(final_cluster_map),
  cell_type = unname(final_cluster_map),
  annotation_confidence = ifelse(
    names(final_cluster_map) == "5",
    "lower-confidence inferred CD8b+/NK",
    "high"
  ),
  stringsAsFactors = FALSE
) |>
  mutate(
    cluster_order = as.integer(
      numeric_cluster
    )
  ) |>
  arrange(cluster_order) |>
  select(-cluster_order)

write.csv(
  final_annotation_table,
  file.path(
    output_dir,
    "Figure4A_final_cluster_annotation.csv"
  ),
  row.names = FALSE
)

final_cell_counts <- cleaned@meta.data |>
  count(
    original_numeric_cluster,
    cell_type,
    name = "n_cells"
  )

write.csv(
  final_cell_counts,
  file.path(
    output_dir,
    "Figure4A_final_cell_counts.csv"
  ),
  row.names = FALSE
)

final_metadata <- cleaned@meta.data |>
  rownames_to_column(
    "cell_barcode"
  )

write.csv(
  final_metadata,
  file.path(
    output_dir,
    "Figure4A_final_cell_metadata.csv"
  ),
  row.names = FALSE
)

saveRDS(
  cleaned,
  file.path(
    output_dir,
    "NHP_Figure4A_final_annotated.rds"
  ),
  compress = FALSE
)

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    output_dir,
    "Figure4A_final_sessionInfo.txt"
  )
)

plan(sequential)

message(
  "Final Figure 4A workflow completed successfully: ",
  Sys.time()
)

quit(
  save = "no",
  status = 0
)
