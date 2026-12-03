############################################################
## NHP BAL Figure 4A lymphocyte scRNA-seq pipeline
##
## Workflow:
##   1. Read and merge all BAL 10X matrices
##   2. QC filtering
##   3. Broad BAL SCTransform and clustering
##   4. Identify broad lymphocyte-rich clusters
##   5. Subset lymphocytes
##   6. Re-run SCTransform and clustering on lymphocytes
##   7. Validate Figure 4 markers
##   8. Assign Figure 4A biological identities
##   9. Pseudobulk aggregation: sample × cell type
##  10. edgeR pseudobulk differential expression
##
## The script is intentionally checkpointed and stops at two
## biological-review stages:
##
##   A. broad lymphocyte-cluster selection
##   B. Figure 4 cluster-to-cell-type mapping
############################################################


## =========================================================
## 0. Packages
## =========================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(glmGamPoi)
  library(future)
  library(Matrix)
  library(edgeR)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})


## =========================================================
## 1. USER CONFIGURATION
## =========================================================

## Project paths are relative to:
## ~/projects/nhp_work
data_dir <- "data/GSM8666381"

checkpoint_dir <- "checkpoints/figure4A"
plot_dir <- "output/plots/figure4A"
pseudobulk_dir <- "output/pseudobulk/figure4A"
metadata_file <- "data/sample_metadata.csv"


## ---------------------------------------------------------
## STAGE A: broad lymphocyte-cluster selection
##
## FIRST RUN:
## Leave as NULL. The pipeline will create:
##
## output/plots/figure4A/
##   04_broad_lineage_dotplot.pdf
##   05_broad_cluster_markers.csv
##   06_broad_UMAP_numeric_clusters.pdf
##
## Inspect these outputs and enter the broad clusters clearly
## representing T cells, NK cells and B cells.
##
## Example only:
## lymphoid_broad_clusters <- c("0", "3", "7", "11")
## ---------------------------------------------------------

#lymphoid_broad_clusters <- NULL # for first run

lymphoid_broad_clusters <- c(
  "0",
  "2",
  "8",
  "15",
  "16",
  "27"
) # for 2nd run

## ---------------------------------------------------------
## STAGE B: Figure 4A cluster annotation
##
## After obtaining a lymphocyte-only clustering, inspect:
##
## output/plots/figure4A/
##   09_lymphocyte_marker_dotplot_numeric.pdf
##   10_lymphocyte_UMAP_numeric.pdf
##   11_lymphocyte_tSNE_numeric.pdf
##   12_lymphocyte_cluster_markers.csv
##
## Then map YOUR numeric clusters to the published identities.
##
## Cluster numbers in your analysis are not automatically the
## same as C0-C9 in the paper.
##
## Example structure only:
##
## figure4_cluster_map <- c(
   # "0" = "CD4+ T cells-1",
   # "3" = "CD8a+/NK",
   # "5" = "CD8b+/NK",
   # "15" = "CD4+ T cells-2",
   # "9" = "CD8ab+/NK",
   # "1" = "T cell doublets",
   # "10" = "Proliferative T cells",
   # "8" = "B cells",
   # "11" = "gamma-delta T cells",
   # "13" = "IFN responsive T cells"
## ) # I have biologically validated these clusters.
##
## FIRST LYMPHOCYTE RUN:
## Leave as NULL.
## ---------------------------------------------------------

figure4_cluster_map <- NULL


## ---------------------------------------------------------
## Clustering parameters
## ---------------------------------------------------------

broad_npcs <- 30L
broad_dims <- 1:20
broad_resolution <- 0.25

lymphocyte_npcs <- 30L
lymphocyte_dims <- 1:20
lymphocyte_resolution <- 0.30


## ---------------------------------------------------------
## QC thresholds
## ---------------------------------------------------------

minimum_features <- 200
maximum_features <- 2500
maximum_percent_mt <- 5


## ---------------------------------------------------------
## edgeR settings
## ---------------------------------------------------------

reference_group <- "BCG"

minimum_cells_per_pseudobulk <- 10L
minimum_samples_per_group <- 2L

## Marker-discovery memory controls.
broad_marker_max_cells_per_cluster <- 1500L
lymphocyte_marker_max_cells_per_cluster <- 3000L


## =========================================================
## 2. Global settings
## =========================================================

set.seed(1234)

options(
  stringsAsFactors = FALSE,
  future.globals.maxSize = 20 * 1024^3,
  future.rng.onMisuse = "ignore",
  error = function() {
    message("\n========== FATAL R ERROR ==========")
    traceback(2)
    message("===================================\n")
    quit(save = "no", status = 1)
  }
)

message("Pipeline started: ", Sys.time())
message("Working directory: ", getwd())


## =========================================================
## 3. Create output directories
## =========================================================

dir.create(
  checkpoint_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  plot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  pseudobulk_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!dir.exists(data_dir)) {
  stop(
    "Data directory does not exist: ",
    normalizePath(data_dir, mustWork = FALSE)
  )
}


## =========================================================
## 4. Configure parallel processing
## =========================================================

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

message("Allocated workers: ", n_workers)
message("Broad clustering resolution: ", broad_resolution)

if (.Platform$OS.type == "unix" && n_workers > 1L) {
  plan(
    multicore,
    workers = n_workers
  )
} else {
  plan(sequential)
}


## =========================================================
## 5. Helper functions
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


filter_marker_list <- function(
    object,
    marker_list,
    assay = DefaultAssay(object)) {
  
  available_features <- rownames(object[[assay]])
  
  filtered <- lapply(
    marker_list,
    function(x) {
      intersect(x, available_features)
    }
  )
  
  filtered[lengths(filtered) > 0L]
}


escape_regex <- function(x) {
  
  gsub(
    "([][{}()+*^$|\\\\?.])",
    "\\\\\\1",
    x
  )
}


get_raw_count_assay <- function(object) {
  
  DefaultAssay(object) <- "RNA"
  
  if (
    "JoinLayers" %in%
    getNamespaceExports("SeuratObject")
  ) {
    
    object <- JoinLayers(
      object,
      assay = "RNA"
    )
  }
  
  object
}


## =========================================================


restore_parallel_plan <- function(workers) {
  if (.Platform$OS.type == "unix" && workers > 1L) {
    plan(multicore, workers = workers)
  } else {
    plan(sequential)
  }
}


downsample_by_identity <- function(
    object,
    max_cells_per_identity,
    seed = 1234) {
  
  if (
    is.null(max_cells_per_identity) ||
    max_cells_per_identity < 1L
  ) {
    return(object)
  }
  
  set.seed(seed)
  identity_levels <- levels(Idents(object))
  
  selected_cells <- unlist(
    lapply(
      identity_levels,
      function(identity_name) {
        identity_cells <- WhichCells(
          object,
          idents = identity_name
        )
        
        if (length(identity_cells) > max_cells_per_identity) {
          sample(
            identity_cells,
            size = max_cells_per_identity,
            replace = FALSE
          )
        } else {
          identity_cells
        }
      }
    ),
    use.names = FALSE
  )
  
  subset(
    object,
    cells = selected_cells
  )
}


aggregate_sparse_counts <- function(
    object,
    group_column,
    assay = "RNA") {
  
  if (!(group_column %in% colnames(object@meta.data))) {
    stop(
      "Grouping column was not found in object metadata: ",
      group_column
    )
  }
  
  DefaultAssay(object) <- assay
  
  if ("Layers" %in% getNamespaceExports("SeuratObject")) {
    count_layers <- Layers(
      object[[assay]],
      search = "^counts"
    )
    
    if (length(count_layers) > 1L) {
      object <- JoinLayers(
        object,
        assay = assay
      )
    }
  }
  
  count_matrix <- GetAssayData(
    object,
    assay = assay,
    layer = "counts"
  )
  
  if (!inherits(count_matrix, "sparseMatrix")) {
    count_matrix <- as(
      count_matrix,
      "dgCMatrix"
    )
  }
  
  groups <- as.character(
    object@meta.data[
      colnames(count_matrix),
      group_column
    ]
  )
  
  if (anyNA(groups) || any(!nzchar(groups))) {
    stop(
      "The pseudobulk grouping variable contains missing or empty values."
    )
  }
  
  group_levels <- unique(groups)
  group_factor <- factor(
    groups,
    levels = group_levels
  )
  
  aggregation_matrix <- sparseMatrix(
    i = seq_along(group_factor),
    j = as.integer(group_factor),
    x = 1,
    dims = c(
      length(group_factor),
      length(group_levels)
    ),
    dimnames = list(
      colnames(count_matrix),
      group_levels
    )
  )
  
  pseudobulk_counts <- count_matrix %*% aggregation_matrix
  rownames(pseudobulk_counts) <- rownames(count_matrix)
  colnames(pseudobulk_counts) <- group_levels
  
  pseudobulk_counts
}


## 6. Read and merge all 10X samples
## =========================================================

merged_checkpoint <- file.path(
  checkpoint_dir,
  "00_merged_raw.rds"
)

if (file.exists(merged_checkpoint)) {
  
  message(
    "Loading merged raw checkpoint: ",
    merged_checkpoint
  )
  
  combined <- readRDS(
    merged_checkpoint
  )
  
} else {
  
  message("Reading 10X matrices...")
  
  all_files <- list.files(
    data_dir,
    full.names = TRUE
  )
  
  relevant_files <- all_files[
    grepl(
      "_barcodes|_features|_matrix",
      basename(all_files),
      ignore.case = TRUE
    )
  ]
  
  if (length(relevant_files) == 0L) {
    stop(
      "No barcode, feature or matrix files were found in: ",
      data_dir
    )
  }
  
  prefixes <- unique(
    sub(
      "_barcodes.*|_features.*|_matrix.*",
      "",
      basename(relevant_files)
    )
  )
  
  prefixes <- prefixes[
    nzchar(prefixes)
  ]
  
  if (length(prefixes) == 0L) {
    stop(
      "No sample prefixes could be extracted."
    )
  }
  
  message(
    "Detected ",
    length(prefixes),
    " samples."
  )
  
  seurat_list <- lapply(
    prefixes,
    function(prefix) {
      
      message(
        "Reading sample: ",
        prefix
      )
      
      prefix_pattern <- paste0(
        "^",
        escape_regex(prefix)
      )
      
      sample_files <- list.files(
        data_dir,
        pattern = prefix_pattern,
        full.names = TRUE
      )
      
      barcode_file <- sample_files[
        grepl(
          "barcodes",
          basename(sample_files),
          ignore.case = TRUE
        )
      ]
      
      feature_file <- sample_files[
        grepl(
          "features",
          basename(sample_files),
          ignore.case = TRUE
        )
      ]
      
      matrix_file <- sample_files[
        grepl(
          "matrix",
          basename(sample_files),
          ignore.case = TRUE
        )
      ]
      
      if (
        length(barcode_file) != 1L ||
        length(feature_file) != 1L ||
        length(matrix_file) != 1L
      ) {
        
        stop(
          "Sample ", prefix,
          " must have exactly one barcode, feature and matrix file.\n",
          "Barcodes: ", length(barcode_file), "\n",
          "Features: ", length(feature_file), "\n",
          "Matrices: ", length(matrix_file)
        )
      }
      
      tmpdir <- tempfile(
        pattern = paste0(
          "tenx_",
          prefix,
          "_"
        )
      )
      
      dir.create(
        tmpdir,
        recursive = TRUE
      )
      
      copy_status <- c(
        file.copy(
          barcode_file,
          file.path(
            tmpdir,
            "barcodes.tsv.gz"
          ),
          overwrite = TRUE
        ),
        file.copy(
          feature_file,
          file.path(
            tmpdir,
            "features.tsv.gz"
          ),
          overwrite = TRUE
        ),
        file.copy(
          matrix_file,
          file.path(
            tmpdir,
            "matrix.mtx.gz"
          ),
          overwrite = TRUE
        )
      )
      
      if (!all(copy_status)) {
        
        unlink(
          tmpdir,
          recursive = TRUE,
          force = TRUE
        )
        
        stop(
          "Failed to copy one or more 10X files for sample: ",
          prefix
        )
      }
      
      counts <- Read10X(
        data.dir = tmpdir,
        gene.column = 2,
        unique.features = TRUE
      )
      
      unlink(
        tmpdir,
        recursive = TRUE,
        force = TRUE
      )
      
      if (is.list(counts)) {
        
        if (
          "Gene Expression" %in%
          names(counts)
        ) {
          
          counts <- counts[["Gene Expression"]]
          
        } else {
          
          stop(
            "Read10X returned multiple feature types for ",
            prefix,
            " but no Gene Expression matrix."
          )
        }
      }
      
      object <- CreateSeuratObject(
        counts = counts,
        project = prefix,
        min.cells = 0,
        min.features = 0
      )
      
      object$sample_id <- prefix
      
      object
    }
  )
  
  names(seurat_list) <- prefixes
  
  if (length(seurat_list) == 1L) {
    
    combined <- seurat_list[[1]]
    
  } else {
    
    combined <- merge(
      x = seurat_list[[1]],
      y = seurat_list[-1],
      add.cell.ids = prefixes,
      project = "GSE283562",
      merge.data = FALSE
    )
  }
  
  saveRDS(
    combined,
    merged_checkpoint,
    compress = FALSE
  )
  
  rm(seurat_list)
  invisible(gc())
}

message(
  "Merged object: ",
  nrow(combined),
  " genes × ",
  ncol(combined),
  " cells"
)


## =========================================================
## 7. QC metrics and filtering
## =========================================================

qc_checkpoint <- file.path(
  checkpoint_dir,
  "01_postQC.rds"
)

if (file.exists(qc_checkpoint)) {
  
  message(
    "Loading QC checkpoint: ",
    qc_checkpoint
  )
  
  combined <- readRDS(
    qc_checkpoint
  )
  
} else {
  
  DefaultAssay(combined) <- "RNA"
  
  mitochondrial_features <- grep(
    pattern = "^(MT-|mt-)",
    x = rownames(combined),
    value = TRUE
  )
  
  message(
    "Mitochondrial features detected: ",
    length(mitochondrial_features)
  )
  
  if (length(mitochondrial_features) == 0L) {
    
    warning(
      "No mitochondrial genes matched ^MT- or ^mt-. ",
      "percent.mt has been set to zero. ",
      "Verify the macaque gene annotation."
    )
    
    combined$percent.mt <- 0
    
  } else {
    
    combined[["percent.mt"]] <-
      PercentageFeatureSet(
        combined,
        features = mitochondrial_features
      )
  }
  
  qc_plot1 <- FeatureScatter(
    combined,
    feature1 = "nCount_RNA",
    feature2 = "percent.mt",
    group.by = "sample_id"
  )
  
  qc_plot2 <- FeatureScatter(
    combined,
    feature1 = "nCount_RNA",
    feature2 = "nFeature_RNA",
    group.by = "sample_id"
  )
  
  save_pdf(
    file.path(
      plot_dir,
      "01_QC_scatter_before_filtering.pdf"
    ),
    qc_plot1 + qc_plot2,
    width = 18,
    height = 8
  )
  
  qc_before <- combined@meta.data |>
    group_by(sample_id) |>
    summarise(
      cells = n(),
      median_nCount_RNA =
        median(nCount_RNA),
      median_nFeature_RNA =
        median(nFeature_RNA),
      median_percent_mt =
        median(percent.mt),
      .groups = "drop"
    )
  
  write.csv(
    qc_before,
    file.path(
      plot_dir,
      "02_QC_summary_before_filtering.csv"
    ),
    row.names = FALSE
  )
  
  combined <- subset(
    combined,
    subset =
      nFeature_RNA > minimum_features &
      nFeature_RNA < maximum_features &
      percent.mt < maximum_percent_mt
  )
  
  if (ncol(combined) == 0L) {
    stop(
      "No cells remained after QC filtering."
    )
  }
  
  qc_after <- combined@meta.data |>
    group_by(sample_id) |>
    summarise(
      cells = n(),
      median_nCount_RNA =
        median(nCount_RNA),
      median_nFeature_RNA =
        median(nFeature_RNA),
      median_percent_mt =
        median(percent.mt),
      .groups = "drop"
    )
  
  write.csv(
    qc_after,
    file.path(
      plot_dir,
      "03_QC_summary_after_filtering.csv"
    ),
    row.names = FALSE
  )
  
  saveRDS(
    combined,
    qc_checkpoint,
    compress = FALSE
  )
  
  invisible(gc())
}

message(
  "Post-QC object: ",
  nrow(combined),
  " genes × ",
  ncol(combined),
  " cells"
)


## =========================================================
## 8. Broad BAL SCTransform
## =========================================================

broad_sct_checkpoint <- file.path(
  checkpoint_dir,
  "02_broad_postSCT.rds"
)

if (file.exists(broad_sct_checkpoint)) {
  
  message(
    "Loading broad SCT checkpoint: ",
    broad_sct_checkpoint
  )
  
  combined <- readRDS(
    broad_sct_checkpoint
  )
  
} else {
  
  message(
    "Running broad BAL SCTransform..."
  )
  
  combined <- SCTransform(
    object = combined,
    assay = "RNA",
    new.assay.name = "SCT",
    method = "glmGamPoi",
    vst.flavor = "v2",
    variable.features.n = 3000,
    conserve.memory = TRUE,
    return.only.var.genes = TRUE,
    seed.use = 1234,
    verbose = TRUE
  )
  
  saveRDS(
    combined,
    broad_sct_checkpoint,
    compress = FALSE
  )
  
  invisible(gc())
}

DefaultAssay(combined) <- "SCT"


## =========================================================
## 9. Broad BAL clustering
## =========================================================

broad_cluster_checkpoint <- file.path(
  checkpoint_dir,
  "03_broad_clustered.rds"
)

if (file.exists(broad_cluster_checkpoint)) {
  
  message(
    "Loading broad cluster checkpoint: ",
    broad_cluster_checkpoint
  )
  
  combined <- readRDS(
    broad_cluster_checkpoint
  )
  
} else {
  
  message(
    "Running broad BAL clustering..."
  )
  
  combined <- RunPCA(
    combined,
    assay = "SCT",
    npcs = broad_npcs,
    verbose = TRUE
  )
  
  combined <- FindNeighbors(
    combined,
    reduction = "pca",
    dims = broad_dims,
    verbose = TRUE
  )
  
  combined <- FindClusters(
    combined,
    resolution = broad_resolution,
    random.seed = 1234,
    verbose = TRUE
  )
  
  combined <- RunUMAP(
    combined,
    reduction = "pca",
    dims = broad_dims,
    seed.use = 1234,
    verbose = TRUE
  )
  
  Idents(combined) <- "seurat_clusters"
  
  saveRDS(
    combined,
    broad_cluster_checkpoint,
    compress = FALSE
  )
  
  invisible(gc())
}

DefaultAssay(combined) <- "SCT"
Idents(combined) <- "seurat_clusters"


## =========================================================
## 10. Broad lineage-marker validation
## =========================================================

broad_lineage_markers <- list(
  
  `T cells` = c(
    "CD3D",
    "CD3E",
    "TRAC",
    "CD247",
    "LCK"
  ),
  
  `NK cells` = c(
    "NKG7",
    "GNLY",
    "KLRD1",
    "PRF1",
    "GZMB"
  ),
  
  `B cells` = c(
    "MS4A1",
    "CD79A",
    "CD79B",
    "CD74",
    "IGHM"
  ),
  
  `Myeloid cells` = c(
    "LYZ",
    "LST1",
    "TYROBP",
    "FCER1G",
    "CTSS",
    "C1QA",
    "C1QB",
    "C1QC",
    "S100A8",
    "S100A9"
  ),
  
  `Dendritic cells` = c(
    "FCER1A",
    "CD1C",
    "CLEC9A",
    "TMEM176A",
    "TMEM176B"
  ),
  
  `Epithelial cells` = c(
    "EPCAM",
    "KRT8",
    "KRT18",
    "KRT19",
    "SCGB1A1",
    "SFTPC",
    "FOXJ1"
  ),
  
  `Mast cells` = c(
    "KIT",
    "CPA3",
    "TPSAB1",
    "MS4A2"
  )
)

broad_markers_present <- filter_marker_list(
  combined,
  broad_lineage_markers,
  assay = "SCT"
)

broad_dotplot <- DotPlot(
  combined,
  features = broad_markers_present,
  assay = "SCT",
  group.by = "seurat_clusters"
) +
  RotatedAxis() +
  labs(
    title = "Broad BAL lineage markers",
    x = "Marker",
    y = "Broad Seurat cluster"
  )

save_pdf(
  file.path(
    plot_dir,
    "04_broad_lineage_dotplot.pdf"
  ),
  broad_dotplot,
  width = 20,
  height = 10
)

broad_umap <- DimPlot(
  combined,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE,
  raster = TRUE
) +
  labs(
    title = "Broad BAL clusters"
  )

save_pdf(
  file.path(
    plot_dir,
    "06_broad_UMAP_numeric_clusters.pdf"
  ),
  broad_umap,
  width = 12,
  height = 9
)


## =========================================================
## 11. Broad cluster marker discovery
## =========================================================

broad_marker_file <- file.path(
  plot_dir,
  "05_broad_cluster_markers.csv"
)

broad_marker_rds <- file.path(
  checkpoint_dir,
  "broad_cluster_markers.rds"
)

if (!file.exists(broad_marker_file)) {
  
  message(
    "Calculating broad cluster markers using ",
    "log-normalized RNA on a balanced subset..."
  )
  
  ## Avoid exporting a large object to parallel workers
  plan(sequential)
  
  Idents(combined) <- "seurat_clusters"
  
  broad_marker_object <- downsample_by_identity(
    object = combined,
    max_cells_per_identity = broad_marker_max_cells_per_cluster,
    seed = 1234
  )
  
  message(
    "Broad marker object contains ",
    ncol(broad_marker_object),
    " cells across ",
    length(levels(Idents(broad_marker_object))),
    " clusters."
  )
  
  ## Use raw RNA counts for marker discovery
  DefaultAssay(broad_marker_object) <- "RNA"
  
  ## Join merged Seurat v5 RNA layers if necessary
  if ("Layers" %in% getNamespaceExports("SeuratObject")) {
    
    RNA_count_layers <- Layers(
      broad_marker_object[["RNA"]],
      search = "^counts"
    )
    
    if (length(RNA_count_layers) > 1L) {
      broad_marker_object <- JoinLayers(
        broad_marker_object,
        assay = "RNA"
      )
    }
  }
  
  broad_marker_object <- NormalizeData(
    broad_marker_object,
    assay = "RNA",
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = TRUE
  )
  
  Idents(broad_marker_object) <- "seurat_clusters"
  
  broad_cluster_markers <- FindAllMarkers(
    object = broad_marker_object,
    assay = "RNA",
    slot = "data",
    only.pos = TRUE,
    min.pct = 0.20,
    logfc.threshold = 0.20,
    test.use = "wilcox",
    max.cells.per.ident = broad_marker_max_cells_per_cluster,
    random.seed = 1234,
    verbose = TRUE
  )
  
  if (nrow(broad_cluster_markers) == 0L) {
    stop(
      "FindAllMarkers returned zero marker rows. ",
      "Check the warnings immediately above this error."
    )
  }
  
  message(
    "Marker genes identified: ",
    nrow(broad_cluster_markers)
  )
  
  write.csv(
    broad_cluster_markers,
    broad_marker_file,
    row.names = FALSE
  )
  
  saveRDS(
    broad_cluster_markers,
    broad_marker_rds,
    compress = FALSE
  )
  
  rm(
    broad_marker_object,
    broad_cluster_markers
  )
  
  invisible(gc())
  
  restore_parallel_plan(n_workers)
}

## 12. Stop after broad discovery when cluster IDs are absent
## =========================================================

if (
  is.null(lymphoid_broad_clusters) ||
  length(lymphoid_broad_clusters) == 0L
) {
  
  message(
    "\n====================================================\n",
    "BROAD CLUSTERING COMPLETED.\n\n",
    "Inspect these files:\n",
    file.path(
      plot_dir,
      "04_broad_lineage_dotplot.pdf"
    ),
    "\n",
    file.path(
      plot_dir,
      "05_broad_cluster_markers.csv"
    ),
    "\n",
    file.path(
      plot_dir,
      "06_broad_UMAP_numeric_clusters.pdf"
    ),
    "\n\nEnter the lymphocyte-rich broad cluster IDs in:\n",
    "lymphoid_broad_clusters <- c(...)\n\n",
    "Include clusters expressing T-cell, NK-cell or B-cell ",
    "markers and exclude myeloid, dendritic, epithelial ",
    "and mast-cell clusters.\n",
    "===================================================="
  )
  
  plan(sequential)
  
  quit(
    save = "no",
    status = 0
  )
}


## =========================================================
## 13. Validate and subset lymphocyte-rich broad clusters
## =========================================================

available_broad_clusters <- levels(
  Idents(combined)
)

invalid_lymphoid_clusters <- setdiff(
  as.character(lymphoid_broad_clusters),
  available_broad_clusters
)

if (length(invalid_lymphoid_clusters) > 0L) {
  
  stop(
    "These lymphoid broad clusters do not exist: ",
    paste(
      invalid_lymphoid_clusters,
      collapse = ", "
    ),
    "\nAvailable clusters: ",
    paste(
      available_broad_clusters,
      collapse = ", "
    )
  )
}

lymphoid_raw_checkpoint <- file.path(
  checkpoint_dir,
  "04_lymphoid_raw_subset.rds"
)

if (file.exists(lymphoid_raw_checkpoint)) {
  
  message(
    "Loading lymphocyte raw subset: ",
    lymphoid_raw_checkpoint
  )
  
  lymphoid <- readRDS(
    lymphoid_raw_checkpoint
  )
  
} else {
  
  lymphoid <- subset(
    combined,
    idents = as.character(
      lymphoid_broad_clusters
    )
  )
  
  if (ncol(lymphoid) == 0L) {
    stop(
      "The lymphocyte subset contains zero cells."
    )
  }
  
  lymphoid$source_broad_cluster <-
    as.character(
      lymphoid$seurat_clusters
    )
  
  saveRDS(
    lymphoid,
    lymphoid_raw_checkpoint,
    compress = FALSE
  )
}

message(
  "Lymphocyte subset: ",
  nrow(lymphoid),
  " genes × ",
  ncol(lymphoid),
  " cells"
)


## =========================================================
## 14. Re-run SCTransform on the lymphocyte-only object
## =========================================================

lymphoid_sct_checkpoint <- file.path(
  checkpoint_dir,
  "05_lymphoid_postSCT.rds"
)

if (file.exists(lymphoid_sct_checkpoint)) {
  
  message(
    "Loading lymphocyte SCT checkpoint: ",
    lymphoid_sct_checkpoint
  )
  
  lymphoid <- readRDS(
    lymphoid_sct_checkpoint
  )
  
} else {
  
  message(
    "Re-running SCTransform on lymphocytes..."
  )
  
  DefaultAssay(lymphoid) <- "RNA"
  
  if ("SCT" %in% Assays(lymphoid)) {
    lymphoid[["SCT"]] <- NULL
  }
  
  lymphoid <- get_raw_count_assay(
    lymphoid
  )
  
  lymphoid <- SCTransform(
    object = lymphoid,
    assay = "RNA",
    new.assay.name = "SCT",
    method = "glmGamPoi",
    vst.flavor = "v2",
    variable.features.n = 3000,
    conserve.memory = TRUE,
    return.only.var.genes = TRUE,
    seed.use = 1234,
    verbose = TRUE
  )
  
  saveRDS(
    lymphoid,
    lymphoid_sct_checkpoint,
    compress = FALSE
  )
  
  invisible(gc())
}

DefaultAssay(lymphoid) <- "SCT"


## =========================================================
## 15. Lymphocyte-only PCA and clustering
## =========================================================

lymphoid_cluster_checkpoint <- file.path(
  checkpoint_dir,
  "06_lymphoid_clustered.rds"
)

if (file.exists(lymphoid_cluster_checkpoint)) {
  
  message(
    "Loading lymphocyte cluster checkpoint: ",
    lymphoid_cluster_checkpoint
  )
  
  lymphoid <- readRDS(
    lymphoid_cluster_checkpoint
  )
  
} else {
  
  message(
    "Running lymphocyte-only clustering..."
  )
  
  lymphoid <- RunPCA(
    lymphoid,
    assay = "SCT",
    npcs = lymphocyte_npcs,
    verbose = TRUE
  )
  
  lymphoid <- FindNeighbors(
    lymphoid,
    reduction = "pca",
    dims = lymphocyte_dims,
    verbose = TRUE
  )
  
  lymphoid <- FindClusters(
    lymphoid,
    resolution = lymphocyte_resolution,
    random.seed = 1234,
    verbose = TRUE
  )
  
  lymphoid <- RunUMAP(
    lymphoid,
    reduction = "pca",
    dims = lymphocyte_dims,
    seed.use = 1234,
    verbose = TRUE
  )
  
  lymphoid <- RunTSNE(
    lymphoid,
    reduction = "pca",
    dims = lymphocyte_dims,
    seed.use = 1234,
    check_duplicates = FALSE,
    verbose = TRUE
  )
  
  Idents(lymphoid) <- "seurat_clusters"
  
  saveRDS(
    lymphoid,
    lymphoid_cluster_checkpoint,
    compress = FALSE
  )
  
  invisible(gc())
}

DefaultAssay(lymphoid) <- "SCT"
Idents(lymphoid) <- "seurat_clusters"


## =========================================================
## 16. Figure 4 marker panel
## =========================================================

figure4_markers <- list(
  
  `Pan-T cells` = c(
    "CD3D",
    "CD3E",
    "TRAC"
  ),
  
  `CD4 T-cell states` = c(
    "CD4",
    "KLRB1",
    "S100A4",
    "HOPX",
    "LTB",
    "IL7R"
  ),
  
  `CD8-NK cytotoxicity` = c(
    "CD8A",
    "CD8B",
    "GZMA",
    "GZMB",
    "GZMK",
    "NKG7",
    "KLRD1",
    "PRF1"
  ),
  
  `Proliferation` = c(
    "MKI67",
    "TOP2A",
    "STMN1"
  ),
  
  `Gamma-delta T cells` = c(
    "TRDC",
    "TRGC1",
    "TRGC2"
  ),
  
  `B cells` = c(
    "MS4A1",
    "CD79A",
    "CD79B",
    "CD74",
    "IGHM"
  ),
  
  `IFN response` = c(
    "IFI6",
    "IFIT3",
    "IFIT5",
    "ISG15",
    "MX1",
    "MX2"
  ),
  
  `Contamination checks` = c(
    "LYZ",
    "LST1",
    "S100A8",
    "S100A9",
    "EPCAM",
    "KRT19"
  )
)

figure4_markers_present <- filter_marker_list(
  lymphoid,
  figure4_markers,
  assay = "SCT"
)

missing_figure4_markers <- setdiff(
  unique(
    unlist(
      figure4_markers,
      use.names = FALSE
    )
  ),
  rownames(lymphoid)
)

writeLines(
  missing_figure4_markers,
  file.path(
    plot_dir,
    "08_Figure4_markers_not_found.txt"
  )
)


## =========================================================
## 17. Numeric-cluster marker plots
## =========================================================

lymphocyte_dotplot <- DotPlot(
  lymphoid,
  features = figure4_markers_present,
  assay = "SCT",
  group.by = "seurat_clusters"
) +
  RotatedAxis() +
  labs(
    title = "Figure 4 lymphocyte marker validation",
    x = "Marker",
    y = "Lymphocyte Seurat cluster"
  )

save_pdf(
  file.path(
    plot_dir,
    "09_lymphocyte_marker_dotplot_numeric.pdf"
  ),
  lymphocyte_dotplot,
  width = 20,
  height = 10
)

lymphocyte_umap <- DimPlot(
  lymphoid,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE,
  raster = TRUE
) +
  labs(
    title = "Lymphocyte-only numeric clusters"
  )

save_pdf(
  file.path(
    plot_dir,
    "10_lymphocyte_UMAP_numeric.pdf"
  ),
  lymphocyte_umap,
  width = 11,
  height = 9
)

lymphocyte_tsne <- DimPlot(
  lymphoid,
  reduction = "tsne",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE,
  raster = TRUE
) +
  labs(
    title = "Lymphocyte-only numeric clusters"
  )

save_pdf(
  file.path(
    plot_dir,
    "11_lymphocyte_tSNE_numeric.pdf"
  ),
  lymphocyte_tsne,
  width = 11,
  height = 9
)


## =========================================================
## 18. Lymphocyte cluster marker discovery
## =========================================================

lymphocyte_marker_csv <- file.path(
  plot_dir,
  "12_lymphocyte_cluster_markers.csv"
)

if (!file.exists(lymphocyte_marker_csv)) {
  
  message(
    "Calculating lymphocyte cluster markers using a balanced downsampled object..."
  )
  
  plan(sequential)
  
  lymphocyte_marker_object <- downsample_by_identity(
    object = lymphoid,
    max_cells_per_identity = lymphocyte_marker_max_cells_per_cluster,
    seed = 1234
  )
  
  message(
    "Lymphocyte marker object: ",
    ncol(lymphocyte_marker_object),
    " cells across ",
    length(levels(Idents(lymphocyte_marker_object))),
    " clusters."
  )
  
  lymphocyte_marker_object <- PrepSCTFindMarkers(
    lymphocyte_marker_object,
    assay = "SCT",
    verbose = TRUE
  )
  
  lymphocyte_cluster_markers <- FindAllMarkers(
    lymphocyte_marker_object,
    assay = "SCT",
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.25,
    test.use = "wilcox",
    max.cells.per.ident = lymphocyte_marker_max_cells_per_cluster,
    random.seed = 1234,
    verbose = TRUE
  )
  
  write.csv(
    lymphocyte_cluster_markers,
    lymphocyte_marker_csv,
    row.names = FALSE
  )
  
  saveRDS(
    lymphocyte_cluster_markers,
    file.path(
      checkpoint_dir,
      "lymphocyte_cluster_markers.rds"
    ),
    compress = FALSE
  )
  
  rm(
    lymphocyte_marker_object,
    lymphocyte_cluster_markers
  )
  
  invisible(gc())
  restore_parallel_plan(n_workers)
}


## 19. Stop when the biological annotation is not supplied
## =========================================================

if (
  is.null(figure4_cluster_map) ||
  length(figure4_cluster_map) == 0L
) {
  
  annotation_template <- data.frame(
    seurat_cluster = levels(
      Idents(lymphoid)
    ),
    proposed_cell_type = NA_character_,
    stringsAsFactors = FALSE
  )
  
  write.csv(
    annotation_template,
    file.path(
      plot_dir,
      "13_Figure4_annotation_template.csv"
    ),
    row.names = FALSE
  )
  
  message(
    "\n====================================================\n",
    "LYMPHOCYTE RECLUSTERING COMPLETED.\n\n",
    "Inspect these files:\n",
    file.path(
      plot_dir,
      "09_lymphocyte_marker_dotplot_numeric.pdf"
    ),
    "\n",
    file.path(
      plot_dir,
      "10_lymphocyte_UMAP_numeric.pdf"
    ),
    "\n",
    file.path(
      plot_dir,
      "11_lymphocyte_tSNE_numeric.pdf"
    ),
    "\n",
    file.path(
      plot_dir,
      "12_lymphocyte_cluster_markers.csv"
    ),
    "\n\nMap YOUR numeric clusters to these ten identities:\n",
    "  CD4+ T cells-1\n",
    "  CD8a+/NK\n",
    "  CD8b+/NK\n",
    "  CD4+ T cells-2\n",
    "  CD8ab+/NK\n",
    "  T cell doublets\n",
    "  Proliferative T cells\n",
    "  B cells\n",
    "  gamma-delta T cells\n",
    "  IFN responsive T cells\n\n",
    "Enter that mapping in figure4_cluster_map.\n",
    "Do not assume that your cluster 0 equals the paper's C0.\n",
    "===================================================="
  )
  
  plan(sequential)
  
  quit(
    save = "no",
    status = 0
  )
}


## =========================================================
## 20. Validate Figure 4 annotation mapping
## =========================================================

expected_figure4_celltypes <- c(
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

observed_lymphocyte_clusters <- levels(
  Idents(lymphoid)
)

mapping_clusters <- names(
  figure4_cluster_map
)

missing_mapping_clusters <- setdiff(
  observed_lymphocyte_clusters,
  mapping_clusters
)

extra_mapping_clusters <- setdiff(
  mapping_clusters,
  observed_lymphocyte_clusters
)

if (length(missing_mapping_clusters) > 0L) {
  
  stop(
    "The Figure 4 mapping is missing these clusters: ",
    paste(
      missing_mapping_clusters,
      collapse = ", "
    )
  )
}

if (length(extra_mapping_clusters) > 0L) {
  
  stop(
    "The Figure 4 mapping contains clusters not present in ",
    "the lymphocyte object: ",
    paste(
      extra_mapping_clusters,
      collapse = ", "
    )
  )
}

missing_celltypes <- setdiff(
  expected_figure4_celltypes,
  unname(figure4_cluster_map)
)

unexpected_celltypes <- setdiff(
  unname(figure4_cluster_map),
  expected_figure4_celltypes
)

if (length(missing_celltypes) > 0L) {
  
  stop(
    "The mapping is missing these expected Figure 4 cell types: ",
    paste(
      missing_celltypes,
      collapse = ", "
    )
  )
}

if (length(unexpected_celltypes) > 0L) {
  
  stop(
    "The mapping contains unsupported cell-type labels: ",
    paste(
      unexpected_celltypes,
      collapse = ", "
    )
  )
}

if (anyDuplicated(unname(figure4_cluster_map))) {
  
  stop(
    "Each of the ten Figure 4 identities must be assigned ",
    "exactly once."
  )
}


## =========================================================
## 21. Apply Figure 4 biological identities
## =========================================================

lymphoid$figure4_numeric_cluster <-
  as.character(
    lymphoid$seurat_clusters
  )

lymphoid$cell_type <- unname(
  figure4_cluster_map[
    as.character(
      lymphoid$seurat_clusters
    )
  ]
)

if (anyNA(lymphoid$cell_type)) {
  stop(
    "At least one cell received an NA annotation."
  )
}

lymphoid$cell_type <- factor(
  lymphoid$cell_type,
  levels = expected_figure4_celltypes
)

Idents(lymphoid) <- "cell_type"

annotation_table <- unique(
  lymphoid@meta.data[
    ,
    c(
      "figure4_numeric_cluster",
      "cell_type"
    )
  ]
)

annotation_table <- annotation_table[
  order(
    as.numeric(
      annotation_table$figure4_numeric_cluster
    )
  ),
  ,
  drop = FALSE
]

write.csv(
  annotation_table,
  file.path(
    pseudobulk_dir,
    "Figure4_cluster_annotation.csv"
  ),
  row.names = FALSE
)

write.csv(
  as.data.frame(
    table(
      lymphoid$cell_type,
      useNA = "ifany"
    )
  ),
  file.path(
    pseudobulk_dir,
    "Figure4_celltype_counts.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 22. Annotated Figure 4 plots
## =========================================================

annotated_umap <- DimPlot(
  lymphoid,
  reduction = "umap",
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
    "14_Figure4A_annotated_UMAP.pdf"
  ),
  annotated_umap,
  width = 13,
  height = 9
)

annotated_tsne <- DimPlot(
  lymphoid,
  reduction = "tsne",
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
    "15_Figure4A_annotated_tSNE.pdf"
  ),
  annotated_tsne,
  width = 13,
  height = 9
)

annotated_dotplot <- DotPlot(
  lymphoid,
  features = figure4_markers_present,
  assay = "SCT",
  group.by = "cell_type"
) +
  RotatedAxis() +
  labs(
    title = "Figure 4A marker validation",
    x = "Marker",
    y = "Annotated cell type"
  )

save_pdf(
  file.path(
    plot_dir,
    "16_Figure4A_annotated_marker_dotplot.pdf"
  ),
  annotated_dotplot,
  width = 20,
  height = 10
)

annotated_checkpoint <- file.path(
  checkpoint_dir,
  "07_Figure4A_annotated.rds"
)

saveRDS(
  lymphoid,
  annotated_checkpoint,
  compress = FALSE
)


## =========================================================
## 23. Load experimental sample metadata
## =========================================================

if (!file.exists(metadata_file)) {
  
  metadata_template <- data.frame(
    sample_id = sort(
      unique(
        as.character(
          lymphoid$sample_id
        )
      )
    ),
    group = NA_character_,
    animal_id = NA_character_,
    stringsAsFactors = FALSE
  )
  
  template_file <- file.path(
    pseudobulk_dir,
    "sample_metadata_template.csv"
  )
  
  write.csv(
    metadata_template,
    template_file,
    row.names = FALSE
  )
  
  message(
    "\nAnnotated object was completed successfully.\n",
    "edgeR was not run because the sample metadata file ",
    "does not exist.\n",
    "Complete:\n",
    template_file,
    "\nand save it as:\n",
    metadata_file
  )
  
  saveRDS(
    lymphoid,
    file.path(
      "output",
      "NHP_Figure4A_annotated_final.rds"
    ),
    compress = FALSE
  )
  
  plan(sequential)
  
  quit(
    save = "no",
    status = 0
  )
}

sample_metadata <- read.csv(
  metadata_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_metadata_columns <- c(
  "sample_id",
  "group"
)

missing_metadata_columns <- setdiff(
  required_metadata_columns,
  colnames(sample_metadata)
)

if (length(missing_metadata_columns) > 0L) {
  
  stop(
    "The metadata file is missing required columns: ",
    paste(
      missing_metadata_columns,
      collapse = ", "
    )
  )
}

if (anyDuplicated(sample_metadata$sample_id)) {
  
  stop(
    "sample_metadata.csv contains duplicated sample IDs."
  )
}

if (
  anyNA(sample_metadata$group) ||
  any(!nzchar(sample_metadata$group))
) {
  
  stop(
    "The group column contains missing or empty values."
  )
}

object_samples <- sort(
  unique(
    as.character(
      lymphoid$sample_id
    )
  )
)

missing_sample_metadata <- setdiff(
  object_samples,
  sample_metadata$sample_id
)

if (length(missing_sample_metadata) > 0L) {
  
  stop(
    "No metadata were found for these samples: ",
    paste(
      missing_sample_metadata,
      collapse = ", "
    )
  )
}


## =========================================================
## 24. Pseudobulk aggregation
## =========================================================

lymphoid <- get_raw_count_assay(
  lymphoid
)

pb_separator <- "___PB___"

if (
  any(
    grepl(
      pb_separator,
      lymphoid$sample_id,
      fixed = TRUE
    )
  ) ||
  any(
    grepl(
      pb_separator,
      as.character(
        lymphoid$cell_type
      ),
      fixed = TRUE
    )
  )
) {
  
  stop(
    "The pseudobulk separator occurs in sample_id or cell_type."
  )
}

lymphoid$pseudobulk_id <- paste(
  lymphoid$sample_id,
  as.character(
    lymphoid$cell_type
  ),
  sep = pb_separator
)

pb_counts_file <- file.path(
  pseudobulk_dir,
  "pseudobulk_counts.rds"
)

pb_cell_counts_file <- file.path(
  pseudobulk_dir,
  "pseudobulk_cell_counts.csv"
)

if (file.exists(pb_counts_file)) {
  
  message(
    "Loading pseudobulk count matrix."
  )
  
  pb_counts <- readRDS(
    pb_counts_file
  )
  
} else {
  
  message(
    "Aggregating raw RNA counts by sample and cell type..."
  )
  
  pb_counts <- aggregate_sparse_counts(
    object = lymphoid,
    group_column = "pseudobulk_id",
    assay = "RNA"
  )
  
  saveRDS(
    pb_counts,
    pb_counts_file,
    compress = FALSE
  )
  
  pb_cell_counts <- as.data.frame(
    table(
      sample_id = lymphoid$sample_id,
      cell_type = lymphoid$cell_type
    )
  )
  
  colnames(
    pb_cell_counts
  )[3] <- "n_cells"
  
  write.csv(
    pb_cell_counts,
    pb_cell_counts_file,
    row.names = FALSE
  )
}


## =========================================================
## 25. Construct pseudobulk metadata
## =========================================================

pb_split <- strsplit(
  colnames(pb_counts),
  split = pb_separator,
  fixed = TRUE
)

if (any(lengths(pb_split) != 2L)) {
  
  stop(
    "At least one pseudobulk column name could not be parsed."
  )
}

pb_meta <- data.frame(
  pseudobulk_id =
    colnames(pb_counts),
  
  sample_id = vapply(
    pb_split,
    `[`,
    character(1),
    1
  ),
  
  cell_type = vapply(
    pb_split,
    `[`,
    character(1),
    2
  ),
  
  stringsAsFactors = FALSE
)

pb_meta <- left_join(
  pb_meta,
  sample_metadata,
  by = "sample_id"
)

if (anyNA(pb_meta$group)) {
  
  stop(
    "Some pseudobulk libraries could not be matched ",
    "to experimental groups."
  )
}

rownames(pb_meta) <-
  pb_meta$pseudobulk_id

pb_meta$group <- factor(
  pb_meta$group
)

write.csv(
  pb_meta,
  file.path(
    pseudobulk_dir,
    "pseudobulk_metadata.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 26. Configure edgeR reference group
## =========================================================

if (
  !(reference_group %in%
    levels(pb_meta$group))
) {
  
  stop(
    "Reference group '",
    reference_group,
    "' is absent. Available groups: ",
    paste(
      levels(pb_meta$group),
      collapse = ", "
    )
  )
}

pb_meta$group <- relevel(
  pb_meta$group,
  ref = reference_group
)

pb_cell_counts <- read.csv(
  pb_cell_counts_file,
  stringsAsFactors = FALSE
)


## =========================================================
## 27. edgeR pseudobulk DE per cell type
## =========================================================

results_list <- list()
skipped_celltypes <- list()

for (
  cell_type_name in
  expected_figure4_celltypes
) {
  
  message(
    "\nRunning edgeR for: ",
    cell_type_name
  )
  
  selected_columns <- which(
    pb_meta$cell_type ==
      cell_type_name
  )
  
  if (length(selected_columns) == 0L) {
    
    skipped_celltypes[[cell_type_name]] <- "No pseudobulk libraries"
    
    next
  }
  
  ct_meta <- pb_meta[
    selected_columns,
    ,
    drop = FALSE
  ]
  
  ct_counts <- pb_counts[
    ,
    selected_columns,
    drop = FALSE
  ]
  
  ct_cell_numbers <- pb_cell_counts[
    pb_cell_counts$cell_type ==
      cell_type_name,
    ,
    drop = FALSE
  ]
  
  ct_meta <- left_join(
    ct_meta,
    ct_cell_numbers,
    by = c(
      "sample_id",
      "cell_type"
    )
  )
  
  rownames(ct_meta) <-
    ct_meta$pseudobulk_id
  
  sufficient_cells <-
    !is.na(ct_meta$n_cells) &
    ct_meta$n_cells >=
    minimum_cells_per_pseudobulk
  
  ct_meta <- ct_meta[
    sufficient_cells,
    ,
    drop = FALSE
  ]
  
  ct_counts <- ct_counts[
    ,
    rownames(ct_meta),
    drop = FALSE
  ]
  
  if (ncol(ct_counts) < 4L) {
    
    skipped_celltypes[[cell_type_name]] <- paste0(
      "Fewer than four pseudobulk libraries after ",
      "requiring ",
      minimum_cells_per_pseudobulk,
      " cells per sample/cell type"
    )
    
    next
  }
  
  ct_meta$group <- droplevels(
    factor(
      ct_meta$group
    )
  )
  
  group_replication <- table(
    ct_meta$group
  )
  
  if (
    length(group_replication) < 2L ||
    any(
      group_replication <
      minimum_samples_per_group
    )
  ) {
    
    skipped_celltypes[[cell_type_name]] <- paste0(
      "Insufficient replication: ",
      paste(
        names(group_replication),
        group_replication,
        sep = "=",
        collapse = ", "
      )
    )
    
    next
  }
  
  y <- DGEList(
    counts = ct_counts,
    samples = ct_meta
  )
  
  ## Use animal_id as a blocking term when supplied and valid.
  use_animal_block <- (
    "animal_id" %in%
      colnames(ct_meta)
  ) &&
    all(!is.na(ct_meta$animal_id)) &&
    all(nzchar(ct_meta$animal_id)) &&
    length(unique(ct_meta$animal_id)) <
    nrow(ct_meta)
  
  if (use_animal_block) {
    
    ct_meta$animal_id <- factor(
      ct_meta$animal_id
    )
    
    design <- model.matrix(
      ~ animal_id + group,
      data = ct_meta
    )
    
  } else {
    
    design <- model.matrix(
      ~ group,
      data = ct_meta
    )
  }
  
  keep_genes <- filterByExpr(
    y,
    design = design
  )
  
  if (!any(keep_genes)) {
    
    skipped_celltypes[[cell_type_name]] <- "No genes passed filterByExpr"
    
    next
  }
  
  y <- y[
    keep_genes,
    ,
    keep.lib.sizes = FALSE
  ]
  
  y <- calcNormFactors(
    y,
    method = "TMM"
  )
  
  y <- estimateDisp(
    y,
    design,
    robust = TRUE
  )
  
  fit <- glmQLFit(
    y,
    design,
    robust = TRUE
  )
  
  group_coefficients <- grep(
    "^group",
    colnames(design)
  )
  
  if (length(group_coefficients) == 0L) {
    
    skipped_celltypes[[cell_type_name]] <- paste0(
      "No group coefficient found. Design columns: ",
      paste(
        colnames(design),
        collapse = ", "
      )
    )
    
    next
  }
  
  safe_cell_type <- gsub(
    "[^A-Za-z0-9]+",
    "_",
    cell_type_name
  )
  
  celltype_results <- list()
  
  for (
    coefficient_index in
    group_coefficients
  ) {
    
    qlf <- glmQLFTest(
      fit,
      coef = coefficient_index
    )
    
    result <- topTags(
      qlf,
      n = Inf,
      sort.by = "PValue"
    )$table
    
    result$gene <- rownames(
      result
    )
    
    result$cell_type <-
      cell_type_name
    
    result$comparison <-
      colnames(design)[
        coefficient_index
      ]
    
    result <- result[
      ,
      c(
        "gene",
        "cell_type",
        "comparison",
        setdiff(
          colnames(result),
          c(
            "gene",
            "cell_type",
            "comparison"
          )
        )
      )
    ]
    
    safe_comparison <- gsub(
      "[^A-Za-z0-9]+",
      "_",
      result$comparison[1]
    )
    
    write.csv(
      result,
      file.path(
        pseudobulk_dir,
        paste0(
          "edgeR_",
          safe_cell_type,
          "_",
          safe_comparison,
          ".csv"
        )
      ),
      row.names = FALSE
    )
    
    celltype_results[[result$comparison[1]]] <- result
  }
  
  results_list[[cell_type_name]] <- bind_rows(
    celltype_results
  )
}


## =========================================================
## 28. Save edgeR outputs
## =========================================================

if (length(results_list) > 0L) {
  
  final_results <- bind_rows(
    results_list
  )
  
  saveRDS(
    final_results,
    file.path(
      pseudobulk_dir,
      "edgeR_all_celltypes.rds"
    ),
    compress = FALSE
  )
  
  write.csv(
    final_results,
    file.path(
      pseudobulk_dir,
      "edgeR_all_celltypes.csv"
    ),
    row.names = FALSE
  )
  
} else {
  
  warning(
    "No Figure 4 cell type produced an estimable edgeR model."
  )
}

if (length(skipped_celltypes) > 0L) {
  
  skipped_table <- data.frame(
    cell_type =
      names(skipped_celltypes),
    
    reason = unlist(
      skipped_celltypes,
      use.names = FALSE
    ),
    
    stringsAsFactors = FALSE
  )
  
  write.csv(
    skipped_table,
    file.path(
      pseudobulk_dir,
      "edgeR_skipped_celltypes.csv"
    ),
    row.names = FALSE
  )
}


## =========================================================
## 29. Final outputs
## =========================================================

DefaultAssay(lymphoid) <- "SCT"
Idents(lymphoid) <- "cell_type"

saveRDS(
  lymphoid,
  file.path(
    "output",
    "NHP_Figure4A_annotated_final.rds"
  ),
  compress = FALSE
)

cell_metadata <- lymphoid@meta.data |>
  tibble::rownames_to_column(
    "cell_barcode"
  )

write.csv(
  cell_metadata,
  file.path(
    "output",
    "NHP_Figure4A_cell_metadata.csv"
  ),
  row.names = FALSE
)

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    "output",
    "Figure4A_sessionInfo.txt"
  )
)

plan(sequential)

message(
  "Pipeline completed successfully: ",
  Sys.time()
)

quit(
  save = "no",
  status = 0
)