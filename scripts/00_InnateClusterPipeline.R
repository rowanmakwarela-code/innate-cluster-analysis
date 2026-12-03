############################################################
## NHP BAL scRNA-seq analysis - Figure 6A ONLY
##
## Purpose:
##   - Read multiple prefixed 10X datasets
##   - Perform QC
##   - SCTransform with glmGamPoi
##   - Broad immune-cell clustering
##   - Identify the myeloid compartment
##   - Subset MYELOID CELLS ONLY
##   - Reclustering of myeloid cells only
##   - Generate Figure 6A myeloid clusters
##   - Generate marker-validation plots
##   - Save final myeloid Seurat object
##
## NO lymphocyte reclustering
## NO Figure 4A annotation
## NO lymphocyte marker analysis
## NO combined lymphoid/myeloid object
## NO pseudobulk analysis in this script
############################################################


## =========================================================
## 0. Load packages
## =========================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(glmGamPoi)
  library(future)
  library(Matrix)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})


## =========================================================
## 1. Error handling and reproducibility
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

message("Figure 6A myeloid pipeline started: ", Sys.time())
message("Working directory: ", getwd())


## =========================================================
## 2. Paths and directories
## =========================================================

data_dir <- "data/GSM8666381"

checkpoint_dir <- file.path(
  "checkpoints",
  "figure6A"
)

plot_dir <- file.path(
  "output",
  "figure6A"
)

marker_dir <- file.path(
  plot_dir,
  "markers"
)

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
  marker_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


if (!dir.exists(data_dir)) {
  stop(
    "The input directory does not exist: ",
    data_dir
  )
}

## =========================================================
## 3. Configure future
##
## Use sequential execution for memory-intensive Seurat
## operations. This avoids exporting very large Seurat
## objects to multiple future workers.
## =========================================================

options(future.globals.maxSize = 50 * 1024^3)

plan(sequential)

message("Future plan: sequential")
message("future.globals.maxSize: 50 GiB")

## =========================================================
## 4. Utility functions
## =========================================================

save_pdf <- function(
    filename,
    plot_object,
    width = 10,
    height = 8) {
  
  pdf(
    file = filename,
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
  
  filtered[
    lengths(filtered) > 0L
  ]
}


run_reclustering <- function(
    object,
    checkpoint_file,
    dims = 1:20,
    resolution = 0.5,
    npcs = 30) {
  
  if (
    file.exists(
      checkpoint_file
    )
  ) {
    
    message(
      "Loading checkpoint: ",
      checkpoint_file
    )
    
    return(
      readRDS(
        checkpoint_file
      )
    )
  }
  
  
  object <- RunPCA(
    object,
    npcs = npcs,
    verbose = FALSE
  )
  
  
  object <- FindNeighbors(
    object,
    dims = dims,
    verbose = FALSE
  )
  
  
  object <- FindClusters(
    object,
    resolution = resolution,
    random.seed = 1234,
    verbose = FALSE
  )
  
  
  object <- RunUMAP(
    object,
    dims = dims,
    seed.use = 1234,
    verbose = FALSE
  )
  
  
  object <- RunTSNE(
    object,
    dims = dims,
    seed.use = 1234,
    check_duplicates = FALSE,
    verbose = FALSE
  )
  
  
  saveRDS(
    object,
    checkpoint_file
  )
  
  
  object
}


## =========================================================
## 5. Read and merge the 10X datasets
## =========================================================

merged_checkpoint <- file.path(
  checkpoint_dir,
  "00_merged_raw.rds"
)


if (
  file.exists(
    merged_checkpoint
  )
) {
  
  message(
    "Loading merged raw-data checkpoint."
  )
  
  combined <- readRDS(
    merged_checkpoint
  )
  
} else {
  
  
  all_files <- list.files(
    data_dir,
    full.names = TRUE
  )
  
  
  gz_files <- all_files[
    grepl(
      "\\.gz$",
      all_files,
      ignore.case = TRUE
    )
  ]
  
  
  if (
    length(gz_files) == 0L
  ) {
    
    stop(
      "No compressed 10X files were found in: ",
      data_dir
    )
  }
  
  
  prefixes <- unique(
    sub(
      "_barcodes.*|_features.*|_matrix.*",
      "",
      basename(
        gz_files
      )
    )
  )
  
  
  prefixes <- prefixes[
    nzchar(
      prefixes
    )
  ]
  
  
  if (
    length(prefixes) == 0L
  ) {
    
    stop(
      "No sample prefixes could be extracted."
    )
  }
  
  
  message(
    "Samples detected: ",
    length(prefixes)
  )
  
  
  message(
    paste(
      prefixes,
      collapse = "\n"
    )
  )
  
  
  seurat_list <- lapply(
    prefixes,
    function(prefix) {
      
      
      message(
        "Reading sample: ",
        prefix
      )
      
      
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
      
      
      on.exit(
        unlink(
          tmpdir,
          recursive = TRUE,
          force = TRUE
        ),
        add = TRUE
      )
      
      
      escaped_prefix <- gsub(
        "([][{}()+*^$|\\\\?.])",
        "\\\\\\1",
        prefix
      )
      
      
      sample_files <- list.files(
        data_dir,
        pattern = paste0(
          "^",
          escaped_prefix,
          ".*\\.gz$"
        ),
        full.names = TRUE
      )
      
      
      barcode_file <- sample_files[
        grepl(
          "barcodes",
          basename(
            sample_files
          ),
          ignore.case = TRUE
        )
      ]
      
      
      feature_file <- sample_files[
        grepl(
          "features",
          basename(
            sample_files
          ),
          ignore.case = TRUE
        )
      ]
      
      
      matrix_file <- sample_files[
        grepl(
          "matrix",
          basename(
            sample_files
          ),
          ignore.case = TRUE
        )
      ]
      
      
      if (
        length(barcode_file) != 1L ||
        length(feature_file) != 1L ||
        length(matrix_file) != 1L
      ) {
        
        stop(
          "Sample ",
          prefix,
          " must have exactly one barcode, feature and matrix file.\n",
          "Barcodes found: ",
          length(barcode_file),
          "\nFeatures found: ",
          length(feature_file),
          "\nMatrices found: ",
          length(matrix_file)
        )
      }
      
      
      copied <- c(
        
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
      
      
      if (
        !all(copied)
      ) {
        
        stop(
          "Failed to copy one or more files for sample: ",
          prefix
        )
      }
      
      
      counts <- Read10X(
        data.dir = tmpdir,
        gene.column = 2,
        unique.features = TRUE
      )
      
      
      if (is.list(counts)) {
        
        if ("Gene Expression" %in% names(counts)) {
          
          counts <- counts[["Gene Expression"]]
          
        } else {
          
          stop(
            "Read10X returned multiple assays for sample ",
            prefix,
            ", but no Gene Expression matrix was found."
          )
        }
      } 
      
      object <- CreateSeuratObject(
        counts = counts,
        project = prefix,
        min.cells = 3,
        min.features = 200
      )
      
      
      object$sample_id <- prefix
      
      
      object
    }
  )
  
  
  names(
    seurat_list
  ) <- prefixes
  
  
  combined <- merge(
    x = seurat_list[[1]],
    y = seurat_list[-1],
    add.cell.ids = prefixes,
    project = "GSE283562",
    merge.data = FALSE
  )
  
  
  saveRDS(
    combined,
    merged_checkpoint
  )
  
  
  rm(
    seurat_list
  )
  
  
  invisible(
    gc()
  )
}


## =========================================================
## 6. QC and filtering
## =========================================================

qc_checkpoint <- file.path(
  checkpoint_dir,
  "01_postQC.rds"
)


if (
  file.exists(
    qc_checkpoint
  )
) {
  
  message(
    "Loading post-QC checkpoint."
  )
  
  
  combined <- readRDS(
    qc_checkpoint
  )
  
} else {
  
  
  mitochondrial_features <- grep(
    pattern = "^(MT-|mt-)",
    x = rownames(
      combined
    ),
    value = TRUE
  )
  
  
  message(
    "Mitochondrial genes matching ^MT- or ^mt-: ",
    length(
      mitochondrial_features
    )
  )
  
  
  if (
    length(
      mitochondrial_features
    ) == 0L
  ) {
    
    warning(
      "No mitochondrial genes matched. ",
      "percent.mt will be set to zero."
    )
    
    
    combined$percent.mt <- 0
    
  } else {
    
    
    combined[["percent.mt"]] <- PercentageFeatureSet(
      combined,
      features = mitochondrial_features
    )
  }
  
  
  qc_plot_1 <- FeatureScatter(
    combined,
    feature1 = "nCount_RNA",
    feature2 = "percent.mt",
    group.by = "sample_id"
  )
  
  
  qc_plot_2 <- FeatureScatter(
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
    qc_plot_1 + qc_plot_2,
    width = 18,
    height = 8
  )
  
  
  qc_summary_before <- combined@meta.data |>
    group_by(
      sample_id
    ) |>
    summarise(
      cells = n(),
      median_nCount_RNA = median(
        nCount_RNA
      ),
      median_nFeature_RNA = median(
        nFeature_RNA
      ),
      median_percent_mt = median(
        percent.mt
      ),
      .groups = "drop"
    )
  
  
  write.csv(
    qc_summary_before,
    file.path(
      plot_dir,
      "01_QC_summary_before_filtering.csv"
    ),
    row.names = FALSE
  )
  
  
  combined <- subset(
    combined,
    subset =
      nFeature_RNA > 200 &
      nFeature_RNA < 2500 &
      percent.mt < 5
  )
  
  
  qc_summary_after <- combined@meta.data |>
    group_by(
      sample_id
    ) |>
    summarise(
      cells = n(),
      median_nCount_RNA = median(
        nCount_RNA
      ),
      median_nFeature_RNA = median(
        nFeature_RNA
      ),
      median_percent_mt = median(
        percent.mt
      ),
      .groups = "drop"
    )
  
  
  write.csv(
    qc_summary_after,
    file.path(
      plot_dir,
      "02_QC_summary_after_filtering.csv"
    ),
    row.names = FALSE
  )
  
  
  saveRDS(
    combined,
    qc_checkpoint
  )
}


## =========================================================
## 7. SCTransform with glmGamPoi
## =========================================================

sct_checkpoint <- file.path(
  checkpoint_dir,
  "02_postSCT.rds"
)


if (
  file.exists(
    sct_checkpoint
  )
) {
  
  message(
    "Loading post-SCT checkpoint."
  )
  
  
  combined <- readRDS(
    sct_checkpoint
  )
  
} else {
  
  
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
    sct_checkpoint
  )
}


DefaultAssay(
  combined
) <- "SCT"


## =========================================================
## 8. Broad clustering of all BAL cells
## =========================================================

broad_checkpoint <- file.path(
  checkpoint_dir,
  "03_broad_clustered.rds"
)


combined <- run_reclustering(
  object = combined,
  checkpoint_file = broad_checkpoint,
  dims = 1:20,
  resolution = 0.5,
  npcs = 30
)


Idents(
  combined
) <- "seurat_clusters"


broad_umap <- DimPlot(
  combined,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE
)


save_pdf(
  file.path(
    plot_dir,
    "03_broad_clusters_UMAP.pdf"
  ),
  broad_umap,
  width = 11,
  height = 9
)


broad_tsne <- DimPlot(
  combined,
  reduction = "tsne",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE
)


save_pdf(
  file.path(
    plot_dir,
    "04_broad_clusters_tSNE.pdf"
  ),
  broad_tsne,
  width = 11,
  height = 9
)


## =========================================================
## 9. Broad lineage scoring
##
## IMPORTANT:
## This section does NOT recluster lymphocytes.
##
## Lymphoid-associated genes are used only as a negative
## comparator to distinguish the myeloid compartment.
##
## No lymphoid Seurat object is created.
## No Figure 4 analysis is performed.
## =========================================================

lineage_checkpoint <- file.path(
  checkpoint_dir,
  "04_broad_lineage_scored.rds"
)


if (
  file.exists(
    lineage_checkpoint
  )
) {
  
  message(
    "Loading broad lineage-scored checkpoint."
  )
  
  
  combined <- readRDS(
    lineage_checkpoint
  )
  
} else {
  
  
  lineage_markers <- list(
    
    non_myeloid_immune = c(
      "CD3D",
      "CD3E",
      "TRAC",
      "CD247",
      "LCK",
      "MS4A1",
      "CD79A",
      "CD79B",
      "TRDC",
      "NKG7"
    ),
    
    myeloid = c(
      "LYZ",
      "LST1",
      "TYROBP",
      "FCER1G",
      "CTSS",
      "C1QA",
      "C1QB",
      "C1QC",
      "S100A8",
      "S100A9",
      "FCER1A",
      "CLEC9A"
    )
  )
  
  
  markers_present <- get_present_markers(
    combined,
    lineage_markers,
    assay = "SCT"
  )
  
  
  if (
    !"myeloid" %in%
    names(
      markers_present
    )
  ) {
    
    stop(
      "Insufficient myeloid markers were found."
    )
  }
  
  
  if (
    !"non_myeloid_immune" %in%
    names(
      markers_present
    )
  ) {
    
    stop(
      "Insufficient non-myeloid comparator markers were found."
    )
  }
  
  
  combined <- AddModuleScore(
    object = combined,
    features = markers_present[
      "myeloid"
    ],
    assay = "SCT",
    name = "myeloid_score_",
    seed = 1234
  )
  
  
  combined <- AddModuleScore(
    object = combined,
    features = markers_present[
      "non_myeloid_immune"
    ],
    assay = "SCT",
    name = "nonmyeloid_score_",
    seed = 1234
  )
  
  
  combined$broad_lineage <- ifelse(
    
    combined$myeloid_score_1 >
      combined$nonmyeloid_score_1,
    
    "Myeloid",
    
    "Non-myeloid"
  )
  
  
  combined$broad_lineage <- factor(
    combined$broad_lineage,
    levels = c(
      "Myeloid",
      "Non-myeloid"
    )
  )
  
  
  saveRDS(
    combined,
    lineage_checkpoint
  )
}


lineage_umap <- DimPlot(
  combined,
  reduction = "umap",
  group.by = "broad_lineage",
  label = TRUE,
  repel = TRUE
)


save_pdf(
  file.path(
    plot_dir,
    "05_broad_myeloid_classification_UMAP.pdf"
  ),
  lineage_umap,
  width = 10,
  height = 8
)


## =========================================================
## 10. Create MYELOID object only
## =========================================================

message(
  "\nCreating myeloid-only Seurat object."
)


myeloid <- subset(
  combined,
  subset = broad_lineage == "Myeloid"
)


if (
  ncol(
    myeloid
  ) == 0L
) {
  
  stop(
    "The myeloid subset contains no cells."
  )
}


message(
  "Myeloid cells retained: ",
  ncol(
    myeloid
  )
)


message(
  "Fraction of total QC-filtered cells retained as myeloid: ",
  round(
    100 *
      ncol(myeloid) /
      ncol(combined),
    2
  ),
  "%"
)


DefaultAssay(
  myeloid
) <- "SCT"


saveRDS(
  myeloid,
  file.path(
    checkpoint_dir,
    "05_myeloid_subset_before_reclustering.rds"
  )
)


## =========================================================
## 11. Reclustering MYELOID cells only
## =========================================================

myeloid_checkpoint <- file.path(
  checkpoint_dir,
  "06_myeloid_reclustered.rds"
)


myeloid <- run_reclustering(
  object = myeloid,
  checkpoint_file = myeloid_checkpoint,
  dims = 1:20,
  resolution = 0.5,
  npcs = 30
)


Idents(
  myeloid
) <- "seurat_clusters"


message(
  "Myeloid clusters generated: ",
  length(
    levels(
      Idents(
        myeloid
      )
    )
  )
)


message(
  "Myeloid cluster IDs: ",
  paste(
    levels(
      Idents(
        myeloid
      )
    ),
    collapse = ", "
  )
)


## =========================================================
## 12. Numeric myeloid cluster plots BEFORE annotation
## =========================================================

myeloid_numeric_umap <- DimPlot(
  myeloid,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE
) +
  ggtitle(
    "Figure 6A candidate myeloid clusters"
  )


save_pdf(
  file.path(
    plot_dir,
    "06_myeloid_numeric_UMAP.pdf"
  ),
  myeloid_numeric_umap,
  width = 13,
  height = 10
)


myeloid_numeric_tsne <- DimPlot(
  myeloid,
  reduction = "tsne",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE
) +
  ggtitle(
    "Figure 6A candidate myeloid clusters"
  )


save_pdf(
  file.path(
    plot_dir,
    "07_myeloid_numeric_tSNE.pdf"
  ),
  myeloid_numeric_tsne,
  width = 13,
  height = 10
)


## =========================================================
## 13. Find markers for each MYELOID cluster
##
## Use RNA assay for marker discovery.
## =========================================================

marker_file <- file.path(
  marker_dir,
  "08_myeloid_cluster_markers.csv"
)


if (
  file.exists(
    marker_file
  )
) {
  
  message(
    "Marker table already exists: ",
    marker_file
  )
  
  
  myeloid_markers <- read.csv(
    marker_file,
    stringsAsFactors = FALSE
  )
  
} else {
  
  
  message(
    "Finding myeloid-cluster markers."
  )
  
  
  DefaultAssay(
    myeloid
  ) <- "RNA"
  
  
  ## Seurat v5 merged objects may contain multiple RNA layers.
  if (
    "JoinLayers" %in%
    getNamespaceExports(
      "SeuratObject"
    )
  ) {
    
    myeloid <- JoinLayers(
      myeloid,
      assay = "RNA"
    )
  }
  
  
  myeloid <- NormalizeData(
    myeloid,
    assay = "RNA",
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
  )
  
  
  Idents(
    myeloid
  ) <- "seurat_clusters"
  
  
  plan(
    sequential
  )
  
  
  myeloid_markers <- FindAllMarkers(
    object = myeloid,
    assay = "RNA",
    only.pos = TRUE,
    min.pct = 0.20,
    logfc.threshold = 0.25,
    test.use = "wilcox",
    verbose = TRUE
  )
  
  
  write.csv(
    myeloid_markers,
    marker_file,
    row.names = FALSE
  )
}


## Return to SCT for visualization

DefaultAssay(
  myeloid
) <- "SCT"


## =========================================================
## 14. Save top markers per myeloid cluster
## =========================================================

top20_markers <- myeloid_markers |>
  group_by(
    cluster
  ) |>
  arrange(
    desc(
      avg_log2FC
    ),
    .by_group = TRUE
  ) |>
  slice_head(
    n = 20
  ) |>
  ungroup()


write.csv(
  top20_markers,
  file.path(
    marker_dir,
    "09_top20_markers_per_myeloid_cluster.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 15. Figure 6 marker validation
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
  
  `Mac-IFN` = c(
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
  
  `Proliferation` = c(
    "MKI67",
    "TOP2A",
    "STMN1"
  )
)


figure6_markers_present <- get_present_markers(
  myeloid,
  figure6_markers,
  assay = "SCT"
)

## Check for duplicated markers
all_markers <- unlist(
  figure6_markers_present,
  use.names = FALSE
)

duplicated_markers <- unique(
  all_markers[duplicated(all_markers)]
)

if (length(duplicated_markers) > 0) {
  message(
    "Duplicated DotPlot markers detected: ",
    paste(duplicated_markers, collapse = ", ")
  )
}

figure6_dotplot <- DotPlot(
  myeloid,
  features = figure6_markers_present,
  assay = "SCT",
  group.by = "seurat_clusters"
) +
  RotatedAxis() +
  ggtitle(
    "Figure 6 myeloid marker validation"
  )


save_pdf(
  file.path(
    plot_dir,
    "10_Figure6_myeloid_marker_dotplot_numeric.pdf"
  ),
  figure6_dotplot,
  width = 20,
  height = 10
)


## =========================================================
## 16. Figure 6 cluster assignment
##
## IMPORTANT:
##
## Do NOT automatically assume your numeric cluster IDs
## correspond to C0-C16 in the publication.
##
## The original script forced:
##   cluster 0 -> C0
##   cluster 1 -> C1
##   ...
##
## That is only valid if biological marker review has shown
## that your reclustering reproduces the published cluster
## identities in exactly the same numbering.
##
## Initially leave this mapping NULL and inspect:
##
##   07_myeloid_numeric_tSNE.pdf
##   09_top20_markers_per_myeloid_cluster.csv
##   10_Figure6_myeloid_marker_dotplot_numeric.pdf
##
## Once reviewed, populate the mapping below.
## =========================================================

figure6_cluster_map <- NULL


## Example ONLY:
##
## figure6_cluster_map <- c(
##   "your_cluster" = "C0",
##   "your_cluster" = "C1",
##   ...
##   "your_cluster" = "C16"
## )


## =========================================================
## 17. Apply Figure 6 labels IF mapping has been supplied
## =========================================================

if (
  !is.null(
    figure6_cluster_map
  )
) {
  
  
  current_clusters <- levels(
    Idents(
      myeloid
    )
  )
  
  
  missing_clusters <- setdiff(
    current_clusters,
    names(
      figure6_cluster_map
    )
  )
  
  
  if (
    length(
      missing_clusters
    ) > 0L
  ) {
    
    stop(
      "Figure 6 mapping is missing clusters: ",
      paste(
        missing_clusters,
        collapse = ", "
      )
    )
  }
  
  
  myeloid$figure6_cluster <- unname(
    figure6_cluster_map[
      as.character(
        Idents(
          myeloid
        )
      )
    ]
  )
  
  
  myeloid$figure6_cluster <- factor(
    myeloid$figure6_cluster,
    levels = paste0(
      "C",
      0:16
    )
  )
  
  
  figure6_tsne <- DimPlot(
    myeloid,
    reduction = "tsne",
    group.by = "figure6_cluster",
    label = TRUE,
    repel = TRUE
  ) +
    ggtitle(
      "Figure 6A myeloid populations"
    )
  
  
  save_pdf(
    file.path(
      plot_dir,
      "11_Figure6A_final_tSNE.pdf"
    ),
    figure6_tsne,
    width = 13,
    height = 10
  )
  
  
  figure6_umap <- DimPlot(
    myeloid,
    reduction = "umap",
    group.by = "figure6_cluster",
    label = TRUE,
    repel = TRUE
  ) +
    ggtitle(
      "Figure 6A myeloid populations"
    )
  
  
  save_pdf(
    file.path(
      plot_dir,
      "12_Figure6A_final_UMAP.pdf"
    ),
    figure6_umap,
    width = 13,
    height = 10
  )
}


## =========================================================
## 18. Save cell-level myeloid annotation table
## =========================================================

myeloid_annotation_table <- myeloid@meta.data |>
  tibble::rownames_to_column(
    "cell_barcode"
  ) |>
  select(
    cell_barcode,
    sample_id,
    seurat_clusters,
    any_of(
      "figure6_cluster"
    ),
    nCount_RNA,
    nFeature_RNA,
    percent.mt
  )


write.csv(
  myeloid_annotation_table,
  file.path(
    plot_dir,
    "13_Figure6A_myeloid_cell_annotations.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 19. Cell numbers per sample and cluster
## =========================================================

myeloid_cell_numbers <- myeloid@meta.data |>
  count(
    sample_id,
    seurat_clusters,
    name = "n_cells"
  )


write.csv(
  myeloid_cell_numbers,
  file.path(
    plot_dir,
    "14_myeloid_cell_numbers_by_sample_cluster.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 20. Final saves
## =========================================================

saveRDS(
  myeloid,
  file.path(
    checkpoint_dir,
    "07_Figure6A_myeloid_final.rds"
  )
)


saveRDS(
  myeloid,
  file.path(
    "output",
    "NHP_Figure6A_myeloid.rds"
  )
)


plan(
  sequential
)


message(
  "\n=================================================="
)

message(
  "Figure 6A myeloid pipeline completed successfully."
)

message(
  "Myeloid cells: ",
  ncol(
    myeloid
  )
)

message(
  "Myeloid clusters: ",
  length(
    levels(
      Idents(
        myeloid
      )
    )
  )
)

message(
  "Output directory: ",
  plot_dir
)

message(
  "=================================================="
)


quit(
  save = "no",
  status = 0
)