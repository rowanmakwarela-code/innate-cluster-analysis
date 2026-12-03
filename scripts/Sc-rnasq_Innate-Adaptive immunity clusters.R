############################################################
## NHP BAL scRNA-seq analysis
##
## - Reads multiple prefixed 10X datasets
## - Performs QC
## - SCTransform with glmGamPoi
## - Broad immune-cell clustering
## - Separates lymphoid and myeloid compartments
## - Reclusters each compartment
## - Applies Figure 4A lymphocyte labels
## - Applies Figure 6A myeloid cluster identities
## - Creates edgeR pseudobulk count matrices
##
## Expected project structure:
##
## ~/projects/nhp_work/
## ├── data/
## │   └── GSM8666381/
## ├── metadata/
## │   └── sample_metadata.csv
## ├── scripts/
## │   └── finalizedPipelineScript.R
## ├── checkpoints/
## ├── output/
## │   ├── plots/
## │   └── pseudobulk/
## └── logs/
############################################################


## =========================================================
## 0. Load packages
## =========================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(glmGamPoi)
  library(future)
  library(Matrix)
  library(edgeR)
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

message("Pipeline started: ", Sys.time())
message("Working directory: ", getwd())


## =========================================================
## 2. Paths and directories
## =========================================================

data_dir <- "data/GSM8666381"

checkpoint_dir <- "checkpoints"
plot_dir <- "output/plots"
pseudobulk_dir <- "output/pseudobulk"
metadata_dir <- "metadata"

dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(pseudobulk_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(metadata_dir, recursive = TRUE, showWarnings = FALSE)

if (!dir.exists(data_dir)) {
  stop("The input directory does not exist: ", data_dir)
}


## =========================================================
## 3. Configure future parallelisation
## =========================================================

options(future.globals.maxSize = 20 * 1024^3)  # 20 GiB

n_workers <- suppressWarnings(
  as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))
)

if (is.na(n_workers) || n_workers < 1L) {
  n_workers <- 1L
}

message("Future workers: ", n_workers)

## Linux HPC systems can use forked workers efficiently.
## Change to multisession if the HPC configuration prohibits forking.
if (.Platform$OS.type == "unix" && n_workers > 1L) {
  plan(multicore, workers = n_workers)
} else {
  plan(sequential)
}


## =========================================================
## 4. Utility functions
## =========================================================

save_pdf <- function(filename, plot_object,
                     width = 10, height = 8) {
  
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


get_present_markers <- function(object, marker_list,
                                assay = DefaultAssay(object)) {
  
  available <- rownames(object[[assay]])
  
  filtered <- lapply(
    marker_list,
    function(x) intersect(x, available)
  )
  
  filtered[lengths(filtered) > 0L]
}


run_reclustering <- function(
    object,
    checkpoint_file,
    dims = 1:20,
    resolution = 0.5,
    npcs = 30) {
  
  if (file.exists(checkpoint_file)) {
    message("Loading checkpoint: ", checkpoint_file)
    return(readRDS(checkpoint_file))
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
  
  saveRDS(object, checkpoint_file)
  object
}


annotate_by_cluster <- function(
    object,
    mapping,
    metadata_column,
    expected_clusters = NULL) {
  
  current_clusters <- levels(Idents(object))
  
  if (!is.null(expected_clusters) &&
      length(current_clusters) != expected_clusters) {
    
    stop(
      "Annotation was stopped because the object contains ",
      length(current_clusters),
      " clusters, but ",
      expected_clusters,
      " were expected.\nCurrent clusters: ",
      paste(current_clusters, collapse = ", "),
      "\nDo not force the published labels onto a different clustering solution."
    )
  }
  
  absent <- setdiff(current_clusters, names(mapping))
  
  if (length(absent) > 0L) {
    stop(
      "The annotation mapping does not contain these clusters: ",
      paste(absent, collapse = ", ")
    )
  }
  
  mapped_values <- unname(mapping[as.character(Idents(object))])
  
  if (anyNA(mapped_values)) {
    stop("One or more cells could not be assigned an annotation.")
  }
  
  object[[metadata_column]] <- mapped_values
  
  Idents(object) <- metadata_column
  object
}


## =========================================================
## 5. Read and merge the 10X datasets
## =========================================================

merged_checkpoint <- file.path(
  checkpoint_dir,
  "00_merged_raw.rds"
)

if (file.exists(merged_checkpoint)) {
  
  message("Loading merged raw-data checkpoint.")
  combined <- readRDS(merged_checkpoint)
  
} else {
  
  all_files <- list.files(
    data_dir,
    full.names = TRUE
  )
  
  gz_files <- all_files[
    grepl("\\.gz$", all_files, ignore.case = TRUE)
  ]
  
  if (length(gz_files) == 0L) {
    stop("No compressed 10X files were found in: ", data_dir)
  }
  
  prefixes <- unique(
    sub(
      "_barcodes.*|_features.*|_matrix.*",
      "",
      basename(gz_files)
    )
  )
  
  prefixes <- prefixes[nzchar(prefixes)]
  
  if (length(prefixes) == 0L) {
    stop("No sample prefixes could be extracted.")
  }
  
  message("Samples detected: ", length(prefixes))
  message(paste(prefixes, collapse = "\n"))
  
  seurat_list <- lapply(prefixes, function(prefix) {
    
    message("Reading sample: ", prefix)
    
    tmpdir <- tempfile(
      pattern = paste0("tenx_", prefix, "_")
    )
    
    dir.create(tmpdir, recursive = TRUE)
    
    on.exit(
      unlink(tmpdir, recursive = TRUE, force = TRUE),
      add = TRUE
    )
    
    escaped_prefix <- gsub(
      "([][{}()+*^$|\\\\?.])",
      "\\\\\\1",
      prefix
    )
    
    sample_files <- list.files(
      data_dir,
      pattern = paste0("^", escaped_prefix, ".*\\.gz$"),
      full.names = TRUE
    )
    
    barcode_file <- sample_files[
      grepl("barcodes", basename(sample_files),
            ignore.case = TRUE)
    ]
    
    feature_file <- sample_files[
      grepl("features", basename(sample_files),
            ignore.case = TRUE)
    ]
    
    matrix_file <- sample_files[
      grepl("matrix", basename(sample_files),
            ignore.case = TRUE)
    ]
    
    if (length(barcode_file) != 1L ||
        length(feature_file) != 1L ||
        length(matrix_file) != 1L) {
      
      stop(
        "Sample ", prefix,
        " must have exactly one barcode, feature and matrix file.\n",
        "Barcodes found: ", length(barcode_file), "\n",
        "Features found: ", length(feature_file), "\n",
        "Matrices found: ", length(matrix_file)
      )
    }
    
    copied <- c(
      file.copy(
        barcode_file,
        file.path(tmpdir, "barcodes.tsv.gz"),
        overwrite = TRUE
      ),
      file.copy(
        feature_file,
        file.path(tmpdir, "features.tsv.gz"),
        overwrite = TRUE
      ),
      file.copy(
        matrix_file,
        file.path(tmpdir, "matrix.mtx.gz"),
        overwrite = TRUE
      )
    )
    
    if (!all(copied)) {
      stop("Failed to copy one or more files for sample: ", prefix)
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
          ", but no 'Gene Expression' matrix was found."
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
  })
  
  names(seurat_list) <- prefixes
  
  combined <- merge(
    x = seurat_list[[1]],
    y = seurat_list[-1],
    add.cell.ids = prefixes,
    project = "GSE283562",
    merge.data = FALSE
  )
  
  saveRDS(combined, merged_checkpoint)
  
  rm(seurat_list)
  invisible(gc())
}


## =========================================================
## 6. QC and filtering
## =========================================================

qc_checkpoint <- file.path(
  checkpoint_dir,
  "01_postQC.rds"
)

if (file.exists(qc_checkpoint)) {
  
  message("Loading post-QC checkpoint.")
  combined <- readRDS(qc_checkpoint)
  
} else {
  
  mitochondrial_features <- grep(
    pattern = "^(MT-|mt-)",
    x = rownames(combined),
    value = TRUE
  )
  
  message(
    "Mitochondrial genes matching ^MT- or ^mt-: ",
    length(mitochondrial_features)
  )
  
  if (length(mitochondrial_features) == 0L) {
    
    warning(
      "No mitochondrial gene symbols matched ^MT- or ^mt-. ",
      "percent.mt will be set to zero. Inspect the feature identifiers."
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
    file.path(plot_dir, "QC_scatter_before_filtering.pdf"),
    qc_plot_1 + qc_plot_2,
    width = 18,
    height = 8
  )
  
  qc_summary_before <- combined@meta.data |>
    group_by(sample_id) |>
    summarise(
      cells = n(),
      median_nCount_RNA = median(nCount_RNA),
      median_nFeature_RNA = median(nFeature_RNA),
      median_percent_mt = median(percent.mt),
      .groups = "drop"
    )
  
  write.csv(
    qc_summary_before,
    file.path(plot_dir, "QC_summary_before_filtering.csv"),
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
    group_by(sample_id) |>
    summarise(
      cells = n(),
      median_nCount_RNA = median(nCount_RNA),
      median_nFeature_RNA = median(nFeature_RNA),
      median_percent_mt = median(percent.mt),
      .groups = "drop"
    )
  
  write.csv(
    qc_summary_after,
    file.path(plot_dir, "QC_summary_after_filtering.csv"),
    row.names = FALSE
  )
  
  saveRDS(combined, qc_checkpoint)
}


## =========================================================
## 7. SCTransform with glmGamPoi
## =========================================================

sct_checkpoint <- file.path(
  checkpoint_dir,
  "02_postSCT.rds"
)

if (file.exists(sct_checkpoint)) {
  
  message("Loading post-SCT checkpoint.")
  combined <- readRDS(sct_checkpoint)
  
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
  
  saveRDS(combined, sct_checkpoint)
}

DefaultAssay(combined) <- "SCT"


## =========================================================
## 8. Broad immune-cell clustering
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

broad_umap <- DimPlot(
  combined,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE
)

save_pdf(
  file.path(plot_dir, "UMAP_broad_clusters.pdf"),
  broad_umap,
  width = 11,
  height = 9
)


## =========================================================
## 9. Broad lineage scoring
##
## This is used to separate lymphoid and myeloid cells.
## The resulting split must still be inspected biologically.
## =========================================================

lineage_checkpoint <- file.path(
  checkpoint_dir,
  "04_broad_lineage_scored.rds"
)

if (file.exists(lineage_checkpoint)) {
  
  combined <- readRDS(lineage_checkpoint)
  
} else {
  
  lineage_markers <- list(
    lymphoid = c(
      "CD3D", "CD3E", "TRAC",
      "CD247", "LCK",
      "MS4A1", "CD79A", "CD79B",
      "CD74", "TRDC", "NKG7"
    ),
    myeloid = c(
      "LYZ", "LST1", "TYROBP",
      "FCER1G", "CTSS",
      "C1QA", "C1QB", "C1QC",
      "S100A8", "S100A9",
      "FCER1A", "CLEC9A"
    )
  )
  
  available_lineage_markers <- get_present_markers(
    combined,
    lineage_markers,
    assay = "SCT"
  )
  
  if (!all(c("lymphoid", "myeloid") %in%
           names(available_lineage_markers))) {
    
    stop(
      "Insufficient lymphoid or myeloid markers were found ",
      "in the SCT assay."
    )
  }
  
  combined <- AddModuleScore(
    object = combined,
    features = available_lineage_markers["lymphoid"],
    assay = "SCT",
    name = "lymphoid_score_",
    seed = 1234
  )
  
  combined <- AddModuleScore(
    object = combined,
    features = available_lineage_markers["myeloid"],
    assay = "SCT",
    name = "myeloid_score_",
    seed = 1234
  )
  
  combined$broad_lineage <- ifelse(
    combined$lymphoid_score_1 >
      combined$myeloid_score_1,
    "Lymphoid",
    "Myeloid"
  )
  
  combined$broad_lineage <- factor(
    combined$broad_lineage,
    levels = c("Lymphoid", "Myeloid")
  )
  
  saveRDS(combined, lineage_checkpoint)
}

lineage_umap <- DimPlot(
  combined,
  reduction = "umap",
  group.by = "broad_lineage",
  label = TRUE,
  repel = TRUE
)

save_pdf(
  file.path(plot_dir, "UMAP_broad_lineages.pdf"),
  lineage_umap,
  width = 10,
  height = 8
)


## =========================================================
## 10. Create lineage-specific objects
## =========================================================

lymphoid_checkpoint <- file.path(
  checkpoint_dir,
  "05_lymphoid_reclustered.rds"
)

myeloid_checkpoint <- file.path(
  checkpoint_dir,
  "06_myeloid_reclustered.rds"
)

lymphoid <- subset(
  combined,
  subset = broad_lineage == "Lymphoid"
)

myeloid <- subset(
  combined,
  subset = broad_lineage == "Myeloid"
)

if (ncol(lymphoid) == 0L) {
  stop("The lymphoid subset contains no cells.")
}

if (ncol(myeloid) == 0L) {
  stop("The myeloid subset contains no cells.")
}

DefaultAssay(lymphoid) <- "SCT"
DefaultAssay(myeloid) <- "SCT"

lymphoid <- run_reclustering(
  object = lymphoid,
  checkpoint_file = lymphoid_checkpoint,
  dims = 1:20,
  resolution = 0.5,
  npcs = 30
)

myeloid <- run_reclustering(
  object = myeloid,
  checkpoint_file = myeloid_checkpoint,
  dims = 1:20,
  resolution = 0.5,
  npcs = 30
)


## =========================================================
## 11. Figure 4A lymphocyte annotations
##
## These labels reproduce Figure 4A:
##
## C0 CD4+ T cells -1
## C1 CD8a+/NK
## C2 CD8b+/NK
## C3 CD4+ T cells -2
## C4 CD8ab+/NK
## C5 T cell doublets
## C6 Proliferative T cells
## C7 B cells
## C8 gamma-delta T cells
## C9 IFN responsive T cells
## =========================================================

figure4_mapping <- c(
  "0" = "CD4+ T cells-1",
  "1" = "CD8a+/NK",
  "2" = "CD8b+/NK",
  "3" = "CD4+ T cells-2",
  "4" = "CD8ab+/NK",
  "5" = "T cell doublets",
  "6" = "Proliferative T cells",
  "7" = "B cells",
  "8" = "gamma-delta T cells",
  "9" = "IFN responsive T cells"
)

## Preserve the numeric reclustering identity.
lymphoid$figure4_cluster <- paste0(
  "C",
  as.character(Idents(lymphoid))
)

lymphoid <- annotate_by_cluster(
  object = lymphoid,
  mapping = figure4_mapping,
  metadata_column = "cell_type",
  expected_clusters = 10L
)

lymphoid$lineage <- "Lymphoid"

figure4_order <- unname(figure4_mapping)

lymphoid$cell_type <- factor(
  lymphoid$cell_type,
  levels = figure4_order
)

Idents(lymphoid) <- "cell_type"


## =========================================================
## 12. Figure 4 marker validation
## =========================================================

figure4_markers <- list(
  `Pan-T cells` = c("CD3D", "CD3E", "TRAC"),
  `CD4 T cells` = c("CD4", "IL7R", "LTB", "KLRB1"),
  `CD8a/NK` = c("CD8A", "NKG7", "GNLY", "KLRD1"),
  `CD8b/NK` = c("CD8B", "GZMA", "GZMB", "PRF1"),
  `CD8ab/NK` = c("CD8A", "CD8B", "NKG7", "GZMK"),
  `Proliferation` = c("MKI67", "TOP2A", "STMN1"),
  `B cells` = c("MS4A1", "CD79A", "CD79B", "CD74"),
  `Gamma-delta T cells` = c("TRDC", "TRGC1", "TRGC2"),
  `IFN response` = c(
    "IFI6", "IFI27", "IFIT3",
    "ISG15", "MX1", "MX2"
  )
)

figure4_markers_present <- get_present_markers(
  lymphoid,
  figure4_markers,
  assay = "SCT"
)

figure4_dotplot <- DotPlot(
  lymphoid,
  features = figure4_markers_present,
  assay = "SCT",
  group.by = "cell_type"
) +
  RotatedAxis() +
  theme(
    axis.text.y = element_text(size = 9)
  )

save_pdf(
  file.path(plot_dir, "Figure4_lymphocyte_marker_dotplot.pdf"),
  figure4_dotplot,
  width = 18,
  height = 9
)

figure4_umap <- DimPlot(
  lymphoid,
  reduction = "umap",
  group.by = "cell_type",
  label = TRUE,
  repel = TRUE
)

save_pdf(
  file.path(plot_dir, "Figure4A_lymphocyte_UMAP.pdf"),
  figure4_umap,
  width = 13,
  height = 10
)

saveRDS(
  lymphoid,
  file.path(checkpoint_dir, "07_lymphoid_annotated.rds")
)


## =========================================================
## 13. Figure 6A myeloid cluster identities
##
## Figure 6A itself displays C0-C16 cluster identities.
## These are retained exactly in `figure6_cluster`.
##
## The descriptive names below are based on Figure 6B-C
## marker patterns. Explicitly named in the article:
##
## C9  = Mac-IFN
## C13 = pDC
## C16 = IDO+ cDC3
##
## Other names are descriptive marker-based annotations and
## should be confirmed with the generated marker plots.
## =========================================================

figure6_cluster_mapping <- setNames(
  paste0("C", 0:16),
  as.character(0:16)
)

figure6_descriptive_mapping <- c(
  "0"  = "MARCO+ macrophages",
  "1"  = "APOE+ macrophages",
  "2"  = "C1QC+ macrophages",
  "3"  = "CLEC9A+ cDC1",
  "4"  = "CXCL8+ inflammatory macrophages",
  "5"  = "FCER1A+ CD1C+ cDC2",
  "6"  = "CCL3+ activated macrophages",
  "7"  = "MRC1+ macrophages",
  "8"  = "CD163+ macrophages",
  "9"  = "Mac-IFN",
  "10" = "IFI27+ IFN-responsive myeloid cells",
  "11" = "TMEM176A/B+ dendritic cells",
  "12" = "S100A9+ inflammatory monocytes",
  "13" = "pDC",
  "14" = "Proliferative myeloid cells",
  "15" = "CD163+ C1QC+ macrophages",
  "16" = "IDO+ cDC3"
)

current_myeloid_clusters <- levels(Idents(myeloid))

if (length(current_myeloid_clusters) != 17L) {
  stop(
    "The myeloid object contains ",
    length(current_myeloid_clusters),
    " clusters rather than the 17 clusters shown in Figure 6A.\n",
    "Current clusters: ",
    paste(current_myeloid_clusters, collapse = ", "),
    "\nAdjust the myeloid clustering resolution and inspect markers ",
    "before applying Figure 6 labels."
  )
}

missing_figure6_clusters <- setdiff(
  current_myeloid_clusters,
  names(figure6_cluster_mapping)
)

if (length(missing_figure6_clusters) > 0L) {
  stop(
    "Figure 6 mapping is missing these clusters: ",
    paste(missing_figure6_clusters, collapse = ", ")
  )
}

myeloid$figure6_cluster <- unname(
  figure6_cluster_mapping[
    as.character(Idents(myeloid))
  ]
)

myeloid$myeloid_cell_type <- unname(
  figure6_descriptive_mapping[
    as.character(Idents(myeloid))
  ]
)

myeloid$cell_type <- myeloid$myeloid_cell_type
myeloid$lineage <- "Myeloid"

myeloid$figure6_cluster <- factor(
  myeloid$figure6_cluster,
  levels = paste0("C", 0:16)
)

myeloid$cell_type <- factor(
  myeloid$cell_type,
  levels = unname(figure6_descriptive_mapping)
)


## =========================================================
## 14. Figure 6 marker validation
## =========================================================

figure6_markers <- list(
  `Macrophage core` = c(
    "CD163", "MRC1", "MARCO",
    "APOE", "C1QA", "C1QB", "C1QC"
  ),
  `Inflammatory myeloid` = c(
    "IL1B", "CXCL8", "S100A8",
    "S100A9", "CCL3"
  ),
  `Mac-IFN` = c(
    "IFI27", "ISG15", "IFI6",
    "IFIT3", "IFIT5", "CXCL10"
  ),
  `pDC` = c(
    "GZMB", "JCHAIN", "IRF7",
    "GZMB", "DERL3"
  ),
  `cDC1` = c(
    "CLEC9A", "FLT3", "BATF3", "XCR1"
  ),
  `cDC2/cDC3` = c(
    "FCER1A", "CD1C",
    "TMEM176A", "TMEM176B",
    "IDO1", "FLT3"
  ),
  `Proliferation` = c(
    "MKI67", "TOP2A", "STMN1"
  )
)

figure6_markers_present <- get_present_markers(
  myeloid,
  figure6_markers,
  assay = "SCT"
)

figure6_dotplot <- DotPlot(
  myeloid,
  features = figure6_markers_present,
  assay = "SCT",
  group.by = "figure6_cluster"
) +
  RotatedAxis()

save_pdf(
  file.path(plot_dir, "Figure6_myeloid_marker_dotplot.pdf"),
  figure6_dotplot,
  width = 20,
  height = 9
)

figure6_cluster_umap <- DimPlot(
  myeloid,
  reduction = "umap",
  group.by = "figure6_cluster",
  label = TRUE,
  repel = TRUE
)

save_pdf(
  file.path(plot_dir, "Figure6A_myeloid_clusters_UMAP.pdf"),
  figure6_cluster_umap,
  width = 13,
  height = 10
)

figure6_named_umap <- DimPlot(
  myeloid,
  reduction = "umap",
  group.by = "cell_type",
  label = TRUE,
  repel = TRUE
)

save_pdf(
  file.path(plot_dir, "Figure6A_myeloid_descriptive_UMAP.pdf"),
  figure6_named_umap,
  width = 16,
  height = 11
)

saveRDS(
  myeloid,
  file.path(checkpoint_dir, "08_myeloid_annotated.rds")
)


## =========================================================
## 15. Combine annotated lineage objects
## =========================================================

annotated_combined <- merge(
  x = lymphoid,
  y = myeloid,
  add.cell.ids = c("LYM", "MYE"),
  project = "GSE283562_annotated",
  merge.data = TRUE
)

annotated_combined$cell_type <- factor(
  annotated_combined$cell_type
)

saveRDS(
  annotated_combined,
  file.path(
    checkpoint_dir,
    "09_combined_lymphoid_myeloid_annotated.rds"
  )
)


## =========================================================
## 16. Export cell annotation table
## =========================================================

annotation_table <- annotated_combined@meta.data |>
  tibble::rownames_to_column("cell_barcode") |>
  select(
    cell_barcode,
    sample_id,
    lineage,
    cell_type,
    any_of("figure4_cluster"),
    any_of("figure6_cluster"),
    nCount_RNA,
    nFeature_RNA,
    percent.mt
  )

write.csv(
  annotation_table,
  file.path(
    "output",
    "cell_annotations_figure4_figure6.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 17. Cell numbers by sample and cell type
## =========================================================

cell_numbers <- annotated_combined@meta.data |>
  count(
    sample_id,
    lineage,
    cell_type,
    name = "n_cells"
  )

write.csv(
  cell_numbers,
  file.path(
    pseudobulk_dir,
    "cell_numbers_by_sample_and_cell_type.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 18. Sample metadata for pseudobulk DE
##
## Required columns:
##
## sample_id, group
##
## Recommended additional columns:
##
## animal_id, batch, timepoint
##
## Example:
##
## sample_id,group,animal_id
## GSM8666381_MAsigH_01,deltaSigH,MAsigH_01
## GSM8666382_MAsigH_03,deltaSigH,MAsigH_03
## ...
##
## Do not infer treatment from arbitrary substrings unless
## the file naming convention has been verified.
## =========================================================

sample_metadata_file <- file.path(
  metadata_dir,
  "sample_metadata.csv"
)

if (!file.exists(sample_metadata_file)) {
  
  metadata_template <- data.frame(
    sample_id = sort(
      unique(annotated_combined$sample_id)
    ),
    group = NA_character_,
    animal_id = NA_character_
  )
  
  write.csv(
    metadata_template,
    file.path(
      metadata_dir,
      "sample_metadata_TEMPLATE.csv"
    ),
    row.names = FALSE
  )
  
  warning(
    "Pseudobulk counts will be generated, but edgeR DE will not run ",
    "because metadata/sample_metadata.csv is absent. ",
    "A template has been written to ",
    "metadata/sample_metadata_TEMPLATE.csv."
  )
  
  run_edger <- FALSE
  
} else {
  
  sample_metadata <- read.csv(
    sample_metadata_file,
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
      "sample_metadata.csv is missing required columns: ",
      paste(missing_metadata_columns, collapse = ", ")
    )
  }
  
  if (anyDuplicated(sample_metadata$sample_id)) {
    stop("sample_metadata.csv contains duplicated sample_id values.")
  }
  
  missing_samples <- setdiff(
    unique(annotated_combined$sample_id),
    sample_metadata$sample_id
  )
  
  if (length(missing_samples) > 0L) {
    stop(
      "The following Seurat sample IDs are absent from ",
      "sample_metadata.csv:\n",
      paste(missing_samples, collapse = "\n")
    )
  }
  
  if (anyNA(sample_metadata$group) ||
      any(!nzchar(sample_metadata$group))) {
    
    stop(
      "The group column in sample_metadata.csv contains ",
      "missing or empty values."
    )
  }
  
  run_edger <- TRUE
}


## =========================================================
## 19. Pseudobulk aggregation
##
## Aggregate raw RNA counts by:
##
## sample_id x lineage x cell_type
## =========================================================

DefaultAssay(annotated_combined) <- "RNA"

## Seurat v5 may contain multiple RNA layers after merging.
if ("JoinLayers" %in% getNamespaceExports("SeuratObject")) {
  annotated_combined <- JoinLayers(
    annotated_combined,
    assay = "RNA"
  )
}

annotated_combined$pb_group <- paste(
  annotated_combined$sample_id,
  annotated_combined$lineage,
  annotated_combined$cell_type,
  sep = "|||"
)

pseudobulk_list <- AggregateExpression(
  object = annotated_combined,
  assays = "RNA",
  group.by = "pb_group",
  layer = "counts",
  return.seurat = FALSE,
  verbose = TRUE
)

pb_counts <- pseudobulk_list$RNA

saveRDS(
  pb_counts,
  file.path(
    pseudobulk_dir,
    "pseudobulk_counts_sample_lineage_celltype.rds"
  )
)

write.csv(
  as.data.frame(as.matrix(pb_counts)),
  file.path(
    pseudobulk_dir,
    "pseudobulk_counts_sample_lineage_celltype.csv"
  ),
  row.names = TRUE
)


## =========================================================
## 20. Parse pseudobulk column metadata
## =========================================================

pb_components <- strsplit(
  colnames(pb_counts),
  split = "\\|\\|\\|"
)

component_lengths <- lengths(pb_components)

if (any(component_lengths != 3L)) {
  stop(
    "One or more pseudobulk column names could not be parsed ",
    "into sample_id, lineage and cell_type."
  )
}

pb_meta <- do.call(
  rbind,
  pb_components
) |>
  as.data.frame(stringsAsFactors = FALSE)

colnames(pb_meta) <- c(
  "sample_id",
  "lineage",
  "cell_type"
)

rownames(pb_meta) <- colnames(pb_counts)

if (run_edger) {
  
  pb_meta <- pb_meta |>
    left_join(
      sample_metadata,
      by = "sample_id"
    )
  
  if (anyNA(pb_meta$group)) {
    stop(
      "At least one pseudobulk library could not be matched ",
      "to the sample metadata."
    )
  }
}

write.csv(
  pb_meta,
  file.path(
    pseudobulk_dir,
    "pseudobulk_library_metadata.csv"
  ),
  row.names = TRUE
)


## =========================================================
## 21. edgeR pseudobulk DE by cell type
##
## The default model compares levels of `group`.
##
## For two groups, the second factor level is tested relative
## to the first. Set the reference explicitly in the metadata
## or below.
##
## Add animal_id or batch to the design where appropriate.
## =========================================================

if (run_edger) {
  
  edgeR_checkpoint <- file.path(
    pseudobulk_dir,
    "edgeR_all_celltypes.rds"
  )
  
  if (file.exists(edgeR_checkpoint)) {
    
    message("Loading existing edgeR results.")
    edgeR_results <- readRDS(edgeR_checkpoint)
    
  } else {
    
    edgeR_results <- list()
    
    cell_types <- sort(
      unique(pb_meta$cell_type)
    )
    
    for (ct in cell_types) {
      
      message("edgeR analysis: ", ct)
      
      selected <- pb_meta$cell_type == ct
      
      ct_meta <- droplevels(
        pb_meta[selected, , drop = FALSE]
      )
      
      ct_counts <- pb_counts[
        ,
        selected,
        drop = FALSE
      ]
      
      ## Require at least two biological groups.
      ct_meta$group <- factor(ct_meta$group)
      
      if (nlevels(ct_meta$group) < 2L) {
        warning(
          "Skipping ", ct,
          ": fewer than two group levels."
        )
        next
      }
      
      group_sizes <- table(ct_meta$group)
      
      if (any(group_sizes < 2L)) {
        warning(
          "Skipping ", ct,
          ": at least one group has fewer than two ",
          "pseudobulk biological replicates."
        )
        next
      }
      
      y <- DGEList(
        counts = ct_counts,
        samples = ct_meta
      )
      
      ## Example design:
      ## ~ group
      ##
      ## For repeated samples from animals, use:
      ## ~ animal_id + group
      ##
      ## For known batch effects:
      ## ~ batch + group
      
      if ("animal_id" %in% colnames(ct_meta) &&
          all(!is.na(ct_meta$animal_id)) &&
          all(nzchar(ct_meta$animal_id))) {
        
        ct_meta$animal_id <- factor(ct_meta$animal_id)
        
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
      
      if (sum(keep_genes) == 0L) {
        warning(
          "Skipping ", ct,
          ": no genes passed filterByExpr."
        )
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
        design = design,
        robust = TRUE
      )
      
      fit <- glmQLFit(
        y,
        design = design,
        robust = TRUE
      )
      
      group_columns <- grep(
        "^group",
        colnames(design)
      )
      
      if (length(group_columns) != 1L) {
        warning(
          "Skipping ", ct,
          ": expected one group coefficient, but found ",
          length(group_columns),
          ". Design columns: ",
          paste(colnames(design), collapse = ", ")
        )
        next
      }
      
      qlf <- glmQLFTest(
        fit,
        coef = group_columns
      )
      
      result <- topTags(
        qlf,
        n = Inf,
        sort.by = "PValue"
      )$table
      
      result$gene <- rownames(result)
      result$cell_type <- ct
      result$lineage <- unique(ct_meta$lineage)
      result$coefficient <- colnames(design)[group_columns]
      
      result <- result |>
        relocate(
          gene,
          lineage,
          cell_type,
          coefficient
        )
      
      safe_ct_name <- gsub(
        "[^A-Za-z0-9._-]+",
        "_",
        ct
      )
      
      write.csv(
        result,
        file.path(
          pseudobulk_dir,
          paste0("edgeR_", safe_ct_name, ".csv")
        ),
        row.names = FALSE
      )
      
      edgeR_results[[ct]] <- result
    }
    
    saveRDS(
      edgeR_results,
      edgeR_checkpoint
    )
  }
  
  if (length(edgeR_results) > 0L) {
    
    edgeR_combined <- bind_rows(
      edgeR_results
    )
    
    write.csv(
      edgeR_combined,
      file.path(
        pseudobulk_dir,
        "edgeR_all_celltypes.csv"
      ),
      row.names = FALSE
    )
    
    saveRDS(
      edgeR_combined,
      file.path(
        pseudobulk_dir,
        "edgeR_all_celltypes_combined.rds"
      )
    )
  }
}


## =========================================================
## 22. Final saves and cleanup
## =========================================================

saveRDS(
  lymphoid,
  file.path(
    "output",
    "NHP_Figure4_lymphocytes_annotated.rds"
  )
)

saveRDS(
  myeloid,
  file.path(
    "output",
    "NHP_Figure6_myeloid_annotated.rds"
  )
)

saveRDS(
  annotated_combined,
  file.path(
    "output",
    "NHP_Figure4_Figure6_annotated_combined.rds"
  )
)

plan(sequential)

message("Pipeline completed successfully: ", Sys.time())

quit(
  save = "no",
  status = 0
)