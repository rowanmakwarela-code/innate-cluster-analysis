############################################################
## NHP BAL lymphocyte scRNA-seq pipeline
##
## - Reads multiple 10X matrices
## - Performs QC filtering
## - SCTransform with glmGamPoi
## - PCA, clustering, UMAP and t-SNE
## - Figure 4A-compatible cluster annotation
## - Marker validation
## - Sample × cell-type pseudobulk aggregation
## - edgeR pseudobulk differential expression
## - Checkpointed for SLURM/HPC execution
############################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(glmGamPoi)
  library(dplyr)
  library(Matrix)
  library(edgeR)
  library(ggplot2)
  library(patchwork)
  library(future)
})

## =========================================================
## 1. Global settings
## =========================================================

set.seed(1234)

options(stringsAsFactors = FALSE)

options(error = function() {
  message("\n========== FATAL R ERROR ==========")
  traceback(2)
  quit(save = "no", status = 1)
})

message("Pipeline started: ", Sys.time())
message("Working directory: ", getwd())

## =========================================================
## 2. Paths
## =========================================================

data_dir      <- "data/GSM8666381"
checkpoint_dir <- "checkpoints"
plot_dir       <- "output/plots"
pseudobulk_dir <- "output/pseudobulk"

dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(pseudobulk_dir, recursive = TRUE, showWarnings = FALSE)

if (!dir.exists(data_dir)) {
  stop("Data directory does not exist: ", normalizePath(data_dir, mustWork = FALSE))
}

## =========================================================
## 3. Configure future for SLURM
## =========================================================

options(future.globals.maxSize = 20 * 1024^3)  # 20 GiB

n_workers <- suppressWarnings(
  as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))
)

if (is.na(n_workers) || n_workers < 1L) {
  n_workers <- 1L
}

message("Future workers: ", n_workers)

## Multicore is suitable for a single Linux SLURM node.
## Use sequential if only one CPU was allocated.
if (n_workers > 1L) {
  plan(multicore, workers = n_workers)
} else {
  plan(sequential)
}

## =========================================================
## 4. Read and merge 10X samples
## =========================================================

merged_checkpoint <- file.path(checkpoint_dir, "00_merged_raw.rds")

if (!file.exists(merged_checkpoint)) {
  
  message("Reading 10X matrices...")
  
  files <- list.files(
    data_dir,
    pattern = "\\.(gz|mtx|tsv)$",
    full.names = TRUE
  )
  
  if (length(files) == 0L) {
    stop("No matrix, feature or barcode files found in: ", data_dir)
  }
  
  prefixes <- unique(
    sub(
      "_barcodes.*|_features.*|_matrix.*",
      "",
      basename(files)
    )
  )
  
  prefixes <- prefixes[nzchar(prefixes)]
  
  if (length(prefixes) == 0L) {
    stop("No sample prefixes could be extracted from the filenames.")
  }
  
  message("Detected ", length(prefixes), " samples.")
  
  seurat_list <- lapply(prefixes, function(prefix) {
    
    message("Reading sample: ", prefix)
    
    ## Escape regular-expression characters in the prefix
    prefix_regex <- gsub(
      "([][{}()+*^$|\\\\?.])",
      "\\\\\\1",
      prefix
    )
    
    sample_files <- list.files(
      data_dir,
      pattern = paste0("^", prefix_regex, ".*\\.gz$"),
      full.names = TRUE
    )
    
    barcode_file <- sample_files[grepl("barcodes", basename(sample_files))]
    feature_file <- sample_files[grepl("features", basename(sample_files))]
    matrix_file  <- sample_files[grepl("matrix", basename(sample_files))]
    
    if (
      length(barcode_file) != 1L ||
      length(feature_file) != 1L ||
      length(matrix_file) != 1L
    ) {
      stop(
        "Sample ", prefix,
        " must have exactly one barcode, one feature and one matrix file. ",
        "Found: barcodes=", length(barcode_file),
        ", features=", length(feature_file),
        ", matrices=", length(matrix_file)
      )
    }
    
    tmpdir <- tempfile(pattern = paste0("tenx_", prefix, "_"))
    dir.create(tmpdir, recursive = TRUE)
    
    on.exit(
      unlink(tmpdir, recursive = TRUE, force = TRUE),
      add = TRUE
    )
    
    copy_ok <- c(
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
    
    if (!all(copy_ok)) {
      stop("Could not copy all files for sample: ", prefix)
    }
    
    counts <- Read10X(
      data.dir = tmpdir,
      gene.column = 2,
      unique.features = TRUE
    )
    
    ## Read10X can return a list if more than one feature type exists
    if (is.list(counts)) {
      if ("Gene Expression" %in% names(counts)) {
        counts <- counts[["Gene Expression"]]
      } else {
        stop(
          "Read10X returned multiple assays for ", prefix,
          " but no 'Gene Expression' matrix was found."
        )
      }
    }
    
    obj <- CreateSeuratObject(
      counts = counts,
      project = prefix,
      min.cells = 0,
      min.features = 0
    )
    
    obj$sample_id <- prefix
    
    unlink(tmpdir, recursive = TRUE, force = TRUE)
    
    return(obj)
  })
  
  names(seurat_list) <- prefixes
  
  if (length(seurat_list) == 1L) {
    combined <- seurat_list[[1]]
  } else {
    combined <- merge(
      x = seurat_list[[1]],
      y = seurat_list[-1],
      add.cell.ids = prefixes,
      project = "GSE283562"
    )
  }
  
  saveRDS(
    combined,
    merged_checkpoint,
    compress = FALSE
  )
  
  rm(seurat_list)
  gc()
  
} else {
  
  message("Loading merged checkpoint: ", merged_checkpoint)
  combined <- readRDS(merged_checkpoint)
}

message(
  "Merged object: ",
  nrow(combined), " genes × ",
  ncol(combined), " cells"
)

## =========================================================
## 5. QC metrics and filtering
## =========================================================

qc_checkpoint <- file.path(checkpoint_dir, "01_postQC.rds")

if (!file.exists(qc_checkpoint)) {
  
  message("Calculating QC metrics...")
  
  DefaultAssay(combined) <- "RNA"
  
  mitochondrial_features <- grep(
    pattern = "^(MT-|mt-)",
    x = rownames(combined),
    value = TRUE
  )
  
  if (length(mitochondrial_features) == 0L) {
    warning(
      "No genes beginning with MT- or mt- were found. ",
      "percent.mt will be set to zero. Verify the macaque gene annotation."
    )
    combined$percent.mt <- 0
  } else {
    combined[["percent.mt"]] <- PercentageFeatureSet(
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
  
  pdf(
    file.path(plot_dir, "01_QC_scatter_before_filtering.pdf"),
    width = 16,
    height = 7,
    useDingbats = FALSE
  )
  print(qc_plot1 + qc_plot2)
  dev.off()
  
  ## Retain cells passing the thresholds used in the working pipeline
  combined <- subset(
    combined,
    subset =
      nFeature_RNA > 200 &
      nFeature_RNA < 2500 &
      percent.mt < 5
  )
  
  if (ncol(combined) == 0L) {
    stop("No cells remained after QC filtering.")
  }
  
  write.csv(
    combined@meta.data,
    file.path(pseudobulk_dir, "cell_metadata_postQC.csv"),
    row.names = TRUE
  )
  
  saveRDS(
    combined,
    qc_checkpoint,
    compress = FALSE
  )
  
  gc()
  
} else {
  
  message("Loading QC checkpoint: ", qc_checkpoint)
  combined <- readRDS(qc_checkpoint)
}

message(
  "Post-QC object: ",
  nrow(combined), " genes × ",
  ncol(combined), " cells"
)

## =========================================================
## 6. SCTransform with glmGamPoi
## =========================================================

sct_checkpoint <- file.path(checkpoint_dir, "02_postSCT.rds")

if (!file.exists(sct_checkpoint)) {
  
  message("Running SCTransform...")
  
  combined <- SCTransform(
    object = combined,
    assay = "RNA",
    new.assay.name = "SCT",
    method = "glmGamPoi",
    vst.flavor = "v2",
    variable.features.n = 3000,
    conserve.memory = TRUE,
    return.only.var.genes = TRUE,
    verbose = TRUE
  )
  
  DefaultAssay(combined) <- "SCT"
  
  saveRDS(
    combined,
    sct_checkpoint,
    compress = FALSE
  )
  
  gc()
  
} else {
  
  message("Loading SCT checkpoint: ", sct_checkpoint)
  combined <- readRDS(sct_checkpoint)
  DefaultAssay(combined) <- "SCT"
}

## =========================================================
## 7. PCA, neighbors, clustering, UMAP and t-SNE
## =========================================================

cluster_checkpoint <- file.path(
  checkpoint_dir,
  "03_clustered_unannotated.rds"
)

if (!file.exists(cluster_checkpoint)) {
  
  message("Running PCA and clustering...")
  
  combined <- RunPCA(
    combined,
    assay = "SCT",
    npcs = 30,
    verbose = TRUE
  )
  
  combined <- FindNeighbors(
    combined,
    reduction = "pca",
    dims = 1:20,
    verbose = TRUE
  )
  
  combined <- FindClusters(
    combined,
    resolution = 0.5,
    random.seed = 1234,
    verbose = TRUE
  )
  
  combined <- RunUMAP(
    combined,
    reduction = "pca",
    dims = 1:20,
    seed.use = 1234,
    verbose = TRUE
  )
  
  combined <- RunTSNE(
    combined,
    reduction = "pca",
    dims = 1:20,
    seed.use = 1234,
    check_duplicates = FALSE,
    verbose = TRUE
  )
  
  Idents(combined) <- "seurat_clusters"
  
  pdf(
    file.path(plot_dir, "02_UMAP_numeric_clusters.pdf"),
    width = 9,
    height = 7,
    useDingbats = FALSE
  )
  print(
    DimPlot(
      combined,
      reduction = "umap",
      group.by = "seurat_clusters",
      label = TRUE,
      repel = TRUE
    )
  )
  dev.off()
  
  pdf(
    file.path(plot_dir, "03_tSNE_numeric_clusters.pdf"),
    width = 9,
    height = 7,
    useDingbats = FALSE
  )
  print(
    DimPlot(
      combined,
      reduction = "tsne",
      group.by = "seurat_clusters",
      label = TRUE,
      repel = TRUE
    )
  )
  dev.off()
  
  pdf(
    file.path(plot_dir, "04_PCA_elbow_plot.pdf"),
    width = 7,
    height = 6,
    useDingbats = FALSE
  )
  print(ElbowPlot(combined, ndims = 30))
  dev.off()
  
  saveRDS(
    combined,
    cluster_checkpoint,
    compress = FALSE
  )
  
  gc()
  
} else {
  
  message("Loading clustering checkpoint: ", cluster_checkpoint)
  combined <- readRDS(cluster_checkpoint)
  DefaultAssay(combined) <- "SCT"
  Idents(combined) <- "seurat_clusters"
}

## =========================================================
## 8. Marker panel corresponding to Figure 4B–C
## =========================================================

figure4_markers <- list(
  "General T-cell markers" = c(
    "CD3D",
    "CD4",
    "CD8A"
  ),
  "CD4/T-cell state markers" = c(
    "KLRB1",
    "S100A4",
    "HOPX"
  ),
  "CD8/NK cytotoxic markers" = c(
    "GZMA",
    "GZMB",
    "GZMK",
    "NKG7",
    "KLRD1",
    "PRF1"
  ),
  "Proliferation markers" = c(
    "MKI67",
    "TOP2A"
  ),
  "Gamma-delta T-cell markers" = c(
    "TRDC",
    "TRGC1"
  ),
  "B-cell markers" = c(
    "MS4A1",
    "CD79B"
  ),
  "IFN-response markers" = c(
    "IFI6",
    "IFIT3",
    "IFIT5",
    "ISG15",
    "MX1"
  ),
  "Myeloid contamination marker" = c(
    "LYZ"
  )
)

available_figure4_markers <- lapply(
  figure4_markers,
  function(x) intersect(x, rownames(combined))
)

available_figure4_markers <- available_figure4_markers[
  lengths(available_figure4_markers) > 0L
]

missing_figure4_markers <- setdiff(
  unique(unlist(figure4_markers)),
  rownames(combined)
)

if (length(missing_figure4_markers) > 0L) {
  writeLines(
    missing_figure4_markers,
    file.path(plot_dir, "Figure4_markers_not_found.txt")
  )
}

if (length(available_figure4_markers) > 0L) {
  
  pdf(
    file.path(plot_dir, "05_Figure4_marker_dotplot_numeric_clusters.pdf"),
    width = 15,
    height = 8,
    useDingbats = FALSE
  )
  
  print(
    DotPlot(
      combined,
      features = available_figure4_markers,
      assay = "SCT",
      group.by = "seurat_clusters"
    ) +
      RotatedAxis() +
      labs(
        title = "Figure 4 lymphocyte marker validation",
        x = "Marker gene",
        y = "Seurat cluster"
      )
  )
  
  dev.off()
}

## =========================================================
## 9. Figure 4A biological cluster identities
## =========================================================

## Exact labels shown for clusters C0–C9 in Figure 4A
cluster_to_celltype <- c(
  "0" = "CD4+ T cells-1",
  "1" = "CD8a+/NK",
  "2" = "CD8b+/NK",
  "3" = "CD4+ T cells-2",
  "4" = "CD8ab+/NK",
  "5" = "T cell doublets",
  "6" = "Proliferative T cells",
  "7" = "B cells",
  "8" = "\u03B3\u03B4 T cells",
  "9" = "IFN responsive T cells"
)

observed_clusters <- sort(
  unique(as.character(combined$seurat_clusters))
)

required_clusters <- names(cluster_to_celltype)

missing_clusters <- setdiff(
  required_clusters,
  observed_clusters
)

unexpected_clusters <- setdiff(
  observed_clusters,
  required_clusters
)

if (length(missing_clusters) > 0L) {
  stop(
    "The following Figure 4 clusters are absent from this analysis: ",
    paste(missing_clusters, collapse = ", "),
    ". Do not apply the paper labels until the clustering reproduces C0-C9."
  )
}

if (length(unexpected_clusters) > 0L) {
  stop(
    "Additional clusters were produced that are not represented in Figure 4A: ",
    paste(unexpected_clusters, collapse = ", "),
    ". Review the clustering resolution or lymphocyte subsetting before annotation."
  )
}

combined$cell_type <- unname(
  cluster_to_celltype[
    as.character(combined$seurat_clusters)
  ]
)

cell_type_order <- unname(cluster_to_celltype)

combined$cell_type <- factor(
  combined$cell_type,
  levels = cell_type_order
)

Idents(combined) <- "cell_type"

## Verify cluster-to-cell-type mapping
annotation_table <- unique(
  combined@meta.data[, c("seurat_clusters", "cell_type")]
)

annotation_table <- annotation_table[
  order(as.numeric(as.character(annotation_table$seurat_clusters))),
  ,
  drop = FALSE
]

write.csv(
  annotation_table,
  file.path(pseudobulk_dir, "Figure4_cluster_annotation.csv"),
  row.names = FALSE
)

print(annotation_table)
print(table(combined$cell_type, useNA = "ifany"))

if (anyNA(combined$cell_type)) {
  stop("At least one cell received an NA cell-type annotation.")
}

## =========================================================
## 10. Annotated UMAP and t-SNE
## =========================================================

pdf(
  file.path(plot_dir, "06_UMAP_Figure4A_celltypes.pdf"),
  width = 12,
  height = 8,
  useDingbats = FALSE
)

print(
  DimPlot(
    combined,
    reduction = "umap",
    group.by = "cell_type",
    label = TRUE,
    repel = TRUE,
    label.size = 3
  ) +
    labs(title = "Figure 4A lymphocyte populations")
)

dev.off()

pdf(
  file.path(plot_dir, "07_tSNE_Figure4A_celltypes.pdf"),
  width = 12,
  height = 8,
  useDingbats = FALSE
)

print(
  DimPlot(
    combined,
    reduction = "tsne",
    group.by = "cell_type",
    label = TRUE,
    repel = TRUE,
    label.size = 3
  ) +
    labs(title = "Figure 4A lymphocyte populations")
)

dev.off()

## Marker dot plot using biological labels
if (length(available_figure4_markers) > 0L) {
  
  pdf(
    file.path(plot_dir, "08_Figure4_marker_dotplot_celltypes.pdf"),
    width = 16,
    height = 9,
    useDingbats = FALSE
  )
  
  print(
    DotPlot(
      combined,
      features = available_figure4_markers,
      assay = "SCT",
      group.by = "cell_type"
    ) +
      RotatedAxis() +
      labs(
        title = "Marker validation of Figure 4A cell types",
        x = "Marker gene",
        y = "Cell type"
      )
  )
  
  dev.off()
}

annotated_checkpoint <- file.path(
  checkpoint_dir,
  "04_Figure4A_annotated.rds"
)

saveRDS(
  combined,
  annotated_checkpoint,
  compress = FALSE
)

## =========================================================
## 11. Optional cluster markers for validation
## =========================================================

marker_file <- file.path(
  pseudobulk_dir,
  "cluster_markers_Figure4A.rds"
)

if (!file.exists(marker_file)) {
  
  message("Calculating cluster marker genes...")
  
  DefaultAssay(combined) <- "SCT"
  Idents(combined) <- "cell_type"
  
  ## SCT assays with multiple models may require preparation
  combined <- PrepSCTFindMarkers(
    combined,
    assay = "SCT",
    verbose = TRUE
  )
  
  cluster_markers <- FindAllMarkers(
    combined,
    assay = "SCT",
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.25,
    test.use = "wilcox",
    verbose = TRUE
  )
  
  saveRDS(
    cluster_markers,
    marker_file,
    compress = FALSE
  )
  
  write.csv(
    cluster_markers,
    file.path(
      pseudobulk_dir,
      "cluster_markers_Figure4A.csv"
    ),
    row.names = FALSE
  )
  
  rm(cluster_markers)
  gc()
}

## =========================================================
## 12. Prepare experimental-group metadata
## =========================================================

## edgeR requires the true biological group of each animal/sample.
##
## Preferred input:
## data/sample_metadata.csv
##
## Required columns:
## sample_id, group
##
## Optional columns:
## animal_id, batch, timepoint, sex, treatment
##
## Example:
## sample_id,group
## GSM8666381_MAsigH_01,BCG
## GSM8666382_MAsigH_03,BCG
## GSM8666393_MAsigH_04,deltaSigH

sample_metadata_file <- "data/sample_metadata.csv"

if (!file.exists(sample_metadata_file)) {
  
  metadata_template <- data.frame(
    sample_id = sort(unique(as.character(combined$sample_id))),
    group = NA_character_
  )
  
  write.csv(
    metadata_template,
    file.path(pseudobulk_dir, "sample_metadata_template.csv"),
    row.names = FALSE
  )
  
  stop(
    "edgeR cannot be run until biological treatment groups are supplied. ",
    "A template has been written to ",
    file.path(pseudobulk_dir, "sample_metadata_template.csv"),
    ". Complete the group column, save the file as ",
    sample_metadata_file,
    ", and rerun the script. Earlier checkpoints will be reused."
  )
}

sample_metadata <- read.csv(
  sample_metadata_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_metadata_columns <- c("sample_id", "group")

if (!all(required_metadata_columns %in% colnames(sample_metadata))) {
  stop(
    "The sample metadata file must contain columns: ",
    paste(required_metadata_columns, collapse = ", ")
  )
}

if (anyDuplicated(sample_metadata$sample_id)) {
  stop("sample_metadata.csv contains duplicated sample_id values.")
}

if (anyNA(sample_metadata$group) || any(sample_metadata$group == "")) {
  stop("The group column in sample_metadata.csv contains missing values.")
}

object_samples <- sort(unique(as.character(combined$sample_id)))
metadata_samples <- sort(unique(sample_metadata$sample_id))

missing_metadata <- setdiff(object_samples, metadata_samples)

if (length(missing_metadata) > 0L) {
  stop(
    "No sample metadata were found for: ",
    paste(missing_metadata, collapse = ", ")
  )
}

sample_metadata <- sample_metadata[
  match(object_samples, sample_metadata$sample_id),
  ,
  drop = FALSE
]

## =========================================================
## 13. Pseudobulk aggregation: sample × cell type
## =========================================================

DefaultAssay(combined) <- "RNA"

## Use a delimiter that does not occur in sample IDs or labels
pb_separator <- "___PB___"

if (
  any(grepl(pb_separator, combined$sample_id, fixed = TRUE)) ||
  any(grepl(pb_separator, as.character(combined$cell_type), fixed = TRUE))
) {
  stop("The pseudobulk separator occurs in sample_id or cell_type.")
}

combined$pseudobulk_id <- paste(
  combined$sample_id,
  as.character(combined$cell_type),
  sep = pb_separator
)

pb_checkpoint <- file.path(
  pseudobulk_dir,
  "pseudobulk_counts.rds"
)

pb_cell_counts_file <- file.path(
  pseudobulk_dir,
  "pseudobulk_cell_counts.csv"
)

if (!file.exists(pb_checkpoint)) {
  
  message("Aggregating raw RNA counts by sample and cell type...")
  
  pb_list <- AggregateExpression(
    combined,
    assays = "RNA",
    group.by = "pseudobulk_id",
    return.seurat = FALSE,
    verbose = TRUE
  )
  
  pb_counts <- pb_list[["RNA"]]
  
  saveRDS(
    pb_counts,
    pb_checkpoint,
    compress = FALSE
  )
  
  pb_cell_counts <- as.data.frame(
    table(
      sample_id = combined$sample_id,
      cell_type = combined$cell_type
    )
  )
  
  colnames(pb_cell_counts)[3] <- "n_cells"
  
  write.csv(
    pb_cell_counts,
    pb_cell_counts_file,
    row.names = FALSE
  )
  
} else {
  
  message("Loading pseudobulk counts: ", pb_checkpoint)
  pb_counts <- readRDS(pb_checkpoint)
}

## =========================================================
## 14. Pseudobulk column metadata
## =========================================================

pb_split <- strsplit(
  colnames(pb_counts),
  split = pb_separator,
  fixed = TRUE
)

split_lengths <- lengths(pb_split)

if (any(split_lengths != 2L)) {
  stop(
    "At least one pseudobulk column could not be separated into ",
    "sample_id and cell_type."
  )
}

pb_meta <- data.frame(
  pseudobulk_id = colnames(pb_counts),
  sample_id = vapply(pb_split, `[`, character(1), 1),
  cell_type = vapply(pb_split, `[`, character(1), 2),
  stringsAsFactors = FALSE
)

pb_meta <- left_join(
  pb_meta,
  sample_metadata,
  by = "sample_id"
)

if (anyNA(pb_meta$group)) {
  stop("Some pseudobulk columns could not be matched to treatment groups.")
}

rownames(pb_meta) <- pb_meta$pseudobulk_id

pb_meta$group <- factor(pb_meta$group)

write.csv(
  pb_meta,
  file.path(pseudobulk_dir, "pseudobulk_metadata.csv"),
  row.names = FALSE
)

## =========================================================
## 15. edgeR pseudobulk DE per cell type
## =========================================================

## Set the desired reference group here.
## For example, to estimate deltaSigH relative to BCG:
reference_group <- "BCG"

if (!(reference_group %in% levels(pb_meta$group))) {
  stop(
    "The requested edgeR reference group '", reference_group,
    "' is not present. Available groups are: ",
    paste(levels(pb_meta$group), collapse = ", ")
  )
}

pb_meta$group <- relevel(
  pb_meta$group,
  ref = reference_group
)

minimum_cells_per_pseudobulk <- 10L
minimum_samples_per_group <- 2L

pb_cell_counts <- read.csv(
  pb_cell_counts_file,
  stringsAsFactors = FALSE
)

results_list <- list()
skipped_celltypes <- list()

for (ct in cell_type_order) {
  
  message("\nRunning edgeR for: ", ct)
  
  ct_columns <- which(pb_meta$cell_type == ct)
  
  if (length(ct_columns) == 0L) {
    skipped_celltypes[[ct]] <- "No pseudobulk columns"
    next
  }
  
  ct_meta <- pb_meta[ct_columns, , drop = FALSE]
  ct_counts <- pb_counts[, ct_columns, drop = FALSE]
  
  ct_cell_numbers <- pb_cell_counts[
    pb_cell_counts$cell_type == ct,
    ,
    drop = FALSE
  ]
  
  ct_meta <- left_join(
    ct_meta,
    ct_cell_numbers,
    by = c("sample_id", "cell_type")
  )
  
  rownames(ct_meta) <- ct_meta$pseudobulk_id
  
  sufficient_cells <- !is.na(ct_meta$n_cells) &
    ct_meta$n_cells >= minimum_cells_per_pseudobulk
  
  ct_meta <- ct_meta[sufficient_cells, , drop = FALSE]
  ct_counts <- ct_counts[, rownames(ct_meta), drop = FALSE]
  
  if (ncol(ct_counts) < 4L) {
    skipped_celltypes[[ct]] <- paste0(
      "Fewer than four pseudobulk samples after requiring ",
      minimum_cells_per_pseudobulk,
      " cells per sample/cell type"
    )
    next
  }
  
  ct_meta$group <- droplevels(factor(ct_meta$group))
  
  samples_per_group <- table(ct_meta$group)
  
  if (
    length(samples_per_group) < 2L ||
    any(samples_per_group < minimum_samples_per_group)
  ) {
    skipped_celltypes[[ct]] <- paste0(
      "Insufficient biological replication: ",
      paste(
        names(samples_per_group),
        samples_per_group,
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
  
  design <- model.matrix(
    ~ 0 + group,
    data = y$samples
  )
  
  colnames(design) <- sub(
    "^group",
    "",
    colnames(design)
  )
  
  keep_genes <- filterByExpr(
    y,
    design = design
  )
  
  if (!any(keep_genes)) {
    skipped_celltypes[[ct]] <- "No genes passed filterByExpr"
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
  
  non_reference_groups <- setdiff(
    colnames(design),
    reference_group
  )
  
  celltype_results <- list()
  
  safe_ct <- gsub(
    "[^A-Za-z0-9]+",
    "_",
    ct
  )
  
  for (comparison_group in non_reference_groups) {
    
    contrast_vector <- rep(
      0,
      ncol(design)
    )
    
    names(contrast_vector) <- colnames(design)
    
    contrast_vector[comparison_group] <- 1
    contrast_vector[reference_group] <- -1
    
    qlf <- glmQLFTest(
      fit,
      contrast = contrast_vector
    )
    
    result <- topTags(
      qlf,
      n = Inf,
      sort.by = "PValue"
    )$table
    
    result$gene <- rownames(result)
    result$cell_type <- ct
    result$comparison <- paste0(
      comparison_group,
      "_vs_",
      reference_group
    )
    
    result <- result[, c(
      "gene",
      "cell_type",
      "comparison",
      setdiff(
        colnames(result),
        c("gene", "cell_type", "comparison")
      )
    )]
    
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
          safe_ct,
          "_",
          safe_comparison,
          ".csv"
        )
      ),
      row.names = FALSE
    )
    
    celltype_results[[result$comparison[1]]] <- result
  }
  
  results_list[[ct]] <- bind_rows(celltype_results)
}

if (length(results_list) > 0L) {
  
  final_results <- bind_rows(results_list)
  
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
  warning("No cell type produced an estimable edgeR comparison.")
}

if (length(skipped_celltypes) > 0L) {
  
  skipped_table <- data.frame(
    cell_type = names(skipped_celltypes),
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
## 16. Save final object and session information
## =========================================================

DefaultAssay(combined) <- "SCT"
Idents(combined) <- "cell_type"

saveRDS(
  combined,
  file.path(
    "output",
    "NHP_Figure4A_annotated_final.rds"
  ),
  compress = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path("output", "sessionInfo.txt")
)

plan(sequential)

message("Pipeline completed successfully: ", Sys.time())

quit(
  save = "no",
  status = 0
)