############################################################
## 08_build_myeloid_pseudobulk.R
##
## NHP BAL scRNA-seq
## Build raw-count pseudobulk libraries for the 17
## independently generated myeloid clusters.
##
## Aggregation unit:
##      biological sample x myeloid cluster
##
## IMPORTANT
## ---------------------------------------------------------
## - Uses RAW RNA counts.
## - Keeps all 17 myeloid clusters.
## - Does NOT apply the >=10-cell threshold.
## - Does NOT perform edgeR differential expression.
## - Does NOT rename clusters using Figure 6 identities.
## - Zero-cell sample x cluster combinations are recorded
##   in QC but cannot form pseudobulk libraries.
############################################################


## =========================================================
## 0. Packages
## =========================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(dplyr)
})


## =========================================================
## 1. Reproducibility / error handling
## =========================================================

set.seed(1234)

options(
  stringsAsFactors = FALSE,
  error = function() {
    message("\n========== FATAL R ERROR ==========")
    traceback(2)
    message("===================================\n")
    quit(save = "no", status = 1)
  }
)


message(
  "Building myeloid pseudobulk counts: ",
  Sys.time()
)

message(
  "Working directory: ",
  getwd()
)


## =========================================================
## 2. Input object
##
## Keep the same priority used for representation QC so
## Stage 1 and Stage 2 operate from the same source.
## =========================================================

input_candidates <- c(
  
  file.path(
    "checkpoints",
    "figure6A_identity_matching",
    "01_Figure6A_identity_scored.rds"
  ),
  
  file.path(
    "checkpoints",
    "figure6A_clean",
    "03_clean_myeloid_with_markers.rds"
  ),
  
  file.path(
    "output",
    "NHP_Figure6A_clean_myeloid.rds"
  )
)


existing_inputs <- input_candidates[
  file.exists(input_candidates)
]


if (length(existing_inputs) == 0L) {
  
  stop(
    "Could not find a clean Figure 6A myeloid object.\n",
    "Checked:\n",
    paste(
      input_candidates,
      collapse = "\n"
    )
  )
}


input_file <- existing_inputs[1]


message(
  "\nUsing input object: ",
  input_file
)


## =========================================================
## 3. Output directories
## =========================================================

output_dir <- file.path(
  "output",
  "myeloid_pseudobulk"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


## =========================================================
## 4. Load Seurat object
## =========================================================

message(
  "\n===== Loading clean myeloid object ====="
)


myeloid <- readRDS(
  input_file
)


message(
  "Cells in source object: ",
  ncol(myeloid)
)

message(
  "Features in source object: ",
  nrow(myeloid)
)


## =========================================================
## 5. Determine cluster variable
## =========================================================

metadata_columns <- colnames(
  myeloid@meta.data
)


if (
  "clean_cluster" %in%
  metadata_columns
) {
  
  cluster_column <- "clean_cluster"
  
} else if (
  "seurat_clusters" %in%
  metadata_columns
) {
  
  cluster_column <- "seurat_clusters"
  
} else {
  
  stop(
    "Neither clean_cluster nor seurat_clusters exists ",
    "in the Seurat metadata."
  )
}


message(
  "Cluster column used: ",
  cluster_column
)


myeloid$pb_cluster <- as.character(
  myeloid@meta.data[[cluster_column]])


## =========================================================
## 6. Define our 17 retained myeloid clusters
## =========================================================

retained_clusters <- c(
  "0", "1", "2", "3",
  "4", "5", "6", "7",
  "8", "9", "10", "11",
  "12", "13", "14", "15",
  "19"
)


available_clusters <- unique(
  myeloid$pb_cluster
)


missing_clusters <- setdiff(
  retained_clusters,
  available_clusters
)


if (
  length(missing_clusters) > 0L
) {
  
  stop(
    "Required myeloid clusters missing from object: ",
    paste(
      missing_clusters,
      collapse = ", "
    )
  )
}


## =========================================================
## 7. Subset to our 17 clusters
## =========================================================

myeloid17 <- subset(
  myeloid,
  subset =
    pb_cluster %in%
    retained_clusters
)


myeloid17$pb_cluster <- factor(
  myeloid17$pb_cluster,
  levels =
    retained_clusters
)


message(
  "\nCells retained across 17 clusters: ",
  ncol(myeloid17)
)


## =========================================================
## 8. Identify sample column
## =========================================================

sample_candidates <- c(
  "sample_id",
  "sample",
  "Sample",
  "orig.ident"
)


sample_column <- sample_candidates[
  sample_candidates %in%
    colnames(myeloid17@meta.data)
][1]


if (
  is.na(sample_column)
) {
  
  stop(
    "Could not identify sample column. Checked: ",
    paste(
      sample_candidates,
      collapse = ", "
    )
  )
}


message(
  "Sample column used: ",
  sample_column
)


myeloid17$pb_sample <- as.character(
  myeloid17@meta.data[[sample_column]])


## =========================================================
## 9. Extract GSM accession
## =========================================================

extract_gsm <- function(x) {
  
  result <- regmatches(
    x,
    regexpr(
      "GSM[0-9]+",
      x
    )
  )
  
  result[
    result == ""
  ] <- NA_character_
  
  result
}


myeloid17$GSM <- extract_gsm(
  myeloid17$pb_sample
)


if (
  anyNA(myeloid17$GSM)
) {
  
  bad_samples <- unique(
    myeloid17$pb_sample[
      is.na(
        myeloid17$GSM
      )
    ]
  )
  
  stop(
    "Could not extract GSM accession from:\n",
    paste(
      bad_samples,
      collapse = "\n"
    )
  )
}


## =========================================================
## 10. Experimental condition mapping
## =========================================================

sample_condition_map <- data.frame(
  
  GSM = paste0(
    "GSM",
    8666381:8666403
  ),
  
  condition = c(
    
    rep(
      "Naive",
      4
    ),
    
    rep(
      "BCG_postVac",
      4
    ),
    
    rep(
      "DeltaSigH_postVac",
      4
    ),
    
    rep(
      "Unvaccinated_postInf",
      3
    ),
    
    rep(
      "BCG_postInf",
      4
    ),
    
    rep(
      "DeltaSigH_postInf",
      4
    )
  ),
  
  stringsAsFactors = FALSE
)


condition_lookup <- setNames(
  sample_condition_map$condition,
  sample_condition_map$GSM
)


myeloid17$condition <- unname(
  condition_lookup[
    myeloid17$GSM
  ]
)


if (
  anyNA(myeloid17$condition)
) {
  
  unknown_samples <- unique(
    myeloid17$GSM[
      is.na(
        myeloid17$condition
      )
    ]
  )
  
  stop(
    "Condition mapping missing for:\n",
    paste(
      unknown_samples,
      collapse = "\n"
    )
  )
}


condition_levels <- c(
  "Naive",
  "BCG_postVac",
  "DeltaSigH_postVac",
  "Unvaccinated_postInf",
  "BCG_postInf",
  "DeltaSigH_postInf"
)


myeloid17$condition <- factor(
  myeloid17$condition,
  levels =
    condition_levels
)


## =========================================================
## 11. Check biological samples
## =========================================================

observed_samples <- myeloid17@meta.data |>
  transmute(
    sample_id =
      pb_sample,
    GSM =
      GSM,
    condition =
      as.character(condition)
  ) |>
  distinct() |>
  arrange(GSM)


message(
  "\nBiological samples detected: ",
  nrow(observed_samples)
)


if (
  nrow(observed_samples) != 23L
) {
  
  warning(
    "Expected 23 biological samples but detected ",
    nrow(observed_samples),
    "."
  )
}


write.csv(
  observed_samples,
  file.path(
    output_dir,
    "01_sample_condition_map.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 12. Count cells per sample x cluster
## =========================================================

cell_counts <- myeloid17@meta.data |>
  transmute(
    
    sample_id =
      pb_sample,
    
    GSM =
      GSM,
    
    condition =
      as.character(condition),
    
    cluster =
      as.character(pb_cluster)
    
  ) |>
  count(
    sample_id,
    GSM,
    condition,
    cluster,
    name = "n_cells"
  )


## =========================================================
## 13. Complete sample x cluster representation table
##
## Zero-cell combinations are retained here for QC.
## =========================================================

sample_cluster_qc <- observed_samples |>
  tidyr::crossing(
    cluster =
      retained_clusters
  ) |>
  left_join(
    
    cell_counts,
    
    by = c(
      "sample_id",
      "GSM",
      "condition",
      "cluster"
    )
    
  ) |>
  mutate(
    
    n_cells =
      tidyr::replace_na(
        n_cells,
        0L
      ),
    
    passes_5_cells =
      n_cells >= 5,
    
    passes_10_cells =
      n_cells >= 10,
    
    passes_20_cells =
      n_cells >= 20,
    
    passes_30_cells =
      n_cells >= 30,
    
    passes_50_cells =
      n_cells >= 50
  )


write.csv(
  sample_cluster_qc,
  file.path(
    output_dir,
    "02_sample_cluster_representation_QC.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 14. Retrieve RAW RNA counts
##
## IMPORTANT:
## We aggregate the RNA counts layer, not SCT data and not
## normalized expression.
## =========================================================

message(
  "\n===== Retrieving raw RNA counts ====="
)


if (
  !"RNA" %in%
  Assays(myeloid17)
) {
  
  stop(
    "RNA assay is absent from the Seurat object."
  )
}


DefaultAssay(myeloid17) <- "RNA"


rna_counts <- GetAssayData(
  myeloid17,
  assay = "RNA",
  layer = "counts"
)


message(
  "Raw count matrix dimensions: ",
  nrow(rna_counts),
  " genes x ",
  ncol(rna_counts),
  " cells"
)


message(
  "Count matrix class: ",
  paste(
    class(rna_counts),
    collapse = ", "
  )
)


if (
  !inherits(
    rna_counts,
    "sparseMatrix"
  )
) {
  
  warning(
    "RNA count matrix is not sparse. ",
    "Converting to sparse dgCMatrix."
  )
  
  rna_counts <- as(
    rna_counts,
    "dgCMatrix"
  )
}


## =========================================================
## 15. Verify cell alignment
## =========================================================

metadata <- myeloid17@meta.data


if (
  !identical(
    colnames(rna_counts),
    rownames(metadata)
  )
) {
  
  message(
    "Count columns and metadata rows are not identically ",
    "ordered. Reordering metadata to match count matrix."
  )
  
  metadata <- metadata[
    colnames(rna_counts),
    ,
    drop = FALSE
  ]
}


if (
  !identical(
    colnames(rna_counts),
    rownames(metadata)
  )
) {
  
  stop(
    "Unable to align RNA count matrix with cell metadata."
  )
}


## =========================================================
## 16. Create pseudobulk library identifiers
##
## Example:
## GSM8666381__cluster_0
## =========================================================

metadata$pb_library <- paste0(
  metadata$GSM,
  "__cluster_",
  as.character(
    metadata$pb_cluster
  )
)


pb_library_levels <- unique(
  metadata$pb_library
)


message(
  "\nObserved sample x cluster libraries: ",
  length(pb_library_levels)
)


## =========================================================
## 17. Construct sparse cell-to-pseudobulk design matrix
##
## Rows    = individual cells
## Columns = sample x cluster pseudobulk libraries
##
## Every cell contributes exactly once.
## =========================================================

message(
  "\n===== Constructing sparse aggregation matrix ====="
)


library_index <- match(
  metadata$pb_library,
  pb_library_levels
)


aggregation_matrix <- sparseMatrix(
  
  i =
    seq_len(
      nrow(metadata)
    ),
  
  j =
    library_index,
  
  x =
    1,
  
  dims = c(
    nrow(metadata),
    length(pb_library_levels)
  ),
  
  dimnames = list(
    rownames(metadata),
    pb_library_levels
  )
)


## =========================================================
## 18. Validate aggregation matrix
## =========================================================

cell_membership <- Matrix::rowSums(
  aggregation_matrix
)


if (
  any(cell_membership != 1)
) {
  
  stop(
    "Some cells do not belong to exactly one ",
    "pseudobulk library."
  )
}


message(
  "Aggregation matrix dimensions: ",
  nrow(aggregation_matrix),
  " cells x ",
  ncol(aggregation_matrix),
  " pseudobulk libraries"
)


## =========================================================
## 19. Aggregate RAW counts
##
## genes x cells %*% cells x pseudobulk libraries
##
## Result:
## genes x pseudobulk libraries
## =========================================================

message(
  "\n===== Aggregating raw counts ====="
)


pb_counts <- rna_counts %*%
  aggregation_matrix


message(
  "Pseudobulk matrix dimensions: ",
  nrow(pb_counts),
  " genes x ",
  ncol(pb_counts),
  " libraries"
)


## =========================================================
## 20. Ensure integer-like aggregated counts
## =========================================================

if (
  any(
    pb_counts@x < 0
  )
) {
  
  stop(
    "Negative values detected in aggregated raw counts."
  )
}


if (
  any(
    abs(
      pb_counts@x -
      round(pb_counts@x)
    ) > 1e-8
  )
) {
  
  stop(
    "Aggregated RNA counts are not integer-like."
  )
}


## =========================================================
## 21. Construct pseudobulk metadata
## =========================================================

pb_metadata <- metadata |>
  transmute(
    
    pb_library =
      pb_library,
    
    sample_id =
      pb_sample,
    
    GSM =
      GSM,
    
    condition =
      as.character(condition),
    
    cluster =
      as.character(pb_cluster)
    
  ) |>
  distinct()


## Add number of cells contributing to each library.

pb_cell_numbers <- metadata |>
  count(
    pb_library,
    name = "n_cells"
  )


pb_metadata <- pb_metadata |>
  left_join(
    pb_cell_numbers,
    by = "pb_library"
  )


## =========================================================
## 22. Match metadata to pseudobulk matrix columns
## =========================================================

pb_metadata <- pb_metadata[
  match(
    colnames(pb_counts),
    pb_metadata$pb_library
  ),
  ,
  drop = FALSE
]


if (
  anyNA(
    pb_metadata$pb_library
  )
) {
  
  stop(
    "Missing pseudobulk metadata after matching."
  )
}


if (
  !identical(
    colnames(pb_counts),
    pb_metadata$pb_library
  )
) {
  
  stop(
    "Pseudobulk count columns do not match metadata."
  )
}


## =========================================================
## 23. Calculate pseudobulk library QC
## =========================================================

message(
  "\n===== Calculating pseudobulk library QC ====="
)


library_sizes <- Matrix::colSums(
  pb_counts
)


detected_genes <- Matrix::colSums(
  pb_counts > 0
)


pb_metadata$library_size <-
  as.numeric(
    library_sizes
  )


pb_metadata$n_detected_genes <-
  as.numeric(
    detected_genes
  )


pb_metadata$passes_5_cells <-
  pb_metadata$n_cells >= 5


pb_metadata$passes_10_cells <-
  pb_metadata$n_cells >= 10


pb_metadata$passes_20_cells <-
  pb_metadata$n_cells >= 20


pb_metadata$passes_30_cells <-
  pb_metadata$n_cells >= 30


pb_metadata$passes_50_cells <-
  pb_metadata$n_cells >= 50


## =========================================================
## 24. Sanity checks
## =========================================================

message(
  "\n===== Running sanity checks ====="
)


## Number of cells represented by pseudobulk libraries
## must equal number of cells in our 17-cluster object.

if (
  sum(pb_metadata$n_cells) !=
  ncol(myeloid17)
) {
  
  stop(
    "Cell-count mismatch: pseudobulk libraries account for ",
    sum(pb_metadata$n_cells),
    " cells, while the 17-cluster object contains ",
    ncol(myeloid17),
    " cells."
  )
}


## Aggregating raw counts must conserve the total number
## of RNA molecules/counts.

original_total_counts <- sum(
  rna_counts
)


pseudobulk_total_counts <- sum(
  pb_counts
)


message(
  "Original raw-count total: ",
  original_total_counts
)

message(
  "Pseudobulk raw-count total: ",
  pseudobulk_total_counts
)


if (
  original_total_counts !=
  pseudobulk_total_counts
) {
  
  stop(
    "Raw-count conservation check failed."
  )
}


message(
  "Raw-count conservation: PASSED"
)


## =========================================================
## 25. Save raw pseudobulk matrix
## =========================================================

saveRDS(
  pb_counts,
  file.path(
    output_dir,
    "03_myeloid17_pseudobulk_raw_counts.rds"
  )
)


## =========================================================
## 26. Save pseudobulk metadata
## =========================================================

write.csv(
  pb_metadata,
  file.path(
    output_dir,
    "04_myeloid17_pseudobulk_metadata.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 27. Save library QC separately
## =========================================================

library_qc <- pb_metadata |>
  select(
    pb_library,
    sample_id,
    GSM,
    condition,
    cluster,
    n_cells,
    library_size,
    n_detected_genes,
    passes_5_cells,
    passes_10_cells,
    passes_20_cells,
    passes_30_cells,
    passes_50_cells
  )


write.csv(
  library_qc,
  file.path(
    output_dir,
    "05_myeloid17_library_QC.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 28. Summarise libraries by cluster
## =========================================================

cluster_library_summary <- pb_metadata |>
  group_by(
    cluster
  ) |>
  summarise(
    
    n_pseudobulk_libraries =
      n(),
    
    total_cells =
      sum(n_cells),
    
    median_cells =
      median(n_cells),
    
    min_cells =
      min(n_cells),
    
    max_cells =
      max(n_cells),
    
    median_library_size =
      median(library_size),
    
    min_library_size =
      min(library_size),
    
    max_library_size =
      max(library_size),
    
    median_detected_genes =
      median(n_detected_genes),
    
    libraries_ge_10_cells =
      sum(
        passes_10_cells
      ),
    
    .groups = "drop"
  )


write.csv(
  cluster_library_summary,
  file.path(
    output_dir,
    "06_cluster_library_summary.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 29. Summarise >=10-cell representation by
## cluster x condition
##
## This does NOT filter the count matrix.
## =========================================================

condition_representation <- pb_metadata |>
  group_by(
    cluster,
    condition
  ) |>
  summarise(
    
    libraries_with_cells =
      n(),
    
    libraries_ge_10_cells =
      sum(
        n_cells >= 10
      ),
    
    median_cells =
      median(n_cells),
    
    total_cells =
      sum(n_cells),
    
    .groups = "drop"
  )


write.csv(
  condition_representation,
  file.path(
    output_dir,
    "07_cluster_condition_representation.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 30. Save aggregation information
##
## Useful for complete reproducibility.
## =========================================================

aggregation_info <- data.frame(
  
  parameter = c(
    "source_object",
    "assay",
    "layer",
    "aggregation_unit",
    "n_clusters",
    "n_biological_samples",
    "n_cells",
    "n_genes",
    "n_observed_pseudobulk_libraries",
    "cell_threshold_applied"
  ),
  
  value = c(
    input_file,
    "RNA",
    "counts",
    "biological_sample_x_myeloid_cluster",
    length(retained_clusters),
    length(unique(metadata$GSM)),
    ncol(myeloid17),
    nrow(pb_counts),
    ncol(pb_counts),
    "NONE"
  ),
  
  stringsAsFactors = FALSE
)


write.csv(
  aggregation_info,
  file.path(
    output_dir,
    "08_pseudobulk_build_information.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 31. Console summary
## =========================================================

message(
  "\n============================================"
)

message(
  "MYELOID PSEUDOBULK BUILD SUMMARY"
)

message(
  "============================================"
)


message(
  "\nSource object:"
)

message(
  "  ",
  input_file
)


message(
  "\nClusters retained: ",
  length(retained_clusters)
)


message(
  "Biological samples: ",
  length(
    unique(
      metadata$GSM
    )
  )
)


message(
  "Cells aggregated: ",
  ncol(myeloid17)
)


message(
  "Genes: ",
  nrow(pb_counts)
)


message(
  "Observed pseudobulk libraries: ",
  ncol(pb_counts)
)


message(
  "\nPseudobulk libraries with >=10 cells: ",
  sum(
    pb_metadata$n_cells >= 10
  ),
  " / ",
  nrow(pb_metadata)
)


message(
  "\n===== Cluster library summary ====="
)

print(
  cluster_library_summary,
  n = Inf
)


message(
  "\n============================================"
)

message(
  "IMPORTANT:"
)

message(
  "No sample x cluster libraries were removed based on ",
  "the >=10-cell threshold."
)

message(
  "The threshold is recorded as QC metadata only."
)

message(
  "edgeR eligibility will be decided in the next stage."
)

message(
  "============================================"
)


message(
  "\nPrimary downstream files:"
)


message(
  "  ",
  file.path(
    output_dir,
    "03_myeloid17_pseudobulk_raw_counts.rds"
  )
)


message(
  "  ",
  file.path(
    output_dir,
    "04_myeloid17_pseudobulk_metadata.csv"
  )
)


message(
  "  ",
  file.path(
    output_dir,
    "05_myeloid17_library_QC.csv"
  )
)


message(
  "\nPseudobulk construction completed successfully: ",
  Sys.time()
)


quit(
  save = "no",
  status = 0
)