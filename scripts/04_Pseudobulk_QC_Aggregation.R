############################################################
## Pseudobulk aggregation + library-size calculation
############################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(tibble)
})

## ---------------------------------------------------------
## 1. Load final annotated Figure 4A object
## ---------------------------------------------------------

final_object <- readRDS(
  "output/figure4A_final/NHP_Figure4A_final_annotated.rds"
)

DefaultAssay(final_object) <- "RNA"


## ---------------------------------------------------------
## 2. Check required metadata
## ---------------------------------------------------------

required_metadata <- c(
  "sample_id",
  "cell_type"
)

missing_metadata <- setdiff(
  required_metadata,
  colnames(final_object@meta.data)
)

if (length(missing_metadata) > 0L) {
  stop(
    "Missing metadata columns: ",
    paste(missing_metadata, collapse = ", ")
  )
}


## ---------------------------------------------------------
## 3. Create output directory
## ---------------------------------------------------------

dir.create(
  "output/pseudobulk",
  recursive = TRUE,
  showWarnings = FALSE
)


## ---------------------------------------------------------
## 4. Exclude T-cell doublets from biological pseudobulk DE
##
## Keep them in the Figure 4A object, but do not use them
## as a biological population for differential expression.
## ---------------------------------------------------------

pseudobulk_object <- subset(
  final_object,
  subset = cell_type != "T cell doublets"
)

message(
  "Cells retained for pseudobulk: ",
  ncol(pseudobulk_object)
)


## ---------------------------------------------------------
## 5. Create pseudobulk ID
##
## Each pseudobulk library represents:
##
## sample_id × cell_type
## ---------------------------------------------------------

pseudobulk_object$pseudobulk_id <- paste(
  pseudobulk_object$sample_id,
  pseudobulk_object$cell_type,
  sep = "__"
)


## ---------------------------------------------------------
## 6. Count cells contributing to each pseudobulk
## ---------------------------------------------------------

cell_counts <- pseudobulk_object@meta.data |>
  rownames_to_column(
    "cell_barcode"
  ) |>
  count(
    sample_id,
    cell_type,
    pseudobulk_id,
    name = "n_cells"
  ) |>
  arrange(
    cell_type,
    sample_id
  )

write.csv(
  cell_counts,
  "output/pseudobulk/pseudobulk_cell_counts.csv",
  row.names = FALSE
)


## ---------------------------------------------------------
## 7. Join RNA count layers if using Seurat v5
## ---------------------------------------------------------

if (
  "Layers" %in%
  getNamespaceExports("SeuratObject")
) {
  
  count_layers <- Layers(
    pseudobulk_object[["RNA"]],
    search = "^counts"
  )
  
  message(
    "RNA count layers detected: ",
    paste(count_layers, collapse = ", ")
  )
  
  if (length(count_layers) > 1L) {
    
    message(
      "Joining RNA count layers before pseudobulk aggregation..."
    )
    
    pseudobulk_object <- JoinLayers(
      pseudobulk_object,
      assay = "RNA"
    )
  }
}


## ---------------------------------------------------------
## 8. Extract raw RNA count matrix
## ---------------------------------------------------------

rna_counts <- GetAssayData(
  pseudobulk_object,
  assay = "RNA",
  layer = "counts"
)

if (!inherits(rna_counts, "sparseMatrix")) {
  
  rna_counts <- as(
    rna_counts,
    "dgCMatrix"
  )
}

message(
  "Raw RNA matrix: ",
  nrow(rna_counts),
  " genes × ",
  ncol(rna_counts),
  " cells"
)


## ---------------------------------------------------------
## 9. Match metadata to count-matrix columns
## ---------------------------------------------------------

metadata <- pseudobulk_object@meta.data[
  colnames(rna_counts),
  ,
  drop = FALSE
]

pb_ids <- as.character(
  metadata$pseudobulk_id
)

if (anyNA(pb_ids)) {
  stop(
    "Missing pseudobulk_id values were detected."
  )
}


## ---------------------------------------------------------
## 10. Build sparse cell × pseudobulk grouping matrix
## ---------------------------------------------------------

pb_levels <- unique(
  pb_ids
)

pb_factor <- factor(
  pb_ids,
  levels = pb_levels
)

grouping_matrix <- sparseMatrix(
  i = seq_along(pb_factor),
  j = as.integer(pb_factor),
  x = 1,
  dims = c(
    length(pb_factor),
    length(pb_levels)
  ),
  dimnames = list(
    colnames(rna_counts),
    pb_levels
  )
)


## ---------------------------------------------------------
## 11. Aggregate raw counts
##
## genes × cells
##       %*%
## cells × pseudobulk libraries
##
## gives:
##
## genes × pseudobulk libraries
## ---------------------------------------------------------

pb_counts <- rna_counts %*%
  grouping_matrix

rownames(pb_counts) <- rownames(
  rna_counts
)

colnames(pb_counts) <- pb_levels

message(
  "Pseudobulk matrix: ",
  nrow(pb_counts),
  " genes × ",
  ncol(pb_counts),
  " pseudobulk libraries"
)


## ---------------------------------------------------------
## 12. Save pseudobulk count matrix
## ---------------------------------------------------------

saveRDS(
  pb_counts,
  "output/pseudobulk/pseudobulk_raw_counts.rds",
  compress = FALSE
)


## ---------------------------------------------------------
## 13. Construct pseudobulk metadata
## ---------------------------------------------------------

pb_metadata <- metadata |>
  rownames_to_column(
    "cell_barcode"
  ) |>
  select(
    sample_id,
    cell_type,
    pseudobulk_id
  ) |>
  distinct(
    pseudobulk_id,
    .keep_all = TRUE
  )

pb_metadata <- pb_metadata[
  match(
    colnames(pb_counts),
    pb_metadata$pseudobulk_id
  ),
  ,
  drop = FALSE
]

if (!identical(
  colnames(pb_counts),
  pb_metadata$pseudobulk_id
)) {
  stop(
    "Pseudobulk metadata does not match the count matrix."
  )
}


## ---------------------------------------------------------
## 14. Add cell counts to pseudobulk metadata
## ---------------------------------------------------------

pb_metadata <- pb_metadata |>
  left_join(
    cell_counts |>
      select(
        pseudobulk_id,
        n_cells
      ),
    by = "pseudobulk_id"
  )


## ---------------------------------------------------------
## 15. Calculate pseudobulk library size
##
## Library size = sum of raw counts across all genes
## for each sample × cell-type pseudobulk library.
## ---------------------------------------------------------

library_sizes <- Matrix::colSums(
  pb_counts
)

pb_metadata$library_size <- as.numeric(
  library_sizes[
    pb_metadata$pseudobulk_id
  ]
)


## ---------------------------------------------------------
## 16. Additional QC metrics
## ---------------------------------------------------------

pb_metadata <- pb_metadata |>
  mutate(
    log10_library_size =
      log10(
        library_size + 1
      ),
    
    counts_per_cell =
      library_size /
      n_cells
  )


## ---------------------------------------------------------
## 17. Save pseudobulk metadata and library-size table
## ---------------------------------------------------------

write.csv(
  pb_metadata,
  "output/pseudobulk/pseudobulk_metadata_with_library_sizes.csv",
  row.names = FALSE
)

library_size_table <- pb_metadata |>
  select(
    pseudobulk_id,
    sample_id,
    cell_type,
    n_cells,
    library_size,
    log10_library_size,
    counts_per_cell
  )

write.csv(
  library_size_table,
  "output/pseudobulk/pseudobulk_library_sizes.csv",
  row.names = FALSE
)


## ---------------------------------------------------------
## 18. Basic summary
## ---------------------------------------------------------

message(
  "Number of pseudobulk libraries: ",
  nrow(pb_metadata)
)

message(
  "Median cells per pseudobulk library: ",
  median(
    pb_metadata$n_cells,
    na.rm = TRUE
  )
)

message(
  "Median library size: ",
  format(
    median(
      pb_metadata$library_size,
      na.rm = TRUE
    ),
    big.mark = ","
  )
)

message(
  "Minimum library size: ",
  format(
    min(
      pb_metadata$library_size,
      na.rm = TRUE
    ),
    big.mark = ","
  )
)

message(
  "Maximum library size: ",
  format(
    max(
      pb_metadata$library_size,
      na.rm = TRUE
    ),
    big.mark = ","
  )
)

message(
  "Pseudobulk aggregation and library-size calculation complete."
)