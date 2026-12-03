############################################################
## 06_edgeR_pseudobulk_DE.R
##
## NHP Figure 4A lymphocyte pseudobulk DE analysis
##
## Method:
##   edgeR quasi-likelihood pseudobulk analysis
##
## Inputs:
##   output/pseudobulk/pseudobulk_raw_counts.rds
##   data/pseudobulk_metadata.csv
##
## Pseudobulk inclusion:
##   >= 10 cells per sample x cell type
##
## Primary cell types:
##   CD4+ T cells-1
##   B cells
##   gamma-delta T cells
##   CD8b+/NK
##
## Contrasts:
##
## Vaccination phase
##   BCG_postVac vs Naive
##   DeltaSigH_postVac vs Naive
##   DeltaSigH_postVac vs BCG_postVac
##
## Infection phase
##   BCG_postInf vs Unvaccinated_postInf
##   DeltaSigH_postInf vs Unvaccinated_postInf
##   DeltaSigH_postInf vs BCG_postInf
##
############################################################


## =========================================================
## 1. Load packages
## =========================================================

suppressPackageStartupMessages({
  library(edgeR)
  library(dplyr)
  library(Matrix)
})


## =========================================================
## 2. File paths
## =========================================================

counts_file <-
  "output/pseudobulk/pseudobulk_raw_counts.rds"

metadata_file <-
  "data/pseudobulk_metadata.csv"

output_dir <-
  "output/pseudobulk/edgeR_min10"


dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


## =========================================================
## 3. Analysis settings
## =========================================================

min_cells <- 10

min_replicates_per_group <- 2


primary_cell_types <- c(
  "CD4+ T cells-1",
  "B cells",
  "gamma-delta T cells",
  "CD8b+/NK"
)


condition_levels <- c(
  "Naive",
  "BCG_postVac",
  "DeltaSigH_postVac",
  "Unvaccinated_postInf",
  "BCG_postInf",
  "DeltaSigH_postInf"
)


## =========================================================
## 4. Define contrasts
## =========================================================

contrast_table <- data.frame(
  
  contrast = c(
    "BCG_postVac_vs_Naive",
    "DeltaSigH_postVac_vs_Naive",
    "DeltaSigH_postVac_vs_BCG_postVac",
    "BCG_postInf_vs_Unvaccinated_postInf",
    "DeltaSigH_postInf_vs_Unvaccinated_postInf",
    "DeltaSigH_postInf_vs_BCG_postInf"
  ),
  
  numerator = c(
    "BCG_postVac",
    "DeltaSigH_postVac",
    "DeltaSigH_postVac",
    "BCG_postInf",
    "DeltaSigH_postInf",
    "DeltaSigH_postInf"
  ),
  
  denominator = c(
    "Naive",
    "Naive",
    "BCG_postVac",
    "Unvaccinated_postInf",
    "Unvaccinated_postInf",
    "BCG_postInf"
  ),
  
  phase = c(
    "vaccination",
    "vaccination",
    "vaccination",
    "infection",
    "infection",
    "infection"
  ),
  
  stringsAsFactors = FALSE
)


## =========================================================
## 5. Read metadata
## =========================================================

message(
  "\n===== Reading pseudobulk metadata ====="
)


pb_meta <- read.csv(
  metadata_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


## Remove accidental unnamed CSV columns

empty_names <-
  is.na(names(pb_meta)) |
  trimws(names(pb_meta)) == ""


if (any(empty_names)) {
  
  message(
    "Removing ",
    sum(empty_names),
    " unnamed metadata column(s)."
  )
  
  pb_meta <- pb_meta[
    ,
    !empty_names,
    drop = FALSE
  ]
}


if (
  any(
    is.na(names(pb_meta)) |
    trimws(names(pb_meta)) == ""
  )
) {
  
  stop(
    "Metadata still contains unnamed columns."
  )
}


## =========================================================
## 6. Check required metadata columns
## =========================================================

required_columns <- c(
  "GSM",
  "sample_id",
  "cell_type",
  "pseudobulk_id",
  "n_cells",
  "library_size",
  "group",
  "phase",
  "condition"
)


missing_columns <- setdiff(
  required_columns,
  colnames(pb_meta)
)


if (length(missing_columns) > 0L) {
  
  stop(
    "Missing required metadata column(s): ",
    paste(
      missing_columns,
      collapse = ", "
    )
  )
}


## Numeric conversion

pb_meta$n_cells <-
  as.numeric(pb_meta$n_cells)

pb_meta$library_size <-
  as.numeric(pb_meta$library_size)


if (anyNA(pb_meta$n_cells)) {
  
  stop(
    "n_cells contains NA values after numeric conversion."
  )
}


if (anyNA(pb_meta$library_size)) {
  
  stop(
    "library_size contains NA values after numeric conversion."
  )
}


## Check pseudobulk identifiers

if (anyDuplicated(pb_meta$pseudobulk_id)) {
  
  stop(
    "Duplicated pseudobulk_id values detected."
  )
}


message(
  "Metadata rows: ",
  nrow(pb_meta)
)

message(
  "Metadata columns: ",
  ncol(pb_meta)
)

message(
  "Unique biological GSM samples: ",
  dplyr::n_distinct(pb_meta$GSM)
)


## =========================================================
## 7. Read raw pseudobulk counts
## =========================================================

message(
  "\n===== Reading raw pseudobulk count matrix ====="
)


pb_counts <- readRDS(
  counts_file
)


## =========================================================
## 8. Count matrix diagnostics
## =========================================================

message(
  "Object class: ",
  paste(
    class(pb_counts),
    collapse = ", "
  )
)


count_dimensions <- dim(
  pb_counts
)


if (
  is.null(count_dimensions) ||
  length(count_dimensions) != 2
) {
  
  stop(
    "The pseudobulk count object is not a two-dimensional matrix."
  )
}


n_genes <- count_dimensions[1]

n_libraries <- count_dimensions[2]


message(
  "Genes: ",
  n_genes
)

message(
  "Pseudobulk libraries: ",
  n_libraries
)


if (n_genes == 0) {
  
  stop(
    "Count matrix contains zero genes."
  )
}


if (n_libraries == 0) {
  
  stop(
    "Count matrix contains zero libraries."
  )
}


if (is.null(rownames(pb_counts))) {
  
  stop(
    "Count matrix does not have gene row names."
  )
}


if (is.null(colnames(pb_counts))) {
  
  stop(
    "Count matrix does not have pseudobulk column names."
  )
}


if (anyDuplicated(colnames(pb_counts))) {
  
  stop(
    "Duplicated pseudobulk column names detected in count matrix."
  )
}


if (anyDuplicated(rownames(pb_counts))) {
  
  warning(
    "Duplicated gene names detected in count matrix."
  )
}


## =========================================================
## 9. Check counts
## =========================================================

if (any(pb_counts < 0)) {
  
  stop(
    "Negative values detected in pseudobulk counts."
  )
}


## =========================================================
## 10. Match metadata and counts
## =========================================================

message(
  "\n===== Matching metadata and count matrix ====="
)


metadata_not_in_counts <- setdiff(
  pb_meta$pseudobulk_id,
  colnames(pb_counts)
)


counts_not_in_metadata <- setdiff(
  colnames(pb_counts),
  pb_meta$pseudobulk_id
)


if (length(metadata_not_in_counts) > 0L) {
  
  warning(
    length(metadata_not_in_counts),
    " metadata pseudobulk IDs are absent from count matrix."
  )
}


if (length(counts_not_in_metadata) > 0L) {
  
  warning(
    length(counts_not_in_metadata),
    " count matrix libraries are absent from metadata."
  )
}


common_ids <- intersect(
  pb_meta$pseudobulk_id,
  colnames(pb_counts)
)


message(
  "Matched pseudobulk libraries: ",
  length(common_ids)
)


if (length(common_ids) == 0L) {
  
  stop(
    "No pseudobulk IDs match between metadata and counts."
  )
}


## Keep matched metadata only

pb_meta <- pb_meta %>%
  filter(
    pseudobulk_id %in% common_ids
  )


## =========================================================
## 11. Restrict to selected cell types and >=10 cells
## =========================================================

analysis_meta <- pb_meta %>%
  
  filter(
    cell_type %in% primary_cell_types
  ) %>%
  
  filter(
    n_cells >= min_cells
  )


message(
  "\n============================================"
)

message(
  "Applying minimum ",
  min_cells,
  "-cell pseudobulk threshold."
)

message(
  "============================================"
)


message(
  "Pseudobulk libraries retained: ",
  nrow(analysis_meta)
)


if (nrow(analysis_meta) == 0L) {
  
  stop(
    "No pseudobulk libraries remain after filtering."
  )
}


## =========================================================
## 12. Representation retained for edgeR
## =========================================================

representation <- analysis_meta %>%
  
  group_by(
    cell_type,
    condition
  ) %>%
  
  summarise(
    
    n_samples =
      n_distinct(GSM),
    
    median_cells =
      median(
        n_cells,
        na.rm = TRUE
      ),
    
    min_cells_observed =
      min(
        n_cells,
        na.rm = TRUE
      ),
    
    max_cells_observed =
      max(
        n_cells,
        na.rm = TRUE
      ),
    
    median_library_size =
      median(
        library_size,
        na.rm = TRUE
      ),
    
    .groups = "drop"
  ) %>%
  
  arrange(
    cell_type,
    condition
  )


write.csv(
  as.data.frame(representation),
  file.path(
    output_dir,
    "00_analysis_representation.csv"
  ),
  row.names = FALSE
)


message(
  "\n===== Libraries retained for edgeR ====="
)


print(
  as.data.frame(representation),
  row.names = FALSE
)


## =========================================================
## 13. Storage objects
## =========================================================

contrast_summary_list <- list()

celltype_summary_list <- list()


## =========================================================
## 14. Loop through cell types
## =========================================================

for (ct in primary_cell_types) {
  
  
  message(
    "\n\n################################################"
  )
  
  message(
    "CELL TYPE: ",
    ct
  )
  
  message(
    "################################################"
  )
  
  
  ## -------------------------------------------------------
  ## 14A. Metadata for current cell type
  ## -------------------------------------------------------
  
  ct_meta <- analysis_meta %>%
    
    filter(
      cell_type == ct
    )
  
  
  if (nrow(ct_meta) == 0L) {
    
    warning(
      "No qualifying libraries for ",
      ct,
      ". Skipping this population."
    )
    
    next
  }
  
  
  ## One pseudobulk per animal per cell type
  
  if (anyDuplicated(ct_meta$GSM)) {
    
    stop(
      "More than one pseudobulk library per GSM detected for ",
      ct,
      "."
    )
  }
  
  
  ## -------------------------------------------------------
  ## 14B. Match count matrix to metadata
  ## -------------------------------------------------------
  
  keep_ids <- ct_meta$pseudobulk_id
  
  
  ct_counts <- pb_counts[
    ,
    keep_ids,
    drop = FALSE
  ]
  
  
  ct_meta <- ct_meta[
    match(
      colnames(ct_counts),
      ct_meta$pseudobulk_id
    ),
    ,
    drop = FALSE
  ]
  
  
  if (
    !identical(
      colnames(ct_counts),
      ct_meta$pseudobulk_id
    )
  ) {
    
    stop(
      "Metadata/count ordering failed for ",
      ct,
      "."
    )
  }
  
  
  ## -------------------------------------------------------
  ## 14C. Convert sparse counts for edgeR
  ## -------------------------------------------------------
  
  ## Only this cell-type-specific subset is converted,
  ## avoiding unnecessary conversion of the full matrix.
  
  ct_counts <- as.matrix(
    ct_counts
  )
  
  
  storage.mode(ct_counts) <- "numeric"
  
  
  ## -------------------------------------------------------
  ## 14D. Output directory
  ## -------------------------------------------------------
  
  safe_ct_name <- gsub(
    "[^A-Za-z0-9]+",
    "_",
    ct
  )
  
  
  safe_ct_name <- gsub(
    "^_|_$",
    "",
    safe_ct_name
  )
  
  
  ct_dir <- file.path(
    output_dir,
    safe_ct_name
  )
  
  
  dir.create(
    ct_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  
  ## -------------------------------------------------------
  ## 14E. Condition factor
  ## -------------------------------------------------------
  
  ct_meta$condition <- factor(
    ct_meta$condition,
    levels = condition_levels
  )
  
  
  ct_meta$condition <- droplevels(
    ct_meta$condition
  )
  
  
  if (anyNA(ct_meta$condition)) {
    
    stop(
      "Unexpected condition name detected for ",
      ct,
      "."
    )
  }
  
  
  ## -------------------------------------------------------
  ## 14F. Biological replicate summary
  ## -------------------------------------------------------
  
  replicate_table <- table(
    ct_meta$condition
  )
  
  
  message(
    "\nBiological replicate numbers:"
  )
  
  
  print(
    replicate_table
  )
  
  
  replicate_df <- data.frame(
    
    condition =
      names(replicate_table),
    
    n_samples =
      as.integer(replicate_table),
    
    stringsAsFactors = FALSE
  )
  
  
  write.csv(
    replicate_df,
    file.path(
      ct_dir,
      "01_sample_numbers.csv"
    ),
    row.names = FALSE
  )
  
  
  ## -------------------------------------------------------
  ## 14G. Create DGEList
  ## -------------------------------------------------------
  
  y <- DGEList(
    counts = ct_counts
  )
  
  
  ## -------------------------------------------------------
  ## 14H. Design matrix
  ## -------------------------------------------------------
  
  design <- model.matrix(
    ~ 0 + condition,
    data = ct_meta
  )
  
  
  colnames(design) <- sub(
    "^condition",
    "",
    colnames(design)
  )
  
  
  message(
    "\nDesign matrix columns: ",
    paste(
      colnames(design),
      collapse = ", "
    )
  )
  
  
  message(
    "Design matrix dimensions: ",
    nrow(design),
    " x ",
    ncol(design)
  )
  
  
  ## -------------------------------------------------------
  ## 14I. Gene expression filtering
  ## -------------------------------------------------------
  
  keep_genes <- filterByExpr(
    y,
    design = design
  )
  
  
  message(
    "Genes before filterByExpr: ",
    nrow(y)
  )
  
  
  message(
    "Genes retained after filterByExpr: ",
    sum(keep_genes)
  )
  
  
  y <- y[
    keep_genes,
    ,
    keep.lib.sizes = FALSE
  ]
  
  
  if (nrow(y) == 0L) {
    
    warning(
      "No genes retained after filterByExpr for ",
      ct,
      "."
    )
    
    next
  }
  
  
  ## -------------------------------------------------------
  ## 14J. TMM normalization
  ## -------------------------------------------------------
  
  y <- calcNormFactors(
    y,
    method = "TMM"
  )
  
  
  ## -------------------------------------------------------
  ## 14K. Library QC
  ## -------------------------------------------------------
  
  library_qc <- data.frame(
    
    pseudobulk_id =
      ct_meta$pseudobulk_id,
    
    GSM =
      ct_meta$GSM,
    
    condition =
      as.character(
        ct_meta$condition
      ),
    
    n_cells =
      ct_meta$n_cells,
    
    raw_library_size =
      y$samples$lib.size,
    
    norm_factor =
      y$samples$norm.factors,
    
    effective_library_size =
      y$samples$lib.size *
      y$samples$norm.factors,
    
    stringsAsFactors = FALSE
  )
  
  
  write.csv(
    library_qc,
    file.path(
      ct_dir,
      "02_library_normalization_QC.csv"
    ),
    row.names = FALSE
  )
  
  
  ## -------------------------------------------------------
  ## 14L. Save CPM matrices
  ## -------------------------------------------------------
  
  cpm_matrix <- cpm(
    y,
    normalized.lib.sizes = TRUE
  )
  
  
  logcpm_matrix <- cpm(
    y,
    log = TRUE,
    prior.count = 2,
    normalized.lib.sizes = TRUE
  )
  
  
  write.csv(
    cpm_matrix,
    file.path(
      ct_dir,
      "03_CPM_matrix.csv"
    )
  )
  
  
  write.csv(
    logcpm_matrix,
    file.path(
      ct_dir,
      "04_logCPM_matrix.csv"
    )
  )
  
  
  ## -------------------------------------------------------
  ## 14M. MDS plot
  ## -------------------------------------------------------
  
  pdf(
    file.path(
      ct_dir,
      "05_MDS_plot.pdf"
    ),
    width = 9,
    height = 7
  )
  
  
  plotMDS(
    y,
    labels = as.character(
      ct_meta$condition
    ),
    col = as.integer(
      ct_meta$condition
    ),
    main = paste(
      "MDS:",
      ct
    )
  )
  
  
  legend(
    "topright",
    legend = levels(
      ct_meta$condition
    ),
    col = seq_along(
      levels(ct_meta$condition)
    ),
    pch = 16,
    bty = "n",
    cex = 0.8
  )
  
  
  dev.off()
  
  
  ## -------------------------------------------------------
  ## 14N. Dispersion estimation
  ## -------------------------------------------------------
  
  y <- estimateDisp(
    y,
    design,
    robust = TRUE
  )
  
  
  message(
    "Common dispersion: ",
    signif(
      y$common.dispersion,
      4
    )
  )
  
  
  ## -------------------------------------------------------
  ## 14O. BCV plot
  ## -------------------------------------------------------
  
  pdf(
    file.path(
      ct_dir,
      "06_BCV_plot.pdf"
    ),
    width = 7,
    height = 7
  )
  
  
  plotBCV(
    y,
    main = paste(
      "Biological coefficient of variation:",
      ct
    )
  )
  
  
  dev.off()
  
  
  ## -------------------------------------------------------
  ## 14P. Fit quasi-likelihood model
  ## -------------------------------------------------------
  
  fit <- glmQLFit(
    y,
    design,
    robust = TRUE
  )
  
  
  ## Save edgeR objects
  
  saveRDS(
    y,
    file.path(
      ct_dir,
      "edgeR_DGEList.rds"
    )
  )
  
  
  saveRDS(
    fit,
    file.path(
      ct_dir,
      "edgeR_QLFit.rds"
    )
  )
  
  
  ## -------------------------------------------------------
  ## 14Q. Cell-type summary
  ## -------------------------------------------------------
  
  celltype_summary_list[[ct]] <- data.frame(
    
    cell_type =
      ct,
    
    n_libraries =
      ncol(y),
    
    genes_tested =
      nrow(y),
    
    common_dispersion =
      y$common.dispersion,
    
    stringsAsFactors = FALSE
  )
  
  
  ## =======================================================
  ## 15. Loop through predefined contrasts
  ## =======================================================
  
  for (
    contrast_index in seq_len(
      nrow(contrast_table)
    )
  ) {
    
    
    contrast_name <-
      contrast_table$contrast[
        contrast_index
      ]
    
    
    numerator <-
      contrast_table$numerator[
        contrast_index
      ]
    
    
    denominator <-
      contrast_table$denominator[
        contrast_index
      ]
    
    
    phase_name <-
      contrast_table$phase[
        contrast_index
      ]
    
    
    message(
      "\n--------------------------------------------"
    )
    
    message(
      "Contrast: ",
      contrast_name
    )
    
    
    ## -----------------------------------------------------
    ## 15A. Number of biological replicates
    ## -----------------------------------------------------
    
    n_num <- sum(
      ct_meta$condition == numerator,
      na.rm = TRUE
    )
    
    
    n_den <- sum(
      ct_meta$condition == denominator,
      na.rm = TRUE
    )
    
    
    message(
      numerator,
      ": n = ",
      n_num
    )
    
    
    message(
      denominator,
      ": n = ",
      n_den
    )
    
    
    summary_key <- paste(
      ct,
      contrast_name,
      sep = "__"
    )
    
    
    ## -----------------------------------------------------
    ## 15B. Check biological replication
    ## -----------------------------------------------------
    
    if (
      n_num < min_replicates_per_group ||
      n_den < min_replicates_per_group
    ) {
      
      
      message(
        "SKIPPED: insufficient biological replication."
      )
      
      
      contrast_summary_list[[summary_key]] <-
        data.frame(
          
          cell_type =
            ct,
          
          contrast =
            contrast_name,
          
          phase =
            phase_name,
          
          numerator =
            numerator,
          
          denominator =
            denominator,
          
          n_numerator =
            n_num,
          
          n_denominator =
            n_den,
          
          genes_tested =
            nrow(y),
          
          n_FDR05 =
            NA_integer_,
          
          n_up_FDR05 =
            NA_integer_,
          
          n_down_FDR05 =
            NA_integer_,
          
          status =
            "SKIPPED_LOW_REPLICATION",
          
          stringsAsFactors = FALSE
        )
      
      
      next
    }
    
    
    ## -----------------------------------------------------
    ## 15C. Check design matrix columns
    ## -----------------------------------------------------
    
    required_design_columns <- c(
      numerator,
      denominator
    )
    
    
    if (
      !all(
        required_design_columns %in%
        colnames(design)
      )
    ) {
      
      
      message(
        "SKIPPED: required condition absent from design matrix."
      )
      
      
      contrast_summary_list[[summary_key]] <-
        data.frame(
          
          cell_type =
            ct,
          
          contrast =
            contrast_name,
          
          phase =
            phase_name,
          
          numerator =
            numerator,
          
          denominator =
            denominator,
          
          n_numerator =
            n_num,
          
          n_denominator =
            n_den,
          
          genes_tested =
            nrow(y),
          
          n_FDR05 =
            NA_integer_,
          
          n_up_FDR05 =
            NA_integer_,
          
          n_down_FDR05 =
            NA_integer_,
          
          status =
            "SKIPPED_CONDITION_ABSENT",
          
          stringsAsFactors = FALSE
        )
      
      
      next
    }
    
    
    ## -----------------------------------------------------
    ## 15D. Construct contrast vector
    ## -----------------------------------------------------
    
    contrast_vector <- rep(
      0,
      ncol(design)
    )
    
    
    names(contrast_vector) <- colnames(
      design
    )
    
    
    contrast_vector[
      numerator
    ] <- 1
    
    
    contrast_vector[
      denominator
    ] <- -1
    
    
    ## Positive logFC:
    ## numerator > denominator
    
    
    ## -----------------------------------------------------
    ## 15E. Quasi-likelihood F-test
    ## -----------------------------------------------------
    
    qlf <- glmQLFTest(
      fit,
      contrast = contrast_vector
    )
    
    
    ## -----------------------------------------------------
    ## 15F. Extract complete result table
    ## -----------------------------------------------------
    
    result <- topTags(
      qlf,
      n = Inf,
      sort.by = "PValue"
    )$table
    
    
    result <- as.data.frame(
      result
    )
    
    
    result$gene <- rownames(
      result
    )
    
    
    rownames(result) <- NULL
    
    
    result <- result[
      ,
      c(
        "gene",
        setdiff(
          colnames(result),
          "gene"
        )
      ),
      drop = FALSE
    ]
    
    
    ## -----------------------------------------------------
    ## 15G. Add significance/direction columns
    ## -----------------------------------------------------
    
    result$significant_FDR05 <-
      !is.na(result$FDR) &
      result$FDR < 0.05
    
    
    result$direction <- ifelse(
      
      result$significant_FDR05 &
        result$logFC > 0,
      
      "Up",
      
      ifelse(
        
        result$significant_FDR05 &
          result$logFC < 0,
        
        "Down",
        
        "NS"
      )
    )
    
    
    ## -----------------------------------------------------
    ## 15H. Save complete DE table
    ## -----------------------------------------------------
    
    write.csv(
      result,
      file.path(
        ct_dir,
        paste0(
          "DE_",
          contrast_name,
          ".csv"
        )
      ),
      row.names = FALSE
    )
    
    
    ## -----------------------------------------------------
    ## 15I. Significant genes only
    ## -----------------------------------------------------
    
    significant_result <- result[
      result$significant_FDR05,
      ,
      drop = FALSE
    ]
    
    
    write.csv(
      significant_result,
      file.path(
        ct_dir,
        paste0(
          "DE_",
          contrast_name,
          "_FDR05.csv"
        )
      ),
      row.names = FALSE
    )
    
    
    ## -----------------------------------------------------
    ## 15J. DEG counts
    ## -----------------------------------------------------
    
    n_sig <- sum(
      result$significant_FDR05,
      na.rm = TRUE
    )
    
    
    n_up <- sum(
      result$significant_FDR05 &
        result$logFC > 0,
      na.rm = TRUE
    )
    
    
    n_down <- sum(
      result$significant_FDR05 &
        result$logFC < 0,
      na.rm = TRUE
    )
    
    
    message(
      "Genes tested: ",
      nrow(result)
    )
    
    
    message(
      "FDR < 0.05: ",
      n_sig
    )
    
    
    message(
      "Upregulated: ",
      n_up
    )
    
    
    message(
      "Downregulated: ",
      n_down
    )
    
    
    ## -----------------------------------------------------
    ## 15K. Add contrast to summary
    ## -----------------------------------------------------
    
    contrast_summary_list[[summary_key]] <-
      data.frame(
        
        cell_type =
          ct,
        
        contrast =
          contrast_name,
        
        phase =
          phase_name,
        
        numerator =
          numerator,
        
        denominator =
          denominator,
        
        n_numerator =
          n_num,
        
        n_denominator =
          n_den,
        
        genes_tested =
          nrow(result),
        
        n_FDR05 =
          n_sig,
        
        n_up_FDR05 =
          n_up,
        
        n_down_FDR05 =
          n_down,
        
        status =
          "TESTED",
        
        stringsAsFactors = FALSE
      )
    
    
    ## -----------------------------------------------------
    ## 15L. MD plot
    ## -----------------------------------------------------
    
    ## Build DE status directly from the edgeR test results.
    ##  1 = significantly upregulated
    ## -1 = significantly downregulated
    ##  0 = not significant
    
    de_status <- rep(
      0L,
      nrow(qlf$table)
    )
    
    names(de_status) <- rownames(
      qlf$table
    )
    
    sig_up <- result$gene[
      result$FDR < 0.05 &
        result$logFC > 0
    ]
    
    sig_down <- result$gene[
      result$FDR < 0.05 &
        result$logFC < 0
    ]
    
    de_status[
      names(de_status) %in% sig_up
    ] <- 1L
    
    de_status[
      names(de_status) %in% sig_down
    ] <- -1L
    
    
    pdf(
      file.path(
        ct_dir,
        paste0(
          "MD_",
          contrast_name,
          ".pdf"
        )
      ),
      width = 7,
      height = 7
    )
    
    
    plotMD(
      qlf,
      status = de_status,
      main = paste(
        ct,
        contrast_name,
        sep = "\n"
      )
    )
    
    
    abline(
      h = c(-1, 1),
      lty = 2
    )
    
    
    dev.off()
  } # end contrast loop
  
} # end cell-type loop

## =========================================================
## 16. Combine cell-type summaries
## =========================================================

if (length(celltype_summary_list) > 0L) {
  
  
  celltype_summary <- bind_rows(
    celltype_summary_list
  )
  
  
  write.csv(
    as.data.frame(celltype_summary),
    file.path(
      output_dir,
      "01_celltype_edgeR_summary.csv"
    ),
    row.names = FALSE
  )
  
  
  message(
    "\n===== CELL-TYPE SUMMARY ====="
  )
  
  
  print(
    as.data.frame(celltype_summary),
    row.names = FALSE
  )
}


## =========================================================
## 17. Combine contrast summaries
## =========================================================

if (length(contrast_summary_list) > 0L) {
  
  
  contrast_summary <- bind_rows(
    contrast_summary_list
  )
  
  
  write.csv(
    as.data.frame(contrast_summary),
    file.path(
      output_dir,
      "02_contrast_summary.csv"
    ),
    row.names = FALSE
  )
  
  
  message(
    "\n===== FINAL CONTRAST SUMMARY ====="
  )
  
  
  print(
    as.data.frame(contrast_summary),
    row.names = FALSE
  )
  
} else {
  
  warning(
    "No contrasts were evaluated."
  )
}


## =========================================================
## 18. Save analysis settings
## =========================================================

analysis_settings <- data.frame(
  
  setting = c(
    "minimum_cells_per_pseudobulk",
    "minimum_replicates_per_group",
    "primary_cell_types",
    "normalization",
    "gene_filtering",
    "dispersion_estimation",
    "DE_method",
    "multiple_testing"
  ),
  
  value = c(
    as.character(min_cells),
    as.character(min_replicates_per_group),
    paste(
      primary_cell_types,
      collapse = "; "
    ),
    "TMM",
    "edgeR filterByExpr",
    "edgeR estimateDisp robust=TRUE",
    "edgeR glmQLFit + glmQLFTest",
    "Benjamini-Hochberg FDR"
  ),
  
  stringsAsFactors = FALSE
)


write.csv(
  analysis_settings,
  file.path(
    output_dir,
    "00_analysis_settings.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 19. Save contrast definitions
## =========================================================

write.csv(
  contrast_table,
  file.path(
    output_dir,
    "00_contrast_definitions.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 20. Session information
## =========================================================

sink(
  file.path(
    output_dir,
    "sessionInfo.txt"
  )
)


print(
  sessionInfo()
)


sink()


## =========================================================
## 21. Final message
## =========================================================

message(
  "\n======================================================"
)

message(
  "edgeR pseudobulk analysis completed successfully."
)

message(
  "Minimum cells per pseudobulk: ",
  min_cells
)

message(
  "Minimum replicates per group: ",
  min_replicates_per_group
)

message(
  "Primary cell types: ",
  paste(
    primary_cell_types,
    collapse = "; "
  )
)

message(
  "Output directory: ",
  output_dir
)

message(
  "======================================================"
)