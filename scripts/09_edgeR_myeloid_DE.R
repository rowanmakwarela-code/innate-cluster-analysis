############################################################
## 09_edgeR_myeloid_DE.R
##
## NHP BAL scRNA-seq
## edgeR pseudobulk differential-expression analysis
## across our 17 independently generated myeloid clusters.
##
## INPUTS
## ---------------------------------------------------------
## output/myeloid_pseudobulk/
##   03_myeloid17_pseudobulk_raw_counts.rds
##   04_myeloid17_pseudobulk_metadata.csv
##
## ANALYSIS DESIGN
## ---------------------------------------------------------
##
## Vaccination phase:
##   Naive
##   BCG_postVac
##   DeltaSigH_postVac
##
## Post-infection phase:
##   Unvaccinated_postInf
##   BCG_postInf
##   DeltaSigH_postInf
##
## Library inclusion:
##   >=10 cells per biological sample x cluster
##
## Primary analysis:
##   >=3 biological samples in BOTH groups of a contrast
##
## edgeR workflow:
##   DGEList
##   filterByExpr
##   calcNormFactors
##   estimateDisp
##   glmQLFit
##   glmQLFTest
##
## IMPORTANT
## ---------------------------------------------------------
## Clusters are analysed independently.
##
## A cluster does NOT need to support every contrast.
##
## Unsupported contrasts are recorded in a manifest.
############################################################


## =========================================================
## 0. Packages
## =========================================================

suppressPackageStartupMessages({
  library(edgeR)
  library(Matrix)
  library(dplyr)
  library(ggplot2)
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
  "edgeR myeloid pseudobulk DE started: ",
  Sys.time()
)

message(
  "Working directory: ",
  getwd()
)


## =========================================================
## 2. Analysis parameters
## =========================================================

minimum_cells <- 10

minimum_replicates <- 3

fdr_threshold <- 0.05

logfc_threshold <- 1


retained_clusters <- c(
  "0", "1", "2", "3",
  "4", "5", "6", "7",
  "8", "9", "10", "11",
  "12", "13", "14", "15",
  "19"
)


## =========================================================
## 3. Input files
## =========================================================

input_dir <- file.path(
  "output",
  "myeloid_pseudobulk"
)


counts_file <- file.path(
  input_dir,
  "03_myeloid17_pseudobulk_raw_counts.rds"
)


metadata_file <- file.path(
  input_dir,
  "04_myeloid17_pseudobulk_metadata.csv"
)


if (!file.exists(counts_file)) {
  stop(
    "Pseudobulk count matrix not found: ",
    counts_file
  )
}


if (!file.exists(metadata_file)) {
  stop(
    "Pseudobulk metadata not found: ",
    metadata_file
  )
}


## =========================================================
## 4. Output directories
## =========================================================

output_dir <- file.path(
  "output",
  "myeloid_edgeR"
)


results_dir <- file.path(
  output_dir,
  "results"
)


qc_dir <- file.path(
  output_dir,
  "QC"
)


plot_dir <- file.path(
  output_dir,
  "plots"
)


model_dir <- file.path(
  output_dir,
  "model_objects"
)


dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  qc_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  plot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  model_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


## =========================================================
## 5. Load pseudobulk data
## =========================================================

message(
  "\n===== Loading pseudobulk data ====="
)


pb_counts <- readRDS(
  counts_file
)


pb_metadata <- read.csv(
  metadata_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


message(
  "Count matrix: ",
  nrow(pb_counts),
  " genes x ",
  ncol(pb_counts),
  " libraries"
)


message(
  "Metadata rows: ",
  nrow(pb_metadata)
)


## =========================================================
## 6. Validate count matrix
## =========================================================

if (
  is.null(
    colnames(pb_counts)
  )
) {
  stop(
    "Pseudobulk count matrix has no column names."
  )
}


if (
  anyDuplicated(
    colnames(pb_counts)
  )
) {
  stop(
    "Duplicated pseudobulk library names detected."
  )
}


if (
  any(
    pb_counts < 0
  )
) {
  stop(
    "Negative values detected in pseudobulk counts."
  )
}


## =========================================================
## 7. Validate metadata
## =========================================================

required_metadata <- c(
  "pb_library",
  "sample_id",
  "GSM",
  "condition",
  "cluster",
  "n_cells"
)


missing_metadata <- setdiff(
  required_metadata,
  colnames(pb_metadata)
)


if (
  length(missing_metadata) > 0L
) {
  stop(
    "Missing metadata columns: ",
    paste(
      missing_metadata,
      collapse = ", "
    )
  )
}


pb_metadata$cluster <- as.character(
  pb_metadata$cluster
)


pb_metadata$n_cells <- as.numeric(
  pb_metadata$n_cells
)


## =========================================================
## 8. Align metadata to count matrix
## =========================================================

match_index <- match(
  colnames(pb_counts),
  pb_metadata$pb_library
)


if (
  anyNA(match_index)
) {
  stop(
    "Some count-matrix libraries are absent from metadata."
  )
}


pb_metadata <- pb_metadata[
  match_index,
  ,
  drop = FALSE
]


if (
  !identical(
    colnames(pb_counts),
    pb_metadata$pb_library
  )
) {
  stop(
    "Count matrix and metadata could not be aligned."
  )
}


message(
  "Count matrix / metadata alignment: PASSED"
)


## =========================================================
## 9. Confirm clusters
## =========================================================

observed_clusters <- sort(
  unique(
    pb_metadata$cluster
  )
)


missing_clusters <- setdiff(
  retained_clusters,
  observed_clusters
)


if (
  length(missing_clusters) > 0L
) {
  warning(
    "The following retained clusters have no pseudobulk ",
    "libraries: ",
    paste(
      missing_clusters,
      collapse = ", "
    )
  )
}


## =========================================================
## 10. Define the two analysis phases
## =========================================================

phase_definitions <- list(
  
  vaccination = c(
    "Naive",
    "BCG_postVac",
    "DeltaSigH_postVac"
  ),
  
  postinfection = c(
    "Unvaccinated_postInf",
    "BCG_postInf",
    "DeltaSigH_postInf"
  )
)


## =========================================================
## 11. Define contrasts
##
## numerator - denominator
##
## Positive logFC therefore means higher expression in the
## numerator condition.
## =========================================================

contrast_definitions <- data.frame(
  
  phase = c(
    "vaccination",
    "vaccination",
    "vaccination",
    "postinfection",
    "postinfection",
    "postinfection"
  ),
  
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
  
  stringsAsFactors = FALSE
)


write.csv(
  contrast_definitions,
  file.path(
    output_dir,
    "01_contrast_definitions.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 12. Analysis parameter record
## =========================================================

analysis_parameters <- data.frame(
  
  parameter = c(
    "minimum_cells_per_library",
    "minimum_replicates_per_contrast_group",
    "gene_filter",
    "normalization",
    "dispersion_estimation",
    "model_fit",
    "test",
    "FDR_threshold_for_DE_flag",
    "absolute_log2FC_threshold_for_DE_flag"
  ),
  
  value = c(
    minimum_cells,
    minimum_replicates,
    "edgeR::filterByExpr",
    "edgeR TMM",
    "edgeR::estimateDisp",
    "edgeR::glmQLFit",
    "edgeR::glmQLFTest",
    fdr_threshold,
    logfc_threshold
  ),
  
  stringsAsFactors = FALSE
)


write.csv(
  analysis_parameters,
  file.path(
    output_dir,
    "02_analysis_parameters.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 13. Helper: safe filenames
## =========================================================

safe_name <- function(x) {
  gsub(
    "[^A-Za-z0-9_.-]",
    "_",
    x
  )
}


## =========================================================
## 14. Containers for summaries
## =========================================================

manifest_list <- list()

de_summary_list <- list()

gene_filter_list <- list()

normalization_list <- list()

manifest_counter <- 1L

de_counter <- 1L

filter_counter <- 1L

norm_counter <- 1L


## =========================================================
## 15. Main analysis loop
## =========================================================

for (
  cluster_id in retained_clusters
) {
  
  message(
    "\n\n============================================"
  )
  
  message(
    "CLUSTER ",
    cluster_id
  )
  
  message(
    "============================================"
  )
  
  
  cluster_metadata <- pb_metadata |>
    filter(
      cluster == cluster_id
    )
  
  
  if (
    nrow(cluster_metadata) == 0L
  ) {
    
    message(
      "No libraries available. Skipping cluster."
    )
    
    next
  }
  
  
  ## -------------------------------------------------------
  ## Analyse vaccination and post-infection separately
  ## -------------------------------------------------------
  
  for (
    phase_name in names(
      phase_definitions
    )
  ) {
    
    phase_conditions <-
      phase_definitions[[phase_name]]
    
    
    message(
      "\n----- Phase: ",
      phase_name,
      " -----"
    )
    
    
    ## -----------------------------------------------------
    ## Select this cluster + phase
    ## -----------------------------------------------------
    
    phase_metadata <- cluster_metadata |>
      filter(
        condition %in%
          phase_conditions
      )
    
    
    ## -----------------------------------------------------
    ## Apply >=10-cell pseudobulk-library threshold
    ## -----------------------------------------------------
    
    phase_metadata_eligible <- phase_metadata |>
      filter(
        n_cells >=
          minimum_cells
      )
    
    
    message(
      "Libraries before cell threshold: ",
      nrow(phase_metadata)
    )
    
    
    message(
      "Libraries after >= ",
      minimum_cells,
      " cells: ",
      nrow(phase_metadata_eligible)
    )
    
    
    ## -----------------------------------------------------
    ## Record condition-specific biological replication
    ## including conditions with zero eligible libraries
    ## -----------------------------------------------------
    
    replication_table <- data.frame(
      condition = phase_conditions,
      stringsAsFactors = FALSE
    ) |>
      left_join(
        
        phase_metadata_eligible |>
          count(
            condition,
            name = "n_replicates"
          ),
        
        by = "condition"
      ) |>
      mutate(
        n_replicates =
          ifelse(
            is.na(n_replicates),
            0L,
            n_replicates
          )
      )
    
    
    message(
      "Eligible biological replication:"
    )
    
    print(
      replication_table,
      row.names = FALSE
    )
    
    
    ## -----------------------------------------------------
    ## Evaluate each planned contrast in this phase
    ## before fitting a model
    ## -----------------------------------------------------
    
    phase_contrasts <- contrast_definitions |>
      filter(
        phase == phase_name
      )
    
    
    contrast_status <- phase_contrasts
    
    
    contrast_status$n_numerator <- vapply(
      
      contrast_status$numerator,
      
      function(x) {
        
        value <- replication_table$n_replicates[
          replication_table$condition == x
        ]
        
        if (
          length(value) == 0L
        ) {
          return(0L)
        }
        
        as.integer(value[1])
      },
      
      integer(1)
    )
    
    
    contrast_status$n_denominator <- vapply(
      
      contrast_status$denominator,
      
      function(x) {
        
        value <- replication_table$n_replicates[
          replication_table$condition == x
        ]
        
        if (
          length(value) == 0L
        ) {
          return(0L)
        }
        
        as.integer(value[1])
      },
      
      integer(1)
    )
    
    
    contrast_status$eligible <-
      contrast_status$n_numerator >=
      minimum_replicates &
      contrast_status$n_denominator >=
      minimum_replicates
    
    
    contrast_status$status <- ifelse(
      contrast_status$eligible,
      "ANALYSED",
      "NOT_ANALYSED_INSUFFICIENT_REPLICATION"
    )
    
    
    ## -----------------------------------------------------
    ## Add manifest rows immediately
    ## -----------------------------------------------------
    
    for (
      i in seq_len(
        nrow(contrast_status)
      )
    ) {
      
      manifest_list[[manifest_counter]] <- data.frame(
        
        cluster =
          cluster_id,
        
        phase =
          phase_name,
        
        contrast =
          contrast_status$contrast[i],
        
        numerator =
          contrast_status$numerator[i],
        
        denominator =
          contrast_status$denominator[i],
        
        n_numerator =
          contrast_status$n_numerator[i],
        
        n_denominator =
          contrast_status$n_denominator[i],
        
        minimum_cells =
          minimum_cells,
        
        minimum_replicates =
          minimum_replicates,
        
        status =
          contrast_status$status[i],
        
        stringsAsFactors = FALSE
      )
      
      
      manifest_counter <-
        manifest_counter + 1L
    }
    
    
    ## -----------------------------------------------------
    ## If no contrast is supportable, do not fit a model
    ## -----------------------------------------------------
    
    eligible_contrasts <- contrast_status |>
      filter(
        eligible
      )
    
    
    if (
      nrow(eligible_contrasts) == 0L
    ) {
      
      message(
        "No primary contrasts have >= ",
        minimum_replicates,
        " biological samples per group."
      )
      
      message(
        "Skipping edgeR model for cluster ",
        cluster_id,
        " / ",
        phase_name,
        "."
      )
      
      next
    }
    
    
    ## -----------------------------------------------------
    ## IMPORTANT:
    ##
    ## Retain only conditions that participate in at least
    ## one eligible contrast.
    ##
    ## This prevents an inadequately represented third group
    ## from entering dispersion estimation merely because
    ## another pairwise comparison is supportable.
    ## -----------------------------------------------------
    
    model_conditions <- unique(
      c(
        eligible_contrasts$numerator,
        eligible_contrasts$denominator
      )
    )
    
    
    model_metadata <- phase_metadata_eligible |>
      filter(
        condition %in%
          model_conditions
      )
    
    
    model_metadata$condition <- factor(
      model_metadata$condition,
      levels =
        phase_conditions[
          phase_conditions %in%
            model_conditions
        ]
    )
    
    
    ## -----------------------------------------------------
    ## Extract corresponding raw-count libraries
    ## -----------------------------------------------------
    
    library_names <-
      model_metadata$pb_library
    
    
    count_index <- match(
      library_names,
      colnames(pb_counts)
    )
    
    
    if (
      anyNA(count_index)
    ) {
      stop(
        "Could not locate all model libraries in ",
        "the pseudobulk count matrix."
      )
    }
    
    
    cluster_counts <- pb_counts[
      ,
      count_index,
      drop = FALSE
    ]
    
    
    ## -----------------------------------------------------
    ## Re-align metadata to counts defensively
    ## -----------------------------------------------------
    
    model_metadata <- model_metadata[
      match(
        colnames(cluster_counts),
        model_metadata$pb_library
      ),
      ,
      drop = FALSE
    ]
    
    
    if (
      !identical(
        colnames(cluster_counts),
        model_metadata$pb_library
      )
    ) {
      stop(
        "Metadata alignment failed for cluster ",
        cluster_id,
        " / ",
        phase_name
      )
    }
    
    
    ## -----------------------------------------------------
    ## edgeR DGEList
    ## -----------------------------------------------------
    
    message(
      "Constructing DGEList..."
    )
    
    
    y <- DGEList(
      counts =
        as.matrix(
          cluster_counts
        ),
      samples =
        model_metadata
    )
    
    
    ## -----------------------------------------------------
    ## Design matrix
    ## -----------------------------------------------------
    
    design <- model.matrix(
      ~ 0 + condition,
      data =
        model_metadata
    )
    
    
    colnames(design) <- sub(
      "^condition",
      "",
      colnames(design)
    )
    
    
    message(
      "Design matrix columns: ",
      paste(
        colnames(design),
        collapse = ", "
      )
    )
    
    
    ## -----------------------------------------------------
    ## Gene-expression filtering
    ## -----------------------------------------------------
    
    genes_before <- nrow(y)
    
    
    keep <- filterByExpr(
      y,
      design =
        design
    )
    
    
    genes_after <- sum(
      keep
    )
    
    
    gene_filter_list[[filter_counter]] <- data.frame(
      
      cluster =
        cluster_id,
      
      phase =
        phase_name,
      
      n_libraries =
        ncol(y),
      
      genes_before =
        genes_before,
      
      genes_after_filterByExpr =
        genes_after,
      
      genes_removed =
        genes_before -
        genes_after,
      
      stringsAsFactors = FALSE
    )
    
    
    filter_counter <-
      filter_counter + 1L
    
    
    message(
      "Genes before filterByExpr: ",
      genes_before
    )
    
    
    message(
      "Genes after filterByExpr:  ",
      genes_after
    )
    
    
    if (
      genes_after == 0L
    ) {
      
      warning(
        "No genes survived filterByExpr for cluster ",
        cluster_id,
        " / ",
        phase_name
      )
      
      next
    }
    
    
    y <- y[
      keep,
      ,
      keep.lib.sizes = FALSE
    ]
    
    
    ## -----------------------------------------------------
    ## TMM normalization
    ## -----------------------------------------------------
    
    y <- calcNormFactors(
      y,
      method = "TMM"
    )
    
    
    normalization_table <- data.frame(
      
      cluster =
        cluster_id,
      
      phase =
        phase_name,
      
      pb_library =
        colnames(y),
      
      GSM =
        model_metadata$GSM,
      
      condition =
        as.character(
          model_metadata$condition
        ),
      
      n_cells =
        model_metadata$n_cells,
      
      library_size =
        y$samples$lib.size,
      
      norm_factor =
        y$samples$norm.factors,
      
      effective_library_size =
        y$samples$lib.size *
        y$samples$norm.factors,
      
      stringsAsFactors = FALSE
    )
    
    
    normalization_list[[norm_counter]] <- normalization_table
    
    
    norm_counter <-
      norm_counter + 1L
    
    
    ## -----------------------------------------------------
    ## Dispersion estimation
    ## -----------------------------------------------------
    
    message(
      "Estimating dispersion..."
    )
    
    
    y <- estimateDisp(
      y,
      design
    )
    
    
    ## -----------------------------------------------------
    ## QL model
    ## -----------------------------------------------------
    
    message(
      "Fitting quasi-likelihood model..."
    )
    
    
    fit <- glmQLFit(
      y,
      design,
      robust = TRUE
    )
    
    
    ## -----------------------------------------------------
    ## Save model object
    ## -----------------------------------------------------
    
    model_filename <- paste0(
      "cluster_",
      safe_name(cluster_id),
      "__",
      safe_name(phase_name),
      "__edgeR_model.rds"
    )
    
    
    saveRDS(
      list(
        dge = y,
        fit = fit,
        design = design,
        metadata = model_metadata,
        eligible_contrasts =
          eligible_contrasts
      ),
      file.path(
        model_dir,
        model_filename
      )
    )
    
    
    ## -----------------------------------------------------
    ## MDS QC plot
    ## -----------------------------------------------------
    
    mds_filename <- paste0(
      "cluster_",
      safe_name(cluster_id),
      "__",
      safe_name(phase_name),
      "__MDS.pdf"
    )
    
    
    pdf(
      file.path(
        plot_dir,
        mds_filename
      ),
      width = 7,
      height = 6,
      useDingbats = FALSE
    )
    
    
    plotMDS(
      y,
      labels =
        model_metadata$GSM,
      col =
        as.integer(
          model_metadata$condition
        ),
      main =
        paste0(
          "Cluster ",
          cluster_id,
          " - ",
          phase_name
        )
    )
    
    
    legend(
      "topright",
      legend =
        levels(
          model_metadata$condition
        ),
      col =
        seq_along(
          levels(
            model_metadata$condition
          )
        ),
      pch = 16,
      bty = "n",
      cex = 0.8
    )
    
    
    dev.off()
    
    
    ## -----------------------------------------------------
    ## Run eligible contrasts
    ## -----------------------------------------------------
    
    for (
      contrast_index in seq_len(
        nrow(
          eligible_contrasts
        )
      )
    ) {
      
      contrast_name <-
        eligible_contrasts$contrast[
          contrast_index
        ]
      
      
      numerator <-
        eligible_contrasts$numerator[
          contrast_index
        ]
      
      
      denominator <-
        eligible_contrasts$denominator[
          contrast_index
        ]
      
      
      message(
        "\nTesting: ",
        contrast_name
      )
      
      
      ## ---------------------------------------------------
      ## Construct contrast vector explicitly
      ## ---------------------------------------------------
      
      contrast_vector <- rep(
        0,
        ncol(design)
      )
      
      
      names(contrast_vector) <-
        colnames(design)
      
      
      if (
        !numerator %in%
        colnames(design)
      ) {
        stop(
          "Numerator condition absent from design: ",
          numerator
        )
      }
      
      
      if (
        !denominator %in%
        colnames(design)
      ) {
        stop(
          "Denominator condition absent from design: ",
          denominator
        )
      }
      
      
      contrast_vector[
        numerator
      ] <- 1
      
      
      contrast_vector[
        denominator
      ] <- -1
      
      
      ## ---------------------------------------------------
      ## QL F-test
      ## ---------------------------------------------------
      
      qlf <- glmQLFTest(
        fit,
        contrast =
          contrast_vector
      )
      
      
      ## ---------------------------------------------------
      ## Retrieve ALL tested genes
      ## ---------------------------------------------------
      
      result <- topTags(
        qlf,
        n = Inf,
        sort.by = "PValue"
      )$table
      
      
      result$gene <- rownames(
        result
      )
      
      
      rownames(result) <- NULL
      
      
      ## ---------------------------------------------------
      ## Add useful analysis metadata
      ## ---------------------------------------------------
      
      result <- result |>
        mutate(
          
          cluster =
            cluster_id,
          
          phase =
            phase_name,
          
          contrast =
            contrast_name,
          
          numerator =
            numerator,
          
          denominator =
            denominator,
          
          n_numerator =
            eligible_contrasts$n_numerator[
              contrast_index
            ],
          
          n_denominator =
            eligible_contrasts$n_denominator[
              contrast_index
            ],
          
          significant_FDR =
            FDR <
            fdr_threshold,
          
          significant_FDR_logFC =
            FDR <
            fdr_threshold &
            abs(logFC) >=
            logfc_threshold,
          
          direction =
            case_when(
              
              significant_FDR_logFC &
                logFC >=
                logfc_threshold ~
                "Up",
              
              significant_FDR_logFC &
                logFC <=
                -logfc_threshold ~
                "Down",
              
              TRUE ~
                "Not_significant"
            )
        ) |>
        select(
          gene,
          cluster,
          phase,
          contrast,
          numerator,
          denominator,
          n_numerator,
          n_denominator,
          logFC,
          logCPM,
          F,
          PValue,
          FDR,
          significant_FDR,
          significant_FDR_logFC,
          direction,
          everything()
        )
      
      
      ## ---------------------------------------------------
      ## Save complete DE table
      ## ---------------------------------------------------
      
      result_filename <- paste0(
        "cluster_",
        safe_name(cluster_id),
        "__",
        safe_name(contrast_name),
        "__edgeR_all_genes.csv"
      )
      
      
      write.csv(
        result,
        file.path(
          results_dir,
          result_filename
        ),
        row.names = FALSE
      )
      
      
      ## ---------------------------------------------------
      ## Save FDR-significant genes separately
      ## ---------------------------------------------------
      
      fdr_result <- result |>
        filter(
          FDR <
            fdr_threshold
        )
      
      
      fdr_filename <- paste0(
        "cluster_",
        safe_name(cluster_id),
        "__",
        safe_name(contrast_name),
        "__FDR05.csv"
      )
      
      
      write.csv(
        fdr_result,
        file.path(
          results_dir,
          fdr_filename
        ),
        row.names = FALSE
      )
      
      
      ## ---------------------------------------------------
      ## Save FDR + |logFC| >=1 genes separately
      ## ---------------------------------------------------
      
      stringent_result <- result |>
        filter(
          significant_FDR_logFC
        )
      
      
      stringent_filename <- paste0(
        "cluster_",
        safe_name(cluster_id),
        "__",
        safe_name(contrast_name),
        "__FDR05_logFC1.csv"
      )
      
      
      write.csv(
        stringent_result,
        file.path(
          results_dir,
          stringent_filename
        ),
        row.names = FALSE
      )
      
      
      ## ---------------------------------------------------
      ## DE summary
      ## ---------------------------------------------------
      
      de_summary_list[[de_counter]] <- data.frame(
        cluster =
          cluster_id,
        
        phase =
          phase_name,
        
        contrast =
          contrast_name,
        
        numerator =
          numerator,
        
        denominator =
          denominator,
        
        n_numerator =
          eligible_contrasts$n_numerator[
            contrast_index
          ],
        
        n_denominator =
          eligible_contrasts$n_denominator[
            contrast_index
          ],
        
        genes_tested =
          nrow(result),
        
        genes_FDR05 =
          sum(
            result$FDR <
              fdr_threshold,
            na.rm = TRUE
          ),
        
        genes_FDR05_logFC1 =
          sum(
            result$significant_FDR_logFC,
            na.rm = TRUE
          ),
        
        up_FDR05_logFC1 =
          sum(
            result$direction ==
              "Up",
            na.rm = TRUE
          ),
        
        down_FDR05_logFC1 =
          sum(
            result$direction ==
              "Down",
            na.rm = TRUE
          ),
        
        stringsAsFactors = FALSE
      )
      
      
      de_counter <-
        de_counter + 1L
      
      
      message(
        "Genes tested: ",
        nrow(result)
      )
      
      
      message(
        "FDR < 0.05: ",
        nrow(fdr_result)
      )
      
      
      message(
        "FDR < 0.05 & |log2FC| >= 1: ",
        nrow(stringent_result)
      )
      
      
      ## ---------------------------------------------------
      ## BCV / biological coefficient of variation is
      ## phase-level rather than contrast-level and is
      ## already represented in the saved model.
      ##
      ## Generate an MD plot for each contrast.
      ## ---------------------------------------------------
      
      md_filename <- paste0(
        "cluster_",
        safe_name(cluster_id),
        "__",
        safe_name(contrast_name),
        "__MD.pdf"
      )
      
      
      pdf(
        file.path(
          plot_dir,
          md_filename
        ),
        width = 7,
        height = 6,
        useDingbats = FALSE
      )
      
      
      de_status <- decideTests(
        qlf,
        adjust.method = "BH",
        p.value = fdr_threshold,
        lfc = logfc_threshold
      )
      
      
      plotMD(
        qlf,
        status = de_status,
        main = paste0(
          "Cluster ",
          cluster_id,
          "\n",
          contrast_name
        )
      )
      
      
      abline(
        h = c(
          -logfc_threshold,
          logfc_threshold
        ),
        lty = 2
      )
      
      
      dev.off()
    }
  }
}


## =========================================================
## 16. Combine manifest
## =========================================================

if (
  length(manifest_list) > 0L
) {
  
  analysis_manifest <- bind_rows(
    manifest_list
  )
  
} else {
  
  analysis_manifest <- data.frame()
}


write.csv(
  analysis_manifest,
  file.path(
    output_dir,
    "03_analysis_manifest.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 17. Combine gene-filter summaries
## =========================================================

if (
  length(gene_filter_list) > 0L
) {
  
  gene_filter_summary <- bind_rows(
    gene_filter_list
  )
  
} else {
  
  gene_filter_summary <- data.frame()
}


write.csv(
  gene_filter_summary,
  file.path(
    qc_dir,
    "04_filterByExpr_summary.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 18. Combine normalization QC
## =========================================================

if (
  length(normalization_list) > 0L
) {
  
  normalization_summary <- bind_rows(
    normalization_list
  )
  
} else {
  
  normalization_summary <- data.frame()
}


write.csv(
  normalization_summary,
  file.path(
    qc_dir,
    "05_TMM_normalization_factors.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 19. Combine DE summaries
## =========================================================

if (
  length(de_summary_list) > 0L
) {
  
  de_summary <- bind_rows(
    de_summary_list
  )
  
} else {
  
  de_summary <- data.frame()
}


write.csv(
  de_summary,
  file.path(
    output_dir,
    "06_DE_summary.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 20. Create complete cluster x contrast status matrix
## =========================================================

if (
  nrow(analysis_manifest) > 0L
) {
  
  status_matrix <- analysis_manifest |>
    select(
      cluster,
      contrast,
      status
    ) |>
    tidyr::pivot_wider(
      names_from =
        contrast,
      values_from =
        status
    )
  
  
  write.csv(
    status_matrix,
    file.path(
      output_dir,
      "07_cluster_contrast_status_matrix.csv"
    ),
    row.names = FALSE
  )
}


## =========================================================
## 21. Merge DE counts onto complete manifest
##
## Unsupported contrasts therefore remain visible with
## zero/NA DE counts instead of disappearing.
## =========================================================

if (
  nrow(analysis_manifest) > 0L
) {
  
  if (
    nrow(de_summary) > 0L
  ) {
    
    complete_summary <- analysis_manifest |>
      left_join(
        de_summary |>
          select(
            cluster,
            contrast,
            genes_tested,
            genes_FDR05,
            genes_FDR05_logFC1,
            up_FDR05_logFC1,
            down_FDR05_logFC1
          ),
        by = c(
          "cluster",
          "contrast"
        )
      )
    
  } else {
    
    complete_summary <-
      analysis_manifest
  }
  
  
  write.csv(
    complete_summary,
    file.path(
      output_dir,
      "08_complete_analysis_summary.csv"
    ),
    row.names = FALSE
  )
}


## =========================================================
## 22. Session information
## =========================================================

session_file <- file.path(
  output_dir,
  "09_sessionInfo.txt"
)


sink(
  session_file
)

print(
  sessionInfo()
)

sink()


## =========================================================
## 23. Final console summary
## =========================================================

message(
  "\n\n============================================"
)

message(
  "MYELOID edgeR ANALYSIS COMPLETE"
)

message(
  "============================================"
)


if (
  nrow(analysis_manifest) > 0L
) {
  
  message(
    "\nPlanned cluster x contrast analyses: ",
    nrow(analysis_manifest)
  )
  
  
  message(
    "Analysed: ",
    sum(
      analysis_manifest$status ==
        "ANALYSED"
    )
  )
  
  
  message(
    "Not analysed because of insufficient replication: ",
    sum(
      analysis_manifest$status ==
        "NOT_ANALYSED_INSUFFICIENT_REPLICATION"
    )
  )
}


if (
  nrow(de_summary) > 0L
) {
  
  message(
    "\nTotal DE tests completed: ",
    nrow(de_summary)
  )
  
  
  message(
    "Total FDR<0.05 gene calls across tests: ",
    sum(
      de_summary$genes_FDR05,
      na.rm = TRUE
    )
  )
  
  
  message(
    "Total FDR<0.05 & |log2FC|>=1 calls across tests: ",
    sum(
      de_summary$genes_FDR05_logFC1,
      na.rm = TRUE
    )
  )
}


message(
  "\nPriority outputs:"
)


message(
  "  ",
  file.path(
    output_dir,
    "03_analysis_manifest.csv"
  )
)


message(
  "  ",
  file.path(
    output_dir,
    "06_DE_summary.csv"
  )
)


message(
  "  ",
  file.path(
    output_dir,
    "08_complete_analysis_summary.csv"
  )
)


message(
  "\nIndividual DE tables:"
)

message(
  "  ",
  results_dir
)


message(
  "\nQC plots:"
)

message(
  "  ",
  plot_dir
)


message(
  "\nedgeR analysis finished: ",
  Sys.time()
)


quit(
  save = "no",
  status = 0
)