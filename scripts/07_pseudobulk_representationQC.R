############################################################
## 07_pseudobulk_representationQC.R
##
## NHP BAL scRNA-seq
## Myeloid pseudobulk representation QC
##
## PURPOSE
## ---------------------------------------------------------
## Assess whether each of our 17 independently generated
## myeloid clusters has adequate biological representation
## for sample-level pseudobulk differential-expression
## analysis.
##
## THIS SCRIPT DOES NOT:
##   - aggregate pseudobulk counts
##   - perform differential expression
##   - rename clusters
##   - map clusters to paper C0-C16 identities
##
## Retained clean clusters:
##   0-15 and 19
##
## Candidate minimum-cell thresholds:
##   5, 10, 20, 30, 50 cells per sample x cluster
##
## Provisional pseudobulk threshold:
##   >= 10 cells per sample x cluster
############################################################


## =========================================================
## 0. Packages
## =========================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(dplyr)
  library(tidyr)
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
  "Myeloid pseudobulk representation QC started: ",
  Sys.time()
)

message(
  "Working directory: ",
  getwd()
)


## =========================================================
## 2. Input object
##
## Search in priority order.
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


existing_inputs <- input_candidates[file.exists(input_candidates)]


if (length(existing_inputs) == 0L) {
  
  stop(
    "Could not find a clean Figure 6A myeloid object.\nChecked:\n",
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
  "myeloid_pseudobulk_representationQC"
)

table_dir <- file.path(
  output_dir,
  "tables"
)

plot_dir <- file.path(
  output_dir,
  "plots"
)


dir.create(
  table_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  plot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


## =========================================================
## 4. Helper function for PDF output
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


## =========================================================
## 5. Load Seurat object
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
## 6. Inspect metadata
## =========================================================

metadata_columns <- colnames(
  myeloid@meta.data
)


message(
  "\nMetadata columns:\n",
  paste(
    metadata_columns,
    collapse = ", "
  )
)


write.csv(
  
  data.frame(
    metadata_column = metadata_columns
  ),
  
  file.path(
    table_dir,
    "00_metadata_columns.csv"
  ),
  
  row.names = FALSE
)


## =========================================================
## 7. Determine clean cluster variable
##
## Prefer clean_cluster if present.
## Otherwise use seurat_clusters.
## =========================================================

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
## 8. Define OUR 17 retained myeloid clusters
##
## These are deliberately independent of the paper's
## Figure 6 C0-C16 labels.
## =========================================================

retained_clusters <- c(
  "0", "1", "2", "3",
  "4", "5", "6", "7",
  "8", "9", "10", "11",
  "12", "13", "14", "15",
  "19"
)


available_clusters <- sort(
  unique(
    myeloid$pb_cluster
  )
)


message(
  "\nClusters present in source object: ",
  paste(
    available_clusters,
    collapse = ", "
  )
)


missing_clusters <- setdiff(
  retained_clusters,
  available_clusters
)


if (
  length(missing_clusters) > 0L
) {
  
  stop(
    "The following required retained clusters are missing: ",
    paste(
      missing_clusters,
      collapse = ", "
    )
  )
}


## =========================================================
## 9. Subset to the 17 retained clusters
## =========================================================

myeloid17 <- subset(
  myeloid,
  subset =
    pb_cluster %in%
    retained_clusters
)


myeloid17$pb_cluster <- factor(
  myeloid17$pb_cluster,
  levels = retained_clusters
)


message(
  "\nCells retained in 17 myeloid clusters: ",
  ncol(myeloid17)
)


## =========================================================
## 10. Identify sample ID
## =========================================================

sample_candidates <- c(
  "sample_id",
  "sample",
  "Sample",
  "orig.ident"
)


sample_column <- sample_candidates[sample_candidates %in%colnames(myeloid17@meta.data)][1]


if (
  is.na(sample_column)
) {
  
  stop(
    "Could not identify a sample column. Checked: ",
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
## 11. Inspect sample IDs
## =========================================================

sample_ids <- sort(
  unique(
    myeloid17$pb_sample
  )
)


message(
  "\nNumber of biological samples detected: ",
  length(sample_ids)
)


message(
  "Samples:\n",
  paste(
    sample_ids,
    collapse = "\n"
  )
)


## =========================================================
## 12. Map GSM samples to experimental conditions
##
## This is based on the experimental sample structure
## established previously.
## =========================================================

sample_condition_map <- data.frame(
  
  sample_id = paste0(
    "GSM",
    8666381:8666403
  ),
  
  condition = c(
    
    ## GSM8666381-6384
    rep(
      "Naive",
      4
    ),
    
    ## GSM8666385-6388
    rep(
      "BCG_postVac",
      4
    ),
    
    ## GSM8666389-6392
    rep(
      "DeltaSigH_postVac",
      4
    ),
    
    ## GSM8666393-6395
    rep(
      "Unvaccinated_postInf",
      3
    ),
    
    ## GSM8666396-6399
    rep(
      "BCG_postInf",
      4
    ),
    
    ## GSM8666400-6403
    rep(
      "DeltaSigH_postInf",
      4
    )
  ),
  
  stringsAsFactors = FALSE
)


## =========================================================
## 13. Robustly extract GSM accession
##
## Handles sample IDs that contain extra suffixes/prefixes.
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
    "Could not extract GSM accession from these sample IDs:\n",
    paste(
      bad_samples,
      collapse = "\n"
    )
  )
}


## =========================================================
## 14. Attach experimental condition
## =========================================================

condition_lookup <- setNames(
  sample_condition_map$condition,
  sample_condition_map$sample_id
)


myeloid17$condition <- unname(
  condition_lookup[
    myeloid17$GSM
  ]
)


if (
  anyNA(myeloid17$condition)
) {
  
  unknown_gsm <- unique(
    myeloid17$GSM[
      is.na(
        myeloid17$condition
      )
    ]
  )
  
  stop(
    "Experimental condition is missing for:\n",
    paste(
      unknown_gsm,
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
  levels = condition_levels
)


## =========================================================
## 15. Validate sample-to-condition mapping
## =========================================================

observed_sample_map <- myeloid17@meta.data |>
  transmute(
    sample_id =
      pb_sample,
    GSM =
      GSM,
    condition =
      as.character(condition)
  ) |>
  distinct() |>
  arrange(
    condition,
    GSM
  )


write.csv(
  observed_sample_map,
  file.path(
    table_dir,
    "01_sample_condition_map.csv"
  ),
  row.names = FALSE
)


message(
  "\n===== Sample-condition mapping ====="
)

print(
  observed_sample_map,
  row.names = FALSE
)


## =========================================================
## 16. Check number of biological samples per condition
## =========================================================

sample_numbers <- observed_sample_map |>
  count(
    condition,
    name = "n_samples"
  )


write.csv(
  sample_numbers,
  file.path(
    table_dir,
    "02_samples_per_condition.csv"
  ),
  row.names = FALSE
)


message(
  "\n===== Biological samples per condition ====="
)

print(
  sample_numbers,
  row.names = FALSE
)


## =========================================================
## 17. Cell counts per sample x cluster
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
## 18. Complete missing sample x cluster combinations
##
## This is essential.
##
## A missing combination must be represented as ZERO cells,
## not silently disappear from the QC table.
## =========================================================

sample_info <- observed_sample_map |>
  select(
    sample_id,
    GSM,
    condition
  )


cell_counts_complete <- sample_info |>
  crossing(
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
      replace_na(
        n_cells,
        0L
      ),
    
    cluster =
      factor(
        cluster,
        levels =
          retained_clusters
      ),
    
    condition =
      factor(
        condition,
        levels =
          condition_levels
      )
  )


write.csv(
  cell_counts_complete,
  file.path(
    table_dir,
    "03_cells_per_sample_per_cluster.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 19. Basic cluster abundance summary
## =========================================================

cluster_summary <- cell_counts_complete |>
  group_by(
    cluster
  ) |>
  summarise(
    
    total_cells =
      sum(n_cells),
    
    median_cells_per_sample =
      median(n_cells),
    
    mean_cells_per_sample =
      mean(n_cells),
    
    min_cells =
      min(n_cells),
    
    max_cells =
      max(n_cells),
    
    samples_with_any_cells =
      sum(
        n_cells > 0
      ),
    
    .groups = "drop"
  )


write.csv(
  cluster_summary,
  file.path(
    table_dir,
    "04_cluster_abundance_summary.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 20. Candidate representation thresholds
## =========================================================

candidate_thresholds <- c(
  5,
  10,
  20,
  30,
  50
)


threshold_summary <- bind_rows(
  
  lapply(
    candidate_thresholds,
    function(threshold) {
      
      cell_counts_complete |>
        group_by(
          cluster,
          condition
        ) |>
        summarise(
          
          threshold =
            threshold,
          
          n_total_samples =
            n(),
          
          n_samples_passing =
            sum(
              n_cells >= threshold
            ),
          
          proportion_samples_passing =
            mean(
              n_cells >= threshold
            ),
          
          median_cells =
            median(n_cells),
          
          min_cells =
            min(n_cells),
          
          max_cells =
            max(n_cells),
          
          .groups = "drop"
        )
    }
  )
)


write.csv(
  threshold_summary,
  file.path(
    table_dir,
    "05_representation_across_thresholds.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 21. Provisional >=10-cell representation
## =========================================================

provisional_threshold <- 10


representation10 <- threshold_summary |>
  filter(
    threshold ==
      provisional_threshold
  )


write.csv(
  representation10,
  file.path(
    table_dir,
    "06_representation_at_10_cells.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 22. Define intended contrasts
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
  
  condition_A = c(
    
    "BCG_postVac",
    
    "DeltaSigH_postVac",
    
    "DeltaSigH_postVac",
    
    "BCG_postInf",
    
    "DeltaSigH_postInf",
    
    "DeltaSigH_postInf"
  ),
  
  condition_B = c(
    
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
  contrast_table,
  file.path(
    table_dir,
    "07_planned_contrasts.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 23. Contrast-level representation at >=10 cells
##
## We report biological replicates available on BOTH sides
## of every intended comparison.
##
## This is the most important QC table for deciding which
## cluster-specific edgeR contrasts are viable.
## =========================================================

representation_lookup <- representation10 |>
  select(
    cluster,
    condition,
    n_samples_passing
  )


contrast_representation <- bind_rows(
  
  lapply(
    seq_len(
      nrow(contrast_table)
    ),
    function(i) {
      
      contrast_name <-
        contrast_table$contrast[i]
      
      condition_A <-
        contrast_table$condition_A[i]
      
      condition_B <-
        contrast_table$condition_B[i]
      
      
      A <- representation_lookup |>
        filter(
          condition ==
            condition_A
        ) |>
        select(
          cluster,
          n_A =
            n_samples_passing
        )
      
      
      B <- representation_lookup |>
        filter(
          condition ==
            condition_B
        ) |>
        select(
          cluster,
          n_B =
            n_samples_passing
        )
      
      
      full_join(
        A,
        B,
        by = "cluster"
      ) |>
        mutate(
          
          contrast =
            contrast_name,
          
          condition_A =
            condition_A,
          
          condition_B =
            condition_B,
          
          n_A =
            replace_na(
              n_A,
              0L
            ),
          
          n_B =
            replace_na(
              n_B,
              0L
            ),
          
          min_replicates =
            pmin(
              n_A,
              n_B
            )
        )
    }
  )
)


## =========================================================
## 24. Preliminary contrast viability
##
## These are QC flags, NOT absolute statistical laws.
##
## READY:
##   >=3 represented biological samples in each group
##
## LIMITED:
##   exactly 2 in the smaller group
##
## NOT_RECOMMENDED:
##   fewer than 2 in either group
## =========================================================

contrast_representation <- contrast_representation |>
  mutate(
    
    representation_status =
      case_when(
        
        min_replicates >= 3 ~
          "READY",
        
        min_replicates == 2 ~
          "LIMITED",
        
        TRUE ~
          "NOT_RECOMMENDED"
      )
  ) |>
  arrange(
    as.numeric(
      as.character(cluster)
    ),
    contrast
  )


write.csv(
  contrast_representation,
  file.path(
    table_dir,
    "08_contrast_representation_at_10_cells.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 25. Compact cluster-level readiness summary
## =========================================================

cluster_readiness <- contrast_representation |>
  group_by(
    cluster
  ) |>
  summarise(
    
    n_contrasts_ready =
      sum(
        representation_status ==
          "READY"
      ),
    
    n_contrasts_limited =
      sum(
        representation_status ==
          "LIMITED"
      ),
    
    n_contrasts_not_recommended =
      sum(
        representation_status ==
          "NOT_RECOMMENDED"
      ),
    
    .groups = "drop"
  )


write.csv(
  cluster_readiness,
  file.path(
    table_dir,
    "09_cluster_pseudobulk_readiness_summary.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 26. Plot 1:
## Sample x cluster cell-count heatmap
##
## log10(n + 1) avoids extremely abundant clusters
## dominating the colour scale.
## =========================================================

heatmap_data <- cell_counts_complete |>
  mutate(
    
    log10_cells =
      log10(
        n_cells + 1
      ),
    
    sample_label =
      paste(
        GSM,
        condition,
        sep = "\n"
      )
  )


sample_order <- observed_sample_map |>
  mutate(
    
    condition =
      factor(
        condition,
        levels =
          condition_levels
      )
    
  ) |>
  arrange(
    condition,
    GSM
  ) |>
  mutate(
    
    sample_label =
      paste(
        GSM,
        condition,
        sep = "\n"
      )
    
  ) |>
  pull(
    sample_label
  )


heatmap_data$sample_label <- factor(
  heatmap_data$sample_label,
  levels =
    sample_order
)


p1 <- ggplot(
  heatmap_data,
  aes(
    x = sample_label,
    y = cluster,
    fill = log10_cells
  )
) +
  
  geom_tile(
    colour = "white",
    linewidth = 0.25
  ) +
  
  geom_text(
    aes(
      label =
        n_cells
    ),
    size = 2.3
  ) +
  
  scale_fill_gradient(
    low = "white",
    high = "steelblue"
  ) +
  
  labs(
    
    title =
      "Representation of the 17 myeloid clusters across biological samples",
    
    subtitle =
      "Numbers show cells contributing to each sample × cluster combination",
    
    x =
      "Biological sample",
    
    y =
      "Our myeloid cluster",
    
    fill =
      "log10(cells + 1)"
  ) +
  
  theme_classic() +
  
  theme(
    
    axis.text.x =
      element_text(
        angle = 90,
        hjust = 1,
        vjust = 0.5,
        size = 7
      ),
    
    axis.text.y =
      element_text(
        size = 9
      )
  )


save_pdf(
  
  file.path(
    plot_dir,
    "01_sample_cluster_cellcount_heatmap.pdf"
  ),
  
  p1,
  
  width = 18,
  
  height = 10
)


## =========================================================
## 27. Plot 2:
## Samples represented at >=10 cells
## =========================================================

p2 <- ggplot(
  representation10,
  aes(
    x = condition,
    y = n_samples_passing
  )
) +
  
  geom_col() +
  
  facet_wrap(
    ~ cluster,
    ncol = 4
  ) +
  
  geom_hline(
    yintercept = 3,
    linetype = "dashed"
  ) +
  
  scale_y_continuous(
    breaks = 0:4,
    limits = c(0, 4)
  ) +
  
  labs(
    
    title =
      "Biological-sample representation at >=10 cells",
    
    subtitle =
      "Dashed line indicates 3 represented biological samples",
    
    x =
      NULL,
    
    y =
      "Samples with >=10 cells"
  ) +
  
  theme_classic() +
  
  theme(
    
    axis.text.x =
      element_text(
        angle = 60,
        hjust = 1,
        size = 6
      ),
    
    strip.text =
      element_text(
        size = 9
      )
  )


save_pdf(
  
  file.path(
    plot_dir,
    "02_representation_at_10_cells.pdf"
  ),
  
  p2,
  
  width = 16,
  
  height = 15
)


## =========================================================
## 28. Plot 3:
## Threshold sensitivity
## =========================================================

p3 <- ggplot(
  threshold_summary,
  aes(
    x = threshold,
    y = n_samples_passing,
    group = condition
  )
) +
  
  geom_line() +
  
  geom_point() +
  
  facet_wrap(
    ~ cluster,
    ncol = 4
  ) +
  
  scale_x_continuous(
    breaks =
      candidate_thresholds
  ) +
  
  scale_y_continuous(
    breaks = 0:4,
    limits = c(0, 4)
  ) +
  
  labs(
    
    title =
      "Sensitivity of biological representation to minimum cell threshold",
    
    x =
      "Minimum cells per sample × cluster",
    
    y =
      "Biological samples retained",
    
    colour =
      "Condition"
  ) +
  
  theme_classic() +
  
  theme(
    
    axis.text.x =
      element_text(
        angle = 45,
        hjust = 1
      )
  )


save_pdf(
  
  file.path(
    plot_dir,
    "03_cell_threshold_sensitivity.pdf"
  ),
  
  p3,
  
  width = 17,
  
  height = 15
)


## =========================================================
## 29. Plot 4:
## Contrast readiness heatmap
## =========================================================

readiness_numeric <- contrast_representation |>
  mutate(
    
    readiness_score =
      case_when(
        
        representation_status ==
          "READY" ~ 2,
        
        representation_status ==
          "LIMITED" ~ 1,
        
        TRUE ~ 0
      ),
    
    label =
      paste0(
        n_A,
        " vs ",
        n_B
      )
  )


p4 <- ggplot(
  readiness_numeric,
  aes(
    x = contrast,
    y = cluster,
    fill = readiness_score
  )
) +
  
  geom_tile(
    colour = "white",
    linewidth = 0.4
  ) +
  
  geom_text(
    aes(
      label =
        label
    ),
    size = 3
  ) +
  
  scale_fill_gradient(
    low = "white",
    high = "steelblue",
    breaks = c(
      0,
      1,
      2
    ),
    labels = c(
      "Not recommended",
      "Limited",
      "Ready"
    )
  ) +
  
  labs(
    
    title =
      "Preliminary pseudobulk contrast representation",
    
    subtitle =
      "Values show represented biological samples in the two comparison groups at >=10 cells",
    
    x =
      "Planned contrast",
    
    y =
      "Our myeloid cluster",
    
    fill =
      "Representation"
  ) +
  
  theme_classic() +
  
  theme(
    
    axis.text.x =
      element_text(
        angle = 45,
        hjust = 1
      )
  )


save_pdf(
  
  file.path(
    plot_dir,
    "04_contrast_readiness_heatmap.pdf"
  ),
  
  p4,
  
  width = 16,
  
  height = 10
)


## =========================================================
## 30. Save metadata for downstream pseudobulk construction
##
## This contains one row PER CELL.
##
## We save metadata only -- not a modified Seurat object.
## =========================================================

pb_cell_metadata <- myeloid17@meta.data |>
  transmute(
    
    cell =
      rownames(
        myeloid17@meta.data
      ),
    
    sample_id =
      pb_sample,
    
    GSM =
      GSM,
    
    condition =
      as.character(condition),
    
    cluster =
      as.character(pb_cluster)
  )


write.csv(
  pb_cell_metadata,
  file.path(
    table_dir,
    "10_myeloid17_cell_metadata.csv"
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
  "MYELOID PSEUDOBULK REPRESENTATION QC"
)

message(
  "============================================"
)


message(
  "\nRetained clusters: ",
  length(retained_clusters)
)


message(
  "Biological samples: ",
  length(
    unique(
      myeloid17$GSM
    )
  )
)


message(
  "\n===== Cluster abundance ====="
)

print(
  cluster_summary,
  n = Inf
)


message(
  "\n===== Contrast readiness at >=10 cells ====="
)

print(
  cluster_readiness,
  n = Inf
)


message(
  "\nDetailed contrast table:"
)

print(
  contrast_representation,
  n = Inf
)


## =========================================================
## 32. Finish
## =========================================================

message(
  "\nPriority outputs:"
)

message(
  file.path(
    table_dir,
    "03_cells_per_sample_per_cluster.csv"
  )
)

message(
  file.path(
    table_dir,
    "05_representation_across_thresholds.csv"
  )
)

message(
  file.path(
    table_dir,
    "08_contrast_representation_at_10_cells.csv"
  )
)

message(
  file.path(
    table_dir,
    "09_cluster_pseudobulk_readiness_summary.csv"
  )
)

message(
  file.path(
    plot_dir,
    "01_sample_cluster_cellcount_heatmap.pdf"
  )
)

message(
  file.path(
    plot_dir,
    "04_contrast_readiness_heatmap.pdf"
  )
)


message(
  "\nRepresentation QC completed successfully: ",
  Sys.time()
)


quit(
  save = "no",
  status = 0
)