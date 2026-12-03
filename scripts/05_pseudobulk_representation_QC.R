############################################################
## 05_pseudobulk_representation_QC.R
##
## Purpose:
## Assess pseudobulk representation by:
##   cell type × experimental condition
##
## Cell thresholds examined:
##   >= 10 cells
##   >= 20 cells
##   >= 30 cells
##
## Input:
##   data/pseudobulk_metadata.csv
##
## Output:
##   output/pseudobulk/representation_QC/
############################################################


## =========================================================
## 1. Load packages
## =========================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})


## =========================================================
## 2. Define paths
## =========================================================

metadata_file <- "data/pseudobulk_metadata.csv"

output_dir <- "output/pseudobulk/representation_QC"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


## =========================================================
## 3. Read pseudobulk metadata
## =========================================================

pb_meta <- read.csv(
  metadata_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


## =========================================================
## 4. Remove accidental unnamed CSV columns
## =========================================================

empty_names <- is.na(names(pb_meta)) |
  trimws(names(pb_meta)) == ""

if (any(empty_names)) {
  
  message(
    "Removing ",
    sum(empty_names),
    " unnamed column(s) from metadata."
  )
  
  pb_meta <- pb_meta[
    ,
    !empty_names,
    drop = FALSE
  ]
}


## Confirm all remaining columns have names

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


message(
  "Metadata successfully loaded."
)

message(
  "Rows in pseudobulk metadata: ",
  nrow(pb_meta)
)

message(
  "Columns in metadata after cleanup: ",
  ncol(pb_meta)
)

message(
  "Column names:"
)

print(
  names(pb_meta)
)


## =========================================================
## 5. Check required columns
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
    "Missing required columns: ",
    paste(
      missing_columns,
      collapse = ", "
    )
  )
}


message(
  "All required metadata columns are present."
)


## =========================================================
## 6. Convert QC variables to numeric
## =========================================================

pb_meta$n_cells <- as.numeric(
  pb_meta$n_cells
)

pb_meta$library_size <- as.numeric(
  pb_meta$library_size
)


if (anyNA(pb_meta$n_cells)) {
  
  stop(
    "NA values detected in n_cells after numeric conversion."
  )
}


if (anyNA(pb_meta$library_size)) {
  
  stop(
    "NA values detected in library_size after numeric conversion."
  )
}


## =========================================================
## 7. Check for missing experimental metadata
## =========================================================

metadata_columns_to_check <- c(
  "GSM",
  "sample_id",
  "cell_type",
  "pseudobulk_id",
  "group",
  "phase",
  "condition"
)


missing_metadata <- sapply(
  pb_meta[
    ,
    metadata_columns_to_check,
    drop = FALSE
  ],
  function(x) {
    
    sum(
      is.na(x) |
        trimws(as.character(x)) == ""
    )
  }
)


message(
  "\n===== Missing metadata check ====="
)

print(
  missing_metadata
)


if (any(missing_metadata > 0)) {
  
  warning(
    "Missing values were detected in one or more metadata columns."
  )
  
} else {
  
  message(
    "No missing values detected in required metadata columns."
  )
}


## =========================================================
## 8. Check number of GSM samples
## =========================================================

n_gsm <- dplyr::n_distinct(
  pb_meta$GSM
)


message(
  "\nNumber of unique GSM samples: ",
  n_gsm
)


if (n_gsm != 23L) {
  
  warning(
    "Expected 23 unique GSM samples, but found ",
    n_gsm,
    "."
  )
  
} else {
  
  message(
    "Correct: all 23 GSM samples are represented."
  )
}


## =========================================================
## 9. Check pseudobulk IDs are unique
## =========================================================

duplicated_pb <- pb_meta %>%
  count(
    pseudobulk_id,
    name = "n"
  ) %>%
  filter(
    n > 1
  )


if (nrow(duplicated_pb) > 0L) {
  
  print(
    as.data.frame(duplicated_pb),
    row.names = FALSE
  )
  
  stop(
    "Duplicated pseudobulk IDs detected."
  )
  
} else {
  
  message(
    "All pseudobulk IDs are unique."
  )
}


## =========================================================
## 10. Define expected experimental conditions
## =========================================================

expected_conditions <- c(
  "Naive",
  "BCG_postVac",
  "DeltaSigH_postVac",
  "Unvaccinated_postInf",
  "BCG_postInf",
  "DeltaSigH_postInf"
)


## =========================================================
## 11. Experimental condition summary
## =========================================================

condition_summary <- pb_meta %>%
  distinct(
    GSM,
    group,
    phase,
    condition
  ) %>%
  count(
    group,
    phase,
    condition,
    name = "n_samples"
  ) %>%
  arrange(
    phase,
    group,
    condition
  )


message(
  "\n===== Experimental condition summary ====="
)


print(
  as.data.frame(condition_summary),
  row.names = FALSE
)


write.csv(
  condition_summary,
  file.path(
    output_dir,
    "01_condition_sample_counts.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 12. Check expected six-condition design
## =========================================================

observed_conditions <- unique(
  pb_meta$condition
)


missing_conditions <- setdiff(
  expected_conditions,
  observed_conditions
)


unexpected_conditions <- setdiff(
  observed_conditions,
  expected_conditions
)


if (length(missing_conditions) > 0L) {
  
  warning(
    "Expected conditions missing: ",
    paste(
      missing_conditions,
      collapse = ", "
    )
  )
}


if (length(unexpected_conditions) > 0L) {
  
  warning(
    "Unexpected conditions detected: ",
    paste(
      unexpected_conditions,
      collapse = ", "
    )
  )
}


if (
  length(missing_conditions) == 0L &&
  length(unexpected_conditions) == 0L
) {
  
  message(
    "All six expected experimental conditions are present."
  )
}


## =========================================================
## 13. Expected biological sample numbers
## =========================================================

expected_sample_numbers <- data.frame(
  
  condition = c(
    "Naive",
    "BCG_postVac",
    "DeltaSigH_postVac",
    "Unvaccinated_postInf",
    "BCG_postInf",
    "DeltaSigH_postInf"
  ),
  
  expected_n = c(
    4,
    4,
    4,
    3,
    4,
    4
  ),
  
  stringsAsFactors = FALSE
)


observed_sample_numbers <- pb_meta %>%
  distinct(
    GSM,
    condition
  ) %>%
  count(
    condition,
    name = "observed_n"
  )


sample_number_check <- expected_sample_numbers %>%
  left_join(
    observed_sample_numbers,
    by = "condition"
  ) %>%
  mutate(
    
    observed_n = replace_na(
      observed_n,
      0L
    ),
    
    correct =
      expected_n == observed_n
  )


message(
  "\n===== Expected versus observed samples ====="
)


print(
  as.data.frame(sample_number_check),
  row.names = FALSE
)


write.csv(
  sample_number_check,
  file.path(
    output_dir,
    "01b_expected_vs_observed_samples.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 14. Observed representation before filtering
## =========================================================

observed_representation <- pb_meta %>%
  group_by(
    cell_type,
    condition
  ) %>%
  summarise(
    
    n_libraries =
      n_distinct(GSM),
    
    median_cells =
      median(
        n_cells,
        na.rm = TRUE
      ),
    
    min_cells =
      min(
        n_cells,
        na.rm = TRUE
      ),
    
    max_cells =
      max(
        n_cells,
        na.rm = TRUE
      ),
    
    median_library_size =
      median(
        library_size,
        na.rm = TRUE
      ),
    
    min_library_size =
      min(
        library_size,
        na.rm = TRUE
      ),
    
    max_library_size =
      max(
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
  observed_representation,
  file.path(
    output_dir,
    "02_observed_representation.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 15. Define cell thresholds
## =========================================================

thresholds <- c(
  10,
  20,
  30
)


## =========================================================
## 16. Calculate representation at each threshold
## =========================================================

threshold_representation <- bind_rows(
  
  lapply(
    thresholds,
    
    function(threshold_value) {
      
      pb_meta %>%
        group_by(
          cell_type,
          condition
        ) %>%
        summarise(
          
          n_total =
            n_distinct(GSM),
          
          n_pass =
            n_distinct(
              GSM[
                n_cells >= threshold_value
              ]
            ),
          
          .groups = "drop"
        ) %>%
        
        mutate(
          threshold =
            threshold_value
        )
    }
  )
)


threshold_representation <-
  threshold_representation %>%
  arrange(
    threshold,
    cell_type,
    condition
  )


write.csv(
  threshold_representation,
  file.path(
    output_dir,
    "03_representation_by_threshold_long.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 17. Generate wide representation tables
## =========================================================

for (threshold_value in thresholds) {
  
  temp <- threshold_representation %>%
    filter(
      threshold ==
        threshold_value
    ) %>%
    select(
      cell_type,
      condition,
      n_pass
    ) %>%
    pivot_wider(
      names_from = condition,
      values_from = n_pass,
      values_fill = 0
    )
  
  
  desired_columns <- c(
    "cell_type",
    expected_conditions
  )
  
  
  desired_columns <-
    desired_columns[
      desired_columns %in%
        colnames(temp)
    ]
  
  
  temp <- temp %>%
    select(
      all_of(
        desired_columns
      )
    )
  
  
  write.csv(
    temp,
    file.path(
      output_dir,
      paste0(
        "04_representation_min",
        threshold_value,
        "_cells.csv"
      )
    ),
    row.names = FALSE
  )
}


## =========================================================
## 18. Combined threshold summary
## =========================================================

combined_table <-
  threshold_representation %>%
  
  mutate(
    threshold =
      paste0(
        "min",
        threshold
      )
  ) %>%
  
  select(
    cell_type,
    condition,
    threshold,
    n_pass
  ) %>%
  
  pivot_wider(
    names_from = threshold,
    values_from = n_pass,
    values_fill = 0
  ) %>%
  
  arrange(
    cell_type,
    condition
  )


write.csv(
  combined_table,
  file.path(
    output_dir,
    "05_combined_threshold_summary.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 19. Create >=20-cell representation heatmap
## =========================================================

plot_data <-
  threshold_representation %>%
  filter(
    threshold == 20
  )


plot_data$condition <- factor(
  plot_data$condition,
  levels = expected_conditions
)


p <- ggplot(
  plot_data,
  aes(
    x = condition,
    y = cell_type,
    fill = n_pass
  )
) +
  
  geom_tile(
    colour = "white",
    linewidth = 0.5
  ) +
  
  geom_text(
    aes(
      label = n_pass
    ),
    size = 4
  ) +
  
  labs(
    title =
      "Pseudobulk representation",
    
    subtitle =
      "Number of biological libraries containing >=20 cells",
    
    x = NULL,
    y = NULL,
    fill = "Libraries"
  ) +
  
  theme_bw() +
  
  theme(
    
    axis.text.x =
      element_text(
        angle = 45,
        hjust = 1
      ),
    
    panel.grid =
      element_blank()
  )


ggsave(
  filename = file.path(
    output_dir,
    "06_representation_min20_cells.pdf"
  ),
  plot = p,
  width = 11,
  height = 7
)


## =========================================================
## 20. Print >=10-cell representation
## =========================================================

message(
  "\n===== Representation at >=10 cells ====="
)


temp10 <-
  threshold_representation %>%
  
  filter(
    threshold == 10
  ) %>%
  
  select(
    cell_type,
    condition,
    n_total,
    n_pass
  ) %>%
  
  arrange(
    cell_type,
    condition
  )


print(
  as.data.frame(temp10),
  row.names = FALSE
)


## =========================================================
## 21. Print >=20-cell representation
## =========================================================

message(
  "\n===== Representation at >=20 cells ====="
)


temp20 <-
  threshold_representation %>%
  
  filter(
    threshold == 20
  ) %>%
  
  select(
    cell_type,
    condition,
    n_total,
    n_pass
  ) %>%
  
  arrange(
    cell_type,
    condition
  )


print(
  as.data.frame(temp20),
  row.names = FALSE
)


## =========================================================
## 22. Print >=30-cell representation
## =========================================================

message(
  "\n===== Representation at >=30 cells ====="
)


temp30 <-
  threshold_representation %>%
  
  filter(
    threshold == 30
  ) %>%
  
  select(
    cell_type,
    condition,
    n_total,
    n_pass
  ) %>%
  
  arrange(
    cell_type,
    condition
  )


print(
  as.data.frame(temp30),
  row.names = FALSE
)


## =========================================================
## 23. Final summary
## =========================================================

message(
  "\n============================================"
)

message(
  "Pseudobulk representation QC complete."
)

message(
  "Unique GSM samples: ",
  dplyr::n_distinct(
    pb_meta$GSM
  )
)

message(
  "Number of cell types: ",
  dplyr::n_distinct(
    pb_meta$cell_type
  )
)

message(
  "Number of conditions: ",
  dplyr::n_distinct(
    pb_meta$condition
  )
)

message(
  "Output directory: ",
  output_dir
)

message(
  "============================================"
)