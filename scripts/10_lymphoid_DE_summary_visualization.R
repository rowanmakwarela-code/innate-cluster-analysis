############################################################
## 10_lymphoid_DE_summary_visualization.R
##
## NHP BAL scRNA-seq
## Lymphoid pseudobulk edgeR summary and visualization
##
## INPUT:
##   output/pseudobulk/edgeR_min10/
##
## Populations:
##   B_cells
##   CD4_T_cells_1
##   CD8b_NK
##   gamma_delta_T_cells
##
## This script DOES NOT rerun edgeR.
## It summarizes the existing 24 DE analyses.
##
## Statistical DE:
##   FDR < 0.05
##
## Reporting threshold:
##   FDR < 0.05 AND |log2FC| >= 1
############################################################


## =========================================================
## 0. Packages
## =========================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})


## =========================================================
## 1. Project directory
## =========================================================

project_dir <-
  "/scratch/mskmoe003/Sc-rnaseq/projects/nhp_work"

setwd(project_dir)

cat(
  "Working directory: ",
  getwd(),
  "\n",
  sep = ""
)


## =========================================================
## 2. Input / output
## =========================================================

input_dir <-
  "output/pseudobulk/edgeR_min10"

output_dir <-
  "output/lymphoid_DE_summary"

table_dir <-
  file.path(
    output_dir,
    "tables"
  )

plot_dir <-
  file.path(
    output_dir,
    "plots"
  )

volcano_dir <-
  file.path(
    plot_dir,
    "volcano"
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

dir.create(
  volcano_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


## =========================================================
## 3. Analysis settings
## =========================================================

fdr_threshold <- 0.05

logfc_threshold <- 1

top_n_genes <- 10

max_heatmap_genes <- 50


## =========================================================
## 4. Lymphoid populations
##
## Directory name -> biological label
## =========================================================

celltype_map <- c(
  
  "B_cells" =
    "B cells",
  
  "CD4_T_cells_1" =
    "CD4+ T cells-1",
  
  "CD8b_NK" =
    "CD8b+/NK",
  
  "gamma_delta_T_cells" =
    "gamma-delta T cells"
)


celltype_dirs <-
  names(
    celltype_map
  )


celltype_order <-
  unname(
    celltype_map
  )


## =========================================================
## 5. Contrast definitions
## =========================================================

contrast_order <- c(
  
  "BCG_postVac_vs_Naive",
  
  "DeltaSigH_postVac_vs_Naive",
  
  "DeltaSigH_postVac_vs_BCG_postVac",
  
  "BCG_postInf_vs_Unvaccinated_postInf",
  
  "DeltaSigH_postInf_vs_Unvaccinated_postInf",
  
  "DeltaSigH_postInf_vs_BCG_postInf"
)


## =========================================================
## 6. Validate input directory
## =========================================================

if (!dir.exists(input_dir)) {
  
  stop(
    "Input directory not found: ",
    input_dir
  )
}


cat(
  "\nInput directory:\n  ",
  input_dir,
  "\n",
  sep = ""
)


## =========================================================
## 7. Construct the expected 24 DE files
## =========================================================

expected_grid <- expand.grid(
  
  celltype_dir =
    celltype_dirs,
  
  contrast =
    contrast_order,
  
  stringsAsFactors = FALSE
)


expected_grid$file <- file.path(
  
  input_dir,
  
  expected_grid$celltype_dir,
  
  paste0(
    "DE_",
    expected_grid$contrast,
    ".csv"
  )
)


expected_grid$cell_type <-
  unname(
    celltype_map[
      expected_grid$celltype_dir
    ]
  )


expected_grid$file_exists <-
  file.exists(
    expected_grid$file
  )


cat(
  "\nExpected DE result files: ",
  nrow(expected_grid),
  "\n",
  sep = ""
)


cat(
  "Files found: ",
  sum(expected_grid$file_exists),
  "\n",
  sep = ""
)


cat(
  "Files missing: ",
  sum(!expected_grid$file_exists),
  "\n",
  sep = ""
)


if (any(!expected_grid$file_exists)) {
  
  cat(
    "\nMissing files:\n"
  )
  
  print(
    expected_grid$file[
      !expected_grid$file_exists
    ]
  )
  
  stop(
    "One or more expected lymphoid DE files are missing."
  )
}


write.csv(
  
  expected_grid,
  
  file.path(
    table_dir,
    "00_input_DE_files.csv"
  ),
  
  row.names = FALSE
)


## =========================================================
## 8. Read all 24 DE result tables
## =========================================================

cat(
  "\nReading lymphoid edgeR results...\n"
)


result_list <-
  vector(
    "list",
    nrow(expected_grid)
  )


for (i in seq_len(nrow(expected_grid))) {
  
  f <-
    expected_grid$file[i]
  
  current_celltype <-
    expected_grid$cell_type[i]
  
  current_celltype_dir <-
    expected_grid$celltype_dir[i]
  
  current_contrast <-
    expected_grid$contrast[i]
  
  
  cat(
    "[",
    i,
    "/",
    nrow(expected_grid),
    "] ",
    current_celltype,
    " | ",
    current_contrast,
    "\n",
    sep = ""
  )
  
  
  x <- read.csv(
    f,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  
  ## -------------------------------------------------------
  ## Identify gene column
  ## -------------------------------------------------------
  
  gene_candidates <- c(
    "gene",
    "Gene",
    "genes",
    "GeneID",
    "feature",
    "Feature",
    "X"
  )
  
  
  gene_col <-
    gene_candidates[
      gene_candidates %in%
        colnames(x)
    ][1]
  
  
  if (is.na(gene_col)) {
    
    stop(
      paste0(
        "Could not identify the gene column in:\n",
        f,
        "\nColumns are:\n",
        paste(
          colnames(x),
          collapse = ", "
        )
      )
    )
  }
  
  
  x$gene <-
    as.character(
      x[[gene_col]]
    )
  
  
  ## -------------------------------------------------------
  ## Required edgeR columns
  ## -------------------------------------------------------
  
  required_columns <- c(
    "logFC",
    "PValue",
    "FDR"
  )
  
  
  missing_columns <- setdiff(
    required_columns,
    colnames(x)
  )
  
  
  if (length(missing_columns) > 0L) {
    
    stop(
      paste0(
        "Missing required edgeR columns in:\n",
        f,
        "\nMissing: ",
        paste(
          missing_columns,
          collapse = ", "
        )
      )
    )
  }
  
  
  ## -------------------------------------------------------
  ## Standardize values
  ## -------------------------------------------------------
  
  x$logFC <-
    suppressWarnings(
      as.numeric(
        x$logFC
      )
    )
  
  
  x$PValue <-
    suppressWarnings(
      as.numeric(
        x$PValue
      )
    )
  
  
  x$FDR <-
    suppressWarnings(
      as.numeric(
        x$FDR
      )
    )
  
  
  x$cell_type <-
    current_celltype
  
  
  x$celltype_dir <-
    current_celltype_dir
  
  
  x$contrast <-
    current_contrast
  
  
  x$source_file <-
    f
  
  
  result_list[[i]] <-
    x
}


all_results <-
  bind_rows(
    result_list
  )


cat(
  "\nCombined rows: ",
  nrow(all_results),
  "\n",
  sep = ""
)


## =========================================================
## 9. Define significance
## =========================================================

all_results <- all_results |>
  mutate(
    
    FDR_significant =
      !is.na(FDR) &
      FDR < fdr_threshold,
    
    DE_significant =
      FDR_significant &
      !is.na(logFC) &
      abs(logFC) >= logfc_threshold,
    
    direction =
      case_when(
        
        DE_significant &
          logFC >= logfc_threshold
        ~ "Up",
        
        DE_significant &
          logFC <= -logfc_threshold
        ~ "Down",
        
        TRUE
        ~ "Not significant"
      ),
    
    neg_log10_FDR =
      -log10(
        pmax(
          FDR,
          .Machine$double.xmin
        )
      )
  )


## =========================================================
## 10. Save combined results
## =========================================================

write.csv(
  
  all_results,
  
  file.path(
    table_dir,
    "01_all_edgeR_results_combined.csv"
  ),
  
  row.names = FALSE
)


## =========================================================
## 11. Significant DE genes
## =========================================================

sig_results <- all_results |>
  filter(
    DE_significant
  ) |>
  arrange(
    contrast,
    cell_type,
    FDR,
    desc(abs(logFC))
  )


write.csv(
  
  sig_results,
  
  file.path(
    table_dir,
    "02_all_significant_DE_genes_FDR05_logFC1.csv"
  ),
  
  row.names = FALSE
)


cat(
  "\nSignificant DE calls: ",
  nrow(sig_results),
  "\n",
  sep = ""
)


cat(
  "Upregulated calls: ",
  sum(
    sig_results$direction == "Up"
  ),
  "\n",
  sep = ""
)


cat(
  "Downregulated calls: ",
  sum(
    sig_results$direction == "Down"
  ),
  "\n",
  sep = ""
)


## =========================================================
## 12. Top 10 genes per population × contrast
## =========================================================

top10 <- sig_results |>
  group_by(
    cell_type,
    contrast
  ) |>
  arrange(
    FDR,
    desc(abs(logFC)),
    .by_group = TRUE
  ) |>
  slice_head(
    n = top_n_genes
  ) |>
  ungroup()


write.csv(
  
  top10,
  
  file.path(
    table_dir,
    "03_top10_significant_genes_per_celltype_contrast.csv"
  ),
  
  row.names = FALSE
)


## =========================================================
## 13. Complete cell-type × contrast grid
## =========================================================

tested_grid <- expected_grid |>
  select(
    cell_type,
    contrast
  )


## =========================================================
## 14. Total DE counts
## =========================================================

de_counts <- sig_results |>
  count(
    cell_type,
    contrast,
    name = "n_DE"
  )


de_counts_complete <- tested_grid |>
  left_join(
    de_counts,
    by = c(
      "cell_type",
      "contrast"
    )
  ) |>
  mutate(
    n_DE =
      replace_na(
        n_DE,
        0L
      )
  )


write.csv(
  
  de_counts_complete,
  
  file.path(
    table_dir,
    "04_celltype_contrast_DE_counts.csv"
  ),
  
  row.names = FALSE
)


## =========================================================
## 15. Directional DE counts
## =========================================================

direction_counts <- sig_results |>
  count(
    cell_type,
    contrast,
    direction,
    name = "n_genes"
  )


direction_complete <- expand.grid(
  
  cell_type =
    celltype_order,
  
  contrast =
    contrast_order,
  
  direction =
    c(
      "Up",
      "Down"
    ),
  
  stringsAsFactors = FALSE
  
) |>
  left_join(
    
    direction_counts,
    
    by = c(
      "cell_type",
      "contrast",
      "direction"
    )
    
  ) |>
  mutate(
    
    n_genes =
      replace_na(
        n_genes,
        0L
      )
  )


write.csv(
  
  direction_complete,
  
  file.path(
    table_dir,
    "05_directional_DE_counts.csv"
  ),
  
  row.names = FALSE
)


## =========================================================
## 16. Recurrent genes by contrast
## =========================================================

recurrent_by_contrast <- sig_results |>
  distinct(
    contrast,
    cell_type,
    gene,
    direction
  ) |>
  group_by(
    contrast,
    gene
  ) |>
  summarise(
    
    n_celltypes =
      n_distinct(
        cell_type
      ),
    
    n_up =
      sum(
        direction == "Up"
      ),
    
    n_down =
      sum(
        direction == "Down"
      ),
    
    celltypes =
      paste(
        sort(
          unique(
            cell_type
          )
        ),
        collapse = "; "
      ),
    
    .groups = "drop"
  ) |>
  arrange(
    contrast,
    desc(n_celltypes),
    gene
  )


write.csv(
  
  recurrent_by_contrast,
  
  file.path(
    table_dir,
    "06_recurrent_DE_genes_by_contrast.csv"
  ),
  
  row.names = FALSE
)


## =========================================================
## 17. Genes recurrent in >=2 lymphoid populations
## =========================================================

recurrent_2plus <- recurrent_by_contrast |>
  filter(
    n_celltypes >= 2
  )


write.csv(
  
  recurrent_2plus,
  
  file.path(
    table_dir,
    "07_DE_genes_recurrent_in_2plus_celltypes.csv"
  ),
  
  row.names = FALSE
)


## =========================================================
## 18. Global recurrence
## =========================================================

global_recurrence <- sig_results |>
  distinct(
    gene,
    cell_type,
    contrast,
    direction
  ) |>
  group_by(
    gene
  ) |>
  summarise(
    
    n_celltype_contrast_tests =
      n(),
    
    n_celltypes =
      n_distinct(
        cell_type
      ),
    
    n_contrasts =
      n_distinct(
        contrast
      ),
    
    n_up =
      sum(
        direction == "Up"
      ),
    
    n_down =
      sum(
        direction == "Down"
      ),
    
    .groups = "drop"
  ) |>
  arrange(
    desc(
      n_celltype_contrast_tests
    ),
    desc(
      n_celltypes
    ),
    desc(
      n_contrasts
    ),
    gene
  )


write.csv(
  
  global_recurrence,
  
  file.path(
    table_dir,
    "08_global_DE_gene_recurrence.csv"
  ),
  
  row.names = FALSE
)


## =========================================================
## 19. Select genes for logFC heatmap
## =========================================================

heatmap_genes <- global_recurrence |>
  slice_head(
    n = max_heatmap_genes
  ) |>
  pull(
    gene
  )


write.csv(
  
  data.frame(
    gene = heatmap_genes
  ),
  
  file.path(
    table_dir,
    "09_genes_selected_for_logFC_heatmap.csv"
  ),
  
  row.names = FALSE
)


## =========================================================
## 20. Contrast-level summary
## =========================================================

contrast_summary <- tested_grid |>
  group_by(
    contrast
  ) |>
  summarise(
    
    n_celltypes_tested =
      n_distinct(
        cell_type
      ),
    
    .groups = "drop"
  ) |>
  left_join(
    
    sig_results |>
      distinct(
        contrast,
        cell_type
      ) |>
      count(
        contrast,
        name = "n_celltypes_with_DE"
      ),
    
    by = "contrast"
    
  ) |>
  left_join(
    
    sig_results |>
      count(
        contrast,
        name = "n_DE_calls"
      ),
    
    by = "contrast"
    
  ) |>
  mutate(
    
    n_celltypes_with_DE =
      replace_na(
        n_celltypes_with_DE,
        0L
      ),
    
    n_DE_calls =
      replace_na(
        n_DE_calls,
        0L
      )
  )


write.csv(
  
  contrast_summary,
  
  file.path(
    table_dir,
    "10_contrast_level_summary.csv"
  ),
  
  row.names = FALSE
)


## =========================================================
## 21. Cell-type-level summary
## =========================================================

celltype_summary <- tested_grid |>
  group_by(
    cell_type
  ) |>
  summarise(
    
    n_contrasts_tested =
      n_distinct(
        contrast
      ),
    
    .groups = "drop"
  ) |>
  left_join(
    
    sig_results |>
      distinct(
        cell_type,
        contrast
      ) |>
      count(
        cell_type,
        name = "n_contrasts_with_DE"
      ),
    
    by = "cell_type"
    
  ) |>
  left_join(
    
    sig_results |>
      count(
        cell_type,
        name = "n_DE_calls"
      ),
    
    by = "cell_type"
    
  ) |>
  mutate(
    
    n_contrasts_with_DE =
      replace_na(
        n_contrasts_with_DE,
        0L
      ),
    
    n_DE_calls =
      replace_na(
        n_DE_calls,
        0L
      )
  )


write.csv(
  
  celltype_summary,
  
  file.path(
    table_dir,
    "11_celltype_level_summary.csv"
  ),
  
  row.names = FALSE
)


## =========================================================
## 22. Factor orders
## =========================================================

de_counts_complete <- de_counts_complete |>
  mutate(
    
    cell_type =
      factor(
        cell_type,
        levels = rev(
          celltype_order
        )
      ),
    
    contrast =
      factor(
        contrast,
        levels = contrast_order
      )
  )


direction_complete <- direction_complete |>
  mutate(
    
    cell_type =
      factor(
        cell_type,
        levels = rev(
          celltype_order
        )
      ),
    
    contrast =
      factor(
        contrast,
        levels = contrast_order
      )
  )


## =========================================================
## 23. Total DE-count heatmap
## =========================================================

p_total <- ggplot(
  
  de_counts_complete,
  
  aes(
    x = contrast,
    y = cell_type,
    fill = n_DE
  )
  
) +
  
  geom_tile(
    colour = "white",
    linewidth = 0.5
  ) +
  
  geom_text(
    aes(
      label = n_DE
    ),
    size = 3.5
  ) +
  
  scale_fill_gradient(
    low = "white",
    high = "#B2182B",
    name = "DE genes"
  ) +
  
  labs(
    
    title =
      "Differential expression across lymphoid populations",
    
    subtitle =
      "FDR < 0.05 and |log2FC| >= 1",
    
    x = NULL,
    
    y = NULL
  ) +
  
  theme_minimal(
    base_size = 11
  ) +
  
  theme(
    
    panel.grid =
      element_blank(),
    
    axis.text.x =
      element_text(
        angle = 45,
        hjust = 1
      ),
    
    axis.text.y =
      element_text(
        size = 10
      ),
    
    plot.title =
      element_text(
        face = "bold"
      )
  )


ggsave(
  
  file.path(
    plot_dir,
    "01_total_DE_count_heatmap.pdf"
  ),
  
  p_total,
  
  width = 11,
  height = 5,
  
  useDingbats = FALSE
)


ggsave(
  
  file.path(
    plot_dir,
    "01_total_DE_count_heatmap.png"
  ),
  
  p_total,
  
  width = 11,
  height = 5,
  
  dpi = 400
)


## =========================================================
## 24. Upregulated-count heatmap
## =========================================================

up_data <- direction_complete |>
  filter(
    direction == "Up"
  )


p_up <- ggplot(
  
  up_data,
  
  aes(
    x = contrast,
    y = cell_type,
    fill = n_genes
  )
  
) +
  
  geom_tile(
    colour = "white",
    linewidth = 0.5
  ) +
  
  geom_text(
    aes(
      label = n_genes
    ),
    size = 3.5
  ) +
  
  scale_fill_gradient(
    low = "white",
    high = "#B2182B",
    name = "Up"
  ) +
  
  labs(
    
    title =
      "Upregulated genes across lymphoid populations",
    
    subtitle =
      "Higher expression in the numerator condition",
    
    x = NULL,
    
    y = NULL
  ) +
  
  theme_minimal(
    base_size = 11
  ) +
  
  theme(
    
    panel.grid =
      element_blank(),
    
    axis.text.x =
      element_text(
        angle = 45,
        hjust = 1
      ),
    
    plot.title =
      element_text(
        face = "bold"
      )
  )


ggsave(
  
  file.path(
    plot_dir,
    "02_upregulated_DE_count_heatmap.pdf"
  ),
  
  p_up,
  
  width = 11,
  height = 5,
  
  useDingbats = FALSE
)


## =========================================================
## 25. Downregulated-count heatmap
## =========================================================

down_data <- direction_complete |>
  filter(
    direction == "Down"
  )


p_down <- ggplot(
  
  down_data,
  
  aes(
    x = contrast,
    y = cell_type,
    fill = n_genes
  )
  
) +
  
  geom_tile(
    colour = "white",
    linewidth = 0.5
  ) +
  
  geom_text(
    aes(
      label = n_genes
    ),
    size = 3.5
  ) +
  
  scale_fill_gradient(
    low = "white",
    high = "#2166AC",
    name = "Down"
  ) +
  
  labs(
    
    title =
      "Downregulated genes across lymphoid populations",
    
    subtitle =
      "Lower expression in the numerator condition",
    
    x = NULL,
    
    y = NULL
  ) +
  
  theme_minimal(
    base_size = 11
  ) +
  
  theme(
    
    panel.grid =
      element_blank(),
    
    axis.text.x =
      element_text(
        angle = 45,
        hjust = 1
      ),
    
    plot.title =
      element_text(
        face = "bold"
      )
  )


ggsave(
  
  file.path(
    plot_dir,
    "03_downregulated_DE_count_heatmap.pdf"
  ),
  
  p_down,
  
  width = 11,
  height = 5,
  
  useDingbats = FALSE
)


## =========================================================
## 26. Directional DE-count plot
##
## Up = positive
## Down = negative
## =========================================================

direction_plot <- direction_complete |>
  mutate(
    
    signed_count =
      ifelse(
        direction == "Down",
        -n_genes,
        n_genes
      )
  )


p_direction <- ggplot(
  
  direction_plot,
  
  aes(
    x = contrast,
    y = cell_type,
    fill = signed_count
  )
  
) +
  
  geom_tile(
    colour = "white",
    linewidth = 0.4
  ) +
  
  geom_text(
    
    aes(
      label =
        ifelse(
          direction == "Up",
          paste0("+", n_genes),
          paste0("-", n_genes)
        )
    ),
    
    size = 3
  ) +
  
  scale_fill_gradient2(
    
    low = "#2166AC",
    
    mid = "white",
    
    high = "#B2182B",
    
    midpoint = 0,
    
    name =
      "Directional\nDE count"
  ) +
  
  facet_grid(
    direction ~ .
  ) +
  
  labs(
    
    title =
      "Directional differential expression",
    
    subtitle =
      "Red = higher in numerator; blue = lower in numerator",
    
    x = NULL,
    
    y = NULL
  ) +
  
  theme_minimal(
    base_size = 11
  ) +
  
  theme(
    
    panel.grid =
      element_blank(),
    
    axis.text.x =
      element_text(
        angle = 45,
        hjust = 1
      ),
    
    plot.title =
      element_text(
        face = "bold"
      )
  )


ggsave(
  
  file.path(
    plot_dir,
    "04_directional_DE_count_heatmap.pdf"
  ),
  
  p_direction,
  
  width = 11,
  height = 8,
  
  useDingbats = FALSE
)


## =========================================================
## 27. Recurrent-gene logFC heatmap
## =========================================================

if (length(heatmap_genes) > 0L) {
  
  heatmap_data <- all_results |>
    filter(
      gene %in%
        heatmap_genes
    ) |>
    mutate(
      
      comparison =
        paste(
          cell_type,
          contrast,
          sep = " | "
        )
    )
  
  
  comparison_order <- expand.grid(
    
    cell_type =
      celltype_order,
    
    contrast =
      contrast_order,
    
    stringsAsFactors = FALSE
    
  ) |>
    mutate(
      
      comparison =
        paste(
          cell_type,
          contrast,
          sep = " | "
        )
    ) |>
    pull(
      comparison
    )
  
  
  heatmap_data$comparison <-
    factor(
      heatmap_data$comparison,
      levels = comparison_order
    )
  
  
  gene_order <- rev(
    heatmap_genes
  )
  
  
  heatmap_data$gene <-
    factor(
      heatmap_data$gene,
      levels = gene_order
    )
  
  
  p_logfc <- ggplot(
    
    heatmap_data,
    
    aes(
      x = comparison,
      y = gene,
      fill = logFC
    )
    
  ) +
    
    geom_tile(
      colour = "white",
      linewidth = 0.15
    ) +
    
    scale_fill_gradient2(
      
      low = "#2166AC",
      
      mid = "white",
      
      high = "#B2182B",
      
      midpoint = 0,
      
      name = "log2FC"
    ) +
    
    labs(
      
      title =
        "Recurrent lymphoid differential-expression signatures",
      
      subtitle =
        "Top recurrent DE genes across population × contrast tests",
      
      x = NULL,
      
      y = NULL
    ) +
    
    theme_minimal(
      base_size = 9
    ) +
    
    theme(
      
      panel.grid =
        element_blank(),
      
      axis.text.x =
        element_text(
          angle = 90,
          hjust = 1,
          vjust = 0.5,
          size = 6
        ),
      
      axis.text.y =
        element_text(
          face = "italic",
          size = 8
        ),
      
      plot.title =
        element_text(
          face = "bold"
        )
    )
  
  
  ggsave(
    
    file.path(
      plot_dir,
      "05_top_recurrent_gene_logFC_heatmap.pdf"
    ),
    
    p_logfc,
    
    width = 18,
    height = 12,
    
    useDingbats = FALSE
  )
  
  
  ggsave(
    
    file.path(
      plot_dir,
      "05_top_recurrent_gene_logFC_heatmap.png"
    ),
    
    p_logfc,
    
    width = 18,
    height = 12,
    
    dpi = 400
  )
}


## =========================================================
## 28. DE burden by contrast
## =========================================================

contrast_summary$contrast <-
  factor(
    contrast_summary$contrast,
    levels = contrast_order
  )


p_contrast <- ggplot(
  
  contrast_summary,
  
  aes(
    x = contrast,
    y = n_DE_calls
  )
  
) +
  
  geom_col(
    width = 0.7
  ) +
  
  geom_text(
    
    aes(
      label = n_DE_calls
    ),
    
    vjust = -0.3,
    
    size = 3.5
  ) +
  
  labs(
    
    title =
      "Differential-expression burden by contrast",
    
    subtitle =
      "Total significant DE calls across lymphoid populations",
    
    x = NULL,
    
    y =
      "Significant DE calls"
  ) +
  
  theme_classic(
    base_size = 11
  ) +
  
  theme(
    
    axis.text.x =
      element_text(
        angle = 45,
        hjust = 1
      ),
    
    plot.title =
      element_text(
        face = "bold"
      )
  )


ggsave(
  
  file.path(
    plot_dir,
    "06_DE_genes_by_contrast.pdf"
  ),
  
  p_contrast,
  
  width = 10,
  height = 6,
  
  useDingbats = FALSE
)


## =========================================================
## 29. DE burden by lymphoid population
## =========================================================

celltype_summary$cell_type <-
  factor(
    celltype_summary$cell_type,
    levels = celltype_order
  )


p_celltype <- ggplot(
  
  celltype_summary,
  
  aes(
    x = cell_type,
    y = n_DE_calls
  )
  
) +
  
  geom_col(
    width = 0.7
  ) +
  
  geom_text(
    
    aes(
      label = n_DE_calls
    ),
    
    vjust = -0.3,
    
    size = 3.5
  ) +
  
  labs(
    
    title =
      "Differential-expression burden by lymphoid population",
    
    subtitle =
      "Total significant DE calls across six contrasts",
    
    x = NULL,
    
    y =
      "Significant DE calls"
  ) +
  
  theme_classic(
    base_size = 11
  ) +
  
  theme(
    
    axis.text.x =
      element_text(
        angle = 45,
        hjust = 1
      ),
    
    plot.title =
      element_text(
        face = "bold"
      )
  )


ggsave(
  
  file.path(
    plot_dir,
    "07_DE_genes_by_celltype.pdf"
  ),
  
  p_celltype,
  
  width = 8,
  height = 6,
  
  useDingbats = FALSE
)


## =========================================================
## 30. Volcano plots
## =========================================================

cat(
  "\nGenerating volcano plots...\n"
)


for (i in seq_len(nrow(expected_grid))) {
  
  current_celltype <-
    expected_grid$cell_type[i]
  
  current_celltype_dir <-
    expected_grid$celltype_dir[i]
  
  current_contrast <-
    expected_grid$contrast[i]
  
  
  d <- all_results |>
    filter(
      cell_type == current_celltype,
      contrast == current_contrast
    )
  
  
  label_data <- d |>
    filter(
      DE_significant
    ) |>
    arrange(
      FDR,
      desc(abs(logFC))
    ) |>
    slice_head(
      n = 10
    )
  
  
  p_volcano <- ggplot(
    
    d,
    
    aes(
      x = logFC,
      y = neg_log10_FDR
    )
    
  ) +
    
    geom_point(
      
      aes(
        colour = direction
      ),
      
      alpha = 0.65,
      
      size = 1.3
    ) +
    
    geom_vline(
      
      xintercept = c(
        -logfc_threshold,
        logfc_threshold
      ),
      
      linetype = "dashed",
      
      linewidth = 0.4
    ) +
    
    geom_hline(
      
      yintercept =
        -log10(
          fdr_threshold
        ),
      
      linetype = "dashed",
      
      linewidth = 0.4
    ) +
    
    geom_text(
      
      data = label_data,
      
      aes(
        label = gene
      ),
      
      size = 2.5,
      
      check_overlap = TRUE,
      
      vjust = -0.6,
      
      show.legend = FALSE
    ) +
    
    scale_colour_manual(
      
      values = c(
        
        "Down" =
          "#2166AC",
        
        "Not significant" =
          "grey70",
        
        "Up" =
          "#B2182B"
      ),
      
      drop = FALSE
    ) +
    
    labs(
      
      title =
        current_celltype,
      
      subtitle =
        current_contrast,
      
      x =
        "log2 fold change",
      
      y =
        "-log10(FDR)",
      
      colour =
        NULL
    ) +
    
    theme_classic(
      base_size = 10
    ) +
    
    theme(
      
      plot.title =
        element_text(
          face = "bold"
        ),
      
      legend.position =
        "top"
    )
  
  
  volcano_file <- paste0(
    
    current_celltype_dir,
    
    "__",
    
    current_contrast,
    
    "__volcano.pdf"
  )
  
  
  ggsave(
    
    file.path(
      volcano_dir,
      volcano_file
    ),
    
    p_volcano,
    
    width = 7,
    height = 6,
    
    useDingbats = FALSE
  )
}


## =========================================================
## 31. Analysis notes
## =========================================================

notes <- c(
  
  "NHP lymphoid pseudobulk differential-expression summary.",
  
  "",
  
  paste0(
    "Input: ",
    input_dir
  ),
  
  "",
  
  paste0(
    "Four lymphoid populations were analysed: ",
    paste(
      celltype_order,
      collapse = "; "
    ),
    "."
  ),
  
  "",
  
  paste0(
    "Six experimental contrasts were analysed for each ",
    "population, giving 24 population-by-contrast tests."
  ),
  
  "",
  
  paste0(
    "Statistical significance: FDR < ",
    fdr_threshold,
    "."
  ),
  
  paste0(
    "Reporting threshold: FDR < ",
    fdr_threshold,
    " and |log2FC| >= ",
    logfc_threshold,
    "."
  ),
  
  "",
  
  paste0(
    "Positive logFC indicates higher expression in the ",
    "numerator condition named first in the contrast."
  ),
  
  "",
  
  paste0(
    "The |log2FC| >= 1 cutoff is a reporting/effect-size ",
    "filter and is not a formal minimum-effect hypothesis test."
  ),
  
  "",
  
  paste0(
    "This script does not rerun edgeR. It summarizes ",
    "previously generated pseudobulk edgeR results."
  ),
  
  "",
  
  paste0(
    "Biological replication is at the animal/sample level, ",
    "not at the individual-cell level."
  )
)


writeLines(
  
  notes,
  
  file.path(
    table_dir,
    "12_analysis_notes.txt"
  )
)


## =========================================================
## 32. Session information
## =========================================================

sink(
  
  file.path(
    table_dir,
    "13_sessionInfo.txt"
  )
)


print(
  sessionInfo()
)


sink()


## =========================================================
## 33. Final report
## =========================================================

cat(
  "\n====================================================\n"
)

cat(
  "LYMPHOID DE SUMMARY VISUALIZATION COMPLETE\n"
)

cat(
  "====================================================\n"
)


cat(
  "\nDE files analysed: ",
  nrow(expected_grid),
  "\n",
  sep = ""
)


cat(
  "Lymphoid populations: ",
  length(celltype_order),
  "\n",
  sep = ""
)


cat(
  "Contrasts: ",
  length(contrast_order),
  "\n",
  sep = ""
)


cat(
  "Combined gene-level rows: ",
  nrow(all_results),
  "\n",
  sep = ""
)


cat(
  "FDR < 0.05 and |log2FC| >= 1 calls: ",
  nrow(sig_results),
  "\n",
  sep = ""
)


cat(
  "Upregulated: ",
  sum(
    sig_results$direction == "Up"
  ),
  "\n",
  sep = ""
)


cat(
  "Downregulated: ",
  sum(
    sig_results$direction == "Down"
  ),
  "\n",
  sep = ""
)


cat(
  "\nOutput directory:\n  ",
  output_dir,
  "\n",
  sep = ""
)


cat(
  "\nFinished: ",
  as.character(
    Sys.time()
  ),
  "\n",
  sep = ""
)


cat(
  "====================================================\n"
)