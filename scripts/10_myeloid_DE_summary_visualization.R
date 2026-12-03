############################################################
## 10_myeloid_DE_summary_visualization.R
##
## NHP BAL scRNA-seq
## Summary and visualisation of myeloid pseudobulk edgeR DE
##
## This script DOES NOT rerun differential expression.
##
## It reads the Stage 9 edgeR results and generates:
##
##  1. Combined all-gene DE table
##  2. Ranked significant-gene tables
##  3. Cluster x contrast DE-count heatmaps
##  4. Directional Up / Down heatmaps
##  5. Volcano plots
##  6. Recurrent DE-gene summaries
##  7. Gene-level heatmap of strongest DE signals
##
## Significance flag used for visual summaries:
##      FDR < 0.05 AND |log2FC| >= 1
##
## IMPORTANT:
## All edgeR results remain available irrespective of this
## reporting threshold.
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
  "Stage 10 myeloid DE summary started: ",
  Sys.time()
)

message(
  "Working directory: ",
  getwd()
)


## =========================================================
## 2. Parameters
## =========================================================

fdr_threshold <- 0.05
logfc_threshold <- 1

top_genes_per_test <- 10
max_genes_gene_heatmap <- 50


cluster_levels <- c(
  "0", "1", "2", "3",
  "4", "5", "6", "7",
  "8", "9", "10", "11",
  "12", "13", "14", "15",
  "19"
)


contrast_levels <- c(
  "BCG_postVac_vs_Naive",
  "DeltaSigH_postVac_vs_Naive",
  "DeltaSigH_postVac_vs_BCG_postVac",
  "BCG_postInf_vs_Unvaccinated_postInf",
  "DeltaSigH_postInf_vs_Unvaccinated_postInf",
  "DeltaSigH_postInf_vs_BCG_postInf"
)


contrast_labels <- c(
  
  "BCG_postVac_vs_Naive" =
    "BCG post-vac vs Naive",
  
  "DeltaSigH_postVac_vs_Naive" =
    "DeltaSigH post-vac vs Naive",
  
  "DeltaSigH_postVac_vs_BCG_postVac" =
    "DeltaSigH post-vac vs BCG post-vac",
  
  "BCG_postInf_vs_Unvaccinated_postInf" =
    "BCG post-inf vs Unvaccinated",
  
  "DeltaSigH_postInf_vs_Unvaccinated_postInf" =
    "DeltaSigH post-inf vs Unvaccinated",
  
  "DeltaSigH_postInf_vs_BCG_postInf" =
    "DeltaSigH post-inf vs BCG post-inf"
)


## =========================================================
## 3. Input directories/files
## =========================================================

edgeR_dir <- file.path(
  "output",
  "myeloid_edgeR"
)


results_dir <- file.path(
  edgeR_dir,
  "results"
)


manifest_file <- file.path(
  edgeR_dir,
  "03_analysis_manifest.csv"
)


summary_file <- file.path(
  edgeR_dir,
  "06_DE_summary.csv"
)


complete_summary_file <- file.path(
  edgeR_dir,
  "08_complete_analysis_summary.csv"
)


required_files <- c(
  manifest_file,
  summary_file,
  complete_summary_file
)


missing_required <- required_files[
  !file.exists(required_files)
]


if (
  length(missing_required) > 0L
) {
  
  stop(
    "Missing Stage 9 files:\n",
    paste(
      missing_required,
      collapse = "\n"
    )
  )
}


if (
  !dir.exists(results_dir)
) {
  
  stop(
    "Stage 9 results directory not found: ",
    results_dir
  )
}


## =========================================================
## 4. Output directories
## =========================================================

output_dir <- file.path(
  "output",
  "myeloid_DE_summary"
)


table_dir <- file.path(
  output_dir,
  "tables"
)


plot_dir <- file.path(
  output_dir,
  "plots"
)


volcano_dir <- file.path(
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
## 5. Read Stage 9 summaries
## =========================================================

manifest <- read.csv(
  manifest_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


de_summary <- read.csv(
  summary_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


complete_summary <- read.csv(
  complete_summary_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


manifest$cluster <- as.character(
  manifest$cluster
)


de_summary$cluster <- as.character(
  de_summary$cluster
)


complete_summary$cluster <- as.character(
  complete_summary$cluster
)


message(
  "\nPlanned cluster x contrast tests: ",
  nrow(manifest)
)


message(
  "Successfully analysed tests: ",
  sum(
    manifest$status == "ANALYSED"
  )
)


## =========================================================
## 6. Locate all complete edgeR result tables
## =========================================================

all_result_files <- list.files(
  results_dir,
  pattern = "__edgeR_all_genes\\.csv$",
  full.names = TRUE
)


if (
  length(all_result_files) == 0L
) {
  
  stop(
    "No __edgeR_all_genes.csv files found in: ",
    results_dir
  )
}


message(
  "Complete edgeR result files found: ",
  length(all_result_files)
)


## =========================================================
## 7. Read and combine all edgeR result tables
## =========================================================

message(
  "\n===== Combining Stage 9 DE results ====="
)


all_de_list <- lapply(
  
  all_result_files,
  
  function(f) {
    
    x <- read.csv(
      f,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    
    
    required_cols <- c(
      "gene",
      "cluster",
      "phase",
      "contrast",
      "logFC",
      "logCPM",
      "PValue",
      "FDR"
    )
    
    
    missing_cols <- setdiff(
      required_cols,
      colnames(x)
    )
    
    
    if (
      length(missing_cols) > 0L
    ) {
      
      stop(
        "Missing columns in ",
        f,
        ": ",
        paste(
          missing_cols,
          collapse = ", "
        )
      )
    }
    
    
    x$source_file <- basename(f)
    
    x
  }
)


all_de <- bind_rows(
  all_de_list
)


all_de$cluster <- as.character(
  all_de$cluster
)


message(
  "Combined gene-level rows: ",
  nrow(all_de)
)


## =========================================================
## 8. Recalculate reporting flags consistently
## =========================================================

all_de <- all_de |>
  mutate(
    
    significant_FDR =
      !is.na(FDR) &
      FDR < fdr_threshold,
    
    significant_FDR_logFC =
      !is.na(FDR) &
      FDR < fdr_threshold &
      abs(logFC) >= logfc_threshold,
    
    direction = case_when(
      
      significant_FDR_logFC &
        logFC >= logfc_threshold ~
        "Up",
      
      significant_FDR_logFC &
        logFC <= -logfc_threshold ~
        "Down",
      
      TRUE ~
        "Not_significant"
    ),
    
    abs_logFC =
      abs(logFC),
    
    minus_log10_FDR =
      -log10(
        pmax(
          FDR,
          .Machine$double.xmin
        )
      )
  )


## =========================================================
## 9. Save master combined result
## =========================================================

write.csv(
  all_de,
  file.path(
    table_dir,
    "01_all_edgeR_results_combined.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 10. Significant genes
## =========================================================

sig_de <- all_de |>
  filter(
    significant_FDR_logFC
  ) |>
  arrange(
    contrast,
    cluster,
    FDR,
    desc(abs_logFC)
  )


write.csv(
  sig_de,
  file.path(
    table_dir,
    "02_all_significant_DE_genes_FDR05_logFC1.csv"
  ),
  row.names = FALSE
)


message(
  "Significant DE rows (FDR<0.05 & |logFC|>=1): ",
  nrow(sig_de)
)


## =========================================================
## 11. Ranked top genes per cluster x contrast
##
## Rank significant genes first by FDR, then effect size.
## =========================================================

top_sig_genes <- sig_de |>
  group_by(
    cluster,
    contrast
  ) |>
  arrange(
    FDR,
    desc(abs_logFC),
    .by_group = TRUE
  ) |>
  slice_head(
    n = top_genes_per_test
  ) |>
  ungroup()


write.csv(
  top_sig_genes,
  file.path(
    table_dir,
    "03_top10_significant_genes_per_cluster_contrast.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 12. DE-count summary reconstructed directly from
## gene-level results
## =========================================================

de_counts <- all_de |>
  group_by(
    cluster,
    phase,
    contrast
  ) |>
  summarise(
    
    genes_tested =
      n(),
    
    total_DE =
      sum(
        significant_FDR_logFC,
        na.rm = TRUE
      ),
    
    up =
      sum(
        direction == "Up",
        na.rm = TRUE
      ),
    
    down =
      sum(
        direction == "Down",
        na.rm = TRUE
      ),
    
    .groups = "drop"
  )


## Add unsupported analyses from manifest.

de_counts_complete <- manifest |>
  select(
    cluster,
    phase,
    contrast,
    n_numerator,
    n_denominator,
    status
  ) |>
  left_join(
    de_counts,
    by = c(
      "cluster",
      "phase",
      "contrast"
    )
  ) |>
  mutate(
    
    genes_tested =
      ifelse(
        status == "ANALYSED",
        genes_tested,
        NA
      ),
    
    total_DE =
      ifelse(
        status == "ANALYSED",
        total_DE,
        NA
      ),
    
    up =
      ifelse(
        status == "ANALYSED",
        up,
        NA
      ),
    
    down =
      ifelse(
        status == "ANALYSED",
        down,
        NA
      )
  )


write.csv(
  de_counts_complete,
  file.path(
    table_dir,
    "04_cluster_contrast_DE_counts.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 13. Heatmap helper
## =========================================================

prepare_heatmap_data <- function(
    data,
    value_column
) {
  
  data |>
    mutate(
      
      cluster = factor(
        cluster,
        levels =
          rev(cluster_levels)
      ),
      
      contrast = factor(
        contrast,
        levels =
          contrast_levels
      ),
      
      contrast_label =
        factor(
          contrast_labels[
            as.character(
              contrast
            )
          ],
          levels =
            contrast_labels[
              contrast_levels
            ]
        ),
      
      plot_value =
        .data[[value_column]],
      
      plot_label =
        ifelse(
          is.na(plot_value),
          "NA",
          as.character(plot_value)
        )
    )
}


## =========================================================
## 14. Total DE-count heatmap
## =========================================================

total_heatmap_data <- prepare_heatmap_data(
  de_counts_complete,
  "total_DE"
)


p_total <- ggplot(
  total_heatmap_data,
  aes(
    x = contrast_label,
    y = cluster,
    fill = plot_value
  )
) +
  
  geom_tile(
    colour = "white",
    linewidth = 0.5
  ) +
  
  geom_text(
    aes(
      label = plot_label
    ),
    size = 3
  ) +
  
  scale_fill_gradient(
    low = "white",
    high = "#B2182B",
    na.value = "grey85",
    name = "DE genes"
  ) +
  
  labs(
    title =
      "Differential expression across myeloid clusters",
    subtitle =
      "FDR < 0.05 and |log2FC| >= 1",
    x = NULL,
    y = "Myeloid cluster",
    caption =
      "Grey = contrast not analysed because of insufficient biological replication"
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
        hjust = 1,
        vjust = 1
      ),
    
    plot.title =
      element_text(
        face = "bold"
      )
  )


ggsave(
  file.path(
    plot_dir,
    "01_cluster_contrast_total_DE_heatmap.pdf"
  ),
  p_total,
  width = 11,
  height = 7.5
)


## =========================================================
## 15. Upregulated DE heatmap
## =========================================================

up_heatmap_data <- prepare_heatmap_data(
  de_counts_complete,
  "up"
)


p_up <- ggplot(
  up_heatmap_data,
  aes(
    x = contrast_label,
    y = cluster,
    fill = plot_value
  )
) +
  
  geom_tile(
    colour = "white",
    linewidth = 0.5
  ) +
  
  geom_text(
    aes(
      label = plot_label
    ),
    size = 3
  ) +
  
  scale_fill_gradient(
    low = "white",
    high = "#B2182B",
    na.value = "grey85",
    name = "Up"
  ) +
  
  labs(
    title =
      "Upregulated genes across myeloid clusters",
    subtitle =
      "FDR < 0.05 and log2FC >= 1",
    x = NULL,
    y = "Myeloid cluster",
    caption =
      "Positive logFC denotes higher expression in the numerator condition"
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
    "02_cluster_contrast_UP_heatmap.pdf"
  ),
  p_up,
  width = 11,
  height = 7.5
)


## =========================================================
## 16. Downregulated DE heatmap
## =========================================================

down_heatmap_data <- prepare_heatmap_data(
  de_counts_complete,
  "down"
)


p_down <- ggplot(
  down_heatmap_data,
  aes(
    x = contrast_label,
    y = cluster,
    fill = plot_value
  )
) +
  
  geom_tile(
    colour = "white",
    linewidth = 0.5
  ) +
  
  geom_text(
    aes(
      label = plot_label
    ),
    size = 3
  ) +
  
  scale_fill_gradient(
    low = "white",
    high = "#2166AC",
    na.value = "grey85",
    name = "Down"
  ) +
  
  labs(
    title =
      "Downregulated genes across myeloid clusters",
    subtitle =
      "FDR < 0.05 and log2FC <= -1",
    x = NULL,
    y = "Myeloid cluster",
    caption =
      "Negative logFC denotes lower expression in the numerator condition"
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
    "03_cluster_contrast_DOWN_heatmap.pdf"
  ),
  p_down,
  width = 11,
  height = 7.5
)


## =========================================================
## 17. Directional signed DE-count heatmap
##
## Signed score:
##       number UP - number DOWN
##
## This is NOT a statistical test.
## It is only a compact directional summary.
## =========================================================

directional_counts <- de_counts_complete |>
  mutate(
    
    directional_score =
      ifelse(
        status == "ANALYSED",
        up - down,
        NA
      )
  )


write.csv(
  directional_counts,
  file.path(
    table_dir,
    "05_directional_DE_counts.csv"
  ),
  row.names = FALSE
)


directional_heatmap_data <- directional_counts |>
  mutate(
    
    cluster = factor(
      cluster,
      levels =
        rev(cluster_levels)
    ),
    
    contrast_label =
      factor(
        contrast_labels[
          contrast
        ],
        levels =
          contrast_labels[
            contrast_levels
          ]
      ),
    
    plot_label =
      ifelse(
        is.na(directional_score),
        "NA",
        as.character(
          directional_score
        )
      )
  )


max_directional <- max(
  abs(
    directional_heatmap_data$directional_score
  ),
  na.rm = TRUE
)


if (
  !is.finite(max_directional) ||
  max_directional == 0
) {
  max_directional <- 1
}


p_directional <- ggplot(
  directional_heatmap_data,
  aes(
    x = contrast_label,
    y = cluster,
    fill = directional_score
  )
) +
  
  geom_tile(
    colour = "white",
    linewidth = 0.5
  ) +
  
  geom_text(
    aes(
      label = plot_label
    ),
    size = 3
  ) +
  
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(
      -max_directional,
      max_directional
    ),
    na.value = "grey85",
    name = "Up - Down"
  ) +
  
  labs(
    title =
      "Directional transcriptional response",
    subtitle =
      "Signed DE count = number upregulated - number downregulated",
    x = NULL,
    y = "Myeloid cluster"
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
    "04_directional_DE_heatmap.pdf"
  ),
  p_directional,
  width = 11,
  height = 7.5
)


## =========================================================
## 18. Volcano plots
##
## Produce one plot for every analysed cluster x contrast.
## =========================================================

message(
  "\n===== Generating volcano plots ====="
)


analysed_tests <- manifest |>
  filter(
    status == "ANALYSED"
  ) |>
  select(
    cluster,
    contrast
  ) |>
  distinct()


for (
  i in seq_len(
    nrow(analysed_tests)
  )
) {
  
  cluster_i <-
    as.character(
      analysed_tests$cluster[i]
    )
  
  
  contrast_i <-
    analysed_tests$contrast[i]
  
  
  volcano_data <- all_de |>
    filter(
      cluster == cluster_i,
      contrast == contrast_i
    )
  
  
  if (
    nrow(volcano_data) == 0L
  ) {
    next
  }
  
  
  volcano_data <- volcano_data |>
    mutate(
      
      volcano_group = case_when(
        
        FDR < fdr_threshold &
          logFC >= logfc_threshold ~
          "Up",
        
        FDR < fdr_threshold &
          logFC <= -logfc_threshold ~
          "Down",
        
        TRUE ~
          "Not significant"
      )
    )
  
  
  ## Label at most the strongest 10 significant genes.
  
  label_genes <- volcano_data |>
    filter(
      volcano_group !=
        "Not significant"
    ) |>
    arrange(
      FDR,
      desc(abs(logFC))
    ) |>
    slice_head(
      n = 10
    )
  
  
  p_volcano <- ggplot(
    volcano_data,
    aes(
      x = logFC,
      y = minus_log10_FDR,
      colour = volcano_group
    )
  ) +
    
    geom_point(
      alpha = 0.65,
      size = 1.5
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
      data = label_genes,
      aes(
        label = gene
      ),
      size = 2.7,
      check_overlap = TRUE,
      show.legend = FALSE,
      vjust = -0.5
    ) +
    
    scale_colour_manual(
      values = c(
        "Down" = "#2166AC",
        "Not significant" = "grey70",
        "Up" = "#B2182B"
      ),
      breaks = c(
        "Up",
        "Down",
        "Not significant"
      )
    ) +
    
    labs(
      title =
        paste0(
          "Cluster ",
          cluster_i
        ),
      subtitle =
        contrast_labels[
          contrast_i
        ],
      x =
        "log2 fold change",
      y =
        expression(
          -log[10](FDR)
        ),
      colour = NULL
    ) +
    
    theme_classic(
      base_size = 11
    ) +
    
    theme(
      plot.title =
        element_text(
          face = "bold"
        ),
      legend.position =
        "bottom"
    )
  
  
  volcano_filename <- paste0(
    "cluster_",
    cluster_i,
    "__",
    contrast_i,
    "__volcano.pdf"
  )
  
  
  ggsave(
    file.path(
      volcano_dir,
      volcano_filename
    ),
    p_volcano,
    width = 7,
    height = 6
  )
}


## =========================================================
## 19. Recurrent significant genes across clusters
##
## Here recurrence means the same gene is significant in
## multiple independently analysed myeloid clusters within
## a given contrast.
## =========================================================

recurrent_by_contrast <- sig_de |>
  group_by(
    contrast,
    gene
  ) |>
  summarise(
    
    n_clusters =
      n_distinct(
        cluster
      ),
    
    clusters =
      paste(
        sort(
          unique(
            cluster
          )
        ),
        collapse = ";"
      ),
    
    n_up =
      sum(
        direction == "Up"
      ),
    
    n_down =
      sum(
        direction == "Down"
      ),
    
    min_FDR =
      min(
        FDR,
        na.rm = TRUE
      ),
    
    max_abs_logFC =
      max(
        abs(logFC),
        na.rm = TRUE
      ),
    
    .groups = "drop"
  ) |>
  arrange(
    contrast,
    desc(n_clusters),
    min_FDR
  )


write.csv(
  recurrent_by_contrast,
  file.path(
    table_dir,
    "06_recurrent_DE_genes_by_contrast.csv"
  ),
  row.names = FALSE
)


## Specifically save genes significant in >=2 clusters.

recurrent_multi_cluster <- recurrent_by_contrast |>
  filter(
    n_clusters >= 2
  )


write.csv(
  recurrent_multi_cluster,
  file.path(
    table_dir,
    "07_DE_genes_recurrent_in_2plus_clusters.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 20. Global recurrence across ALL tests
## =========================================================

global_recurrence <- sig_de |>
  group_by(
    gene
  ) |>
  summarise(
    
    n_significant_tests =
      n(),
    
    n_clusters =
      n_distinct(
        cluster
      ),
    
    n_contrasts =
      n_distinct(
        contrast
      ),
    
    clusters =
      paste(
        sort(
          unique(
            cluster
          )
        ),
        collapse = ";"
      ),
    
    contrasts =
      paste(
        sort(
          unique(
            contrast
          )
        ),
        collapse = ";"
      ),
    
    n_up =
      sum(
        direction == "Up"
      ),
    
    n_down =
      sum(
        direction == "Down"
      ),
    
    min_FDR =
      min(
        FDR,
        na.rm = TRUE
      ),
    
    max_abs_logFC =
      max(
        abs(logFC),
        na.rm = TRUE
      ),
    
    .groups = "drop"
  ) |>
  arrange(
    desc(n_significant_tests),
    desc(n_clusters),
    min_FDR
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
## 21. Select genes for focused gene-level heatmap
##
## Priority:
## 1. genes significant in many tests
## 2. genes significant across many clusters
## 3. strongest FDR
##
## Maximum = 50 genes.
## =========================================================

heatmap_genes <- global_recurrence |>
  slice_head(
    n =
      max_genes_gene_heatmap
  ) |>
  pull(
    gene
  )


## If fewer than 50 recurrent genes exist, supplement using
## strongest individual DE calls.

if (
  length(heatmap_genes) <
  max_genes_gene_heatmap
) {
  
  supplemental_genes <- sig_de |>
    arrange(
      FDR,
      desc(abs_logFC)
    ) |>
    pull(
      gene
    ) |>
    unique()
  
  
  heatmap_genes <- unique(
    c(
      heatmap_genes,
      supplemental_genes
    )
  )
  
  
  heatmap_genes <- head(
    heatmap_genes,
    max_genes_gene_heatmap
  )
}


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
## 22. Build gene-level logFC heatmap
##
## Columns = cluster x contrast tests
## Rows    = selected genes
##
## Only significant values are displayed.
## Non-significant gene/test combinations are set to NA.
## =========================================================

if (
  length(heatmap_genes) > 0L
) {
  
  gene_heatmap_data <- all_de |>
    filter(
      gene %in%
        heatmap_genes
    ) |>
    mutate(
      
      test =
        paste0(
          "C",
          cluster,
          " | ",
          contrast_labels[
            contrast
          ]
        ),
      
      significant_logFC =
        ifelse(
          significant_FDR_logFC,
          logFC,
          NA_real_
        ),
      
      gene =
        factor(
          gene,
          levels =
            rev(
              heatmap_genes
            )
        )
    )
  
  
  max_logfc <- max(
    abs(
      gene_heatmap_data$significant_logFC
    ),
    na.rm = TRUE
  )
  
  
  if (
    !is.finite(max_logfc) ||
    max_logfc == 0
  ) {
    max_logfc <- 1
  }
  
  
  p_gene_heatmap <- ggplot(
    gene_heatmap_data,
    aes(
      x = test,
      y = gene,
      fill = significant_logFC
    )
  ) +
    
    geom_tile(
      colour = "grey90",
      linewidth = 0.2
    ) +
    
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      limits = c(
        -max_logfc,
        max_logfc
      ),
      na.value = "white",
      name =
        expression(
          log[2] * FC
        )
    ) +
    
    labs(
      title =
        "Strongest recurrent myeloid transcriptional responses",
      subtitle =
        "Only genes meeting FDR < 0.05 and |log2FC| >= 1 are coloured",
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
          size = 7
        ),
      
      axis.text.y =
        element_text(
          size = 7
        ),
      
      plot.title =
        element_text(
          face = "bold"
        )
    )
  
  
  ggsave(
    file.path(
      plot_dir,
      "05_top_DE_gene_logFC_heatmap.pdf"
    ),
    p_gene_heatmap,
    width = 22,
    height = 12,
    limitsize = FALSE
  )
}


## =========================================================
## 23. Contrast-level summary
## =========================================================

contrast_summary <- de_counts_complete |>
  group_by(
    contrast
  ) |>
  summarise(
    
    cluster_tests_planned =
      n(),
    
    cluster_tests_analysed =
      sum(
        status == "ANALYSED"
      ),
    
    clusters_with_DE =
      sum(
        total_DE > 0,
        na.rm = TRUE
      ),
    
    total_DE_calls =
      sum(
        total_DE,
        na.rm = TRUE
      ),
    
    total_up_calls =
      sum(
        up,
        na.rm = TRUE
      ),
    
    total_down_calls =
      sum(
        down,
        na.rm = TRUE
      ),
    
    .groups = "drop"
  ) |>
  mutate(
    
    contrast_label =
      contrast_labels[
        contrast
      ]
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
## 24. Cluster-level summary
## =========================================================

cluster_summary <- de_counts_complete |>
  group_by(
    cluster
  ) |>
  summarise(
    
    contrasts_planned =
      n(),
    
    contrasts_analysed =
      sum(
        status == "ANALYSED"
      ),
    
    contrasts_with_DE =
      sum(
        total_DE > 0,
        na.rm = TRUE
      ),
    
    total_DE_calls =
      sum(
        total_DE,
        na.rm = TRUE
      ),
    
    total_up_calls =
      sum(
        up,
        na.rm = TRUE
      ),
    
    total_down_calls =
      sum(
        down,
        na.rm = TRUE
      ),
    
    .groups = "drop"
  )


write.csv(
  cluster_summary,
  file.path(
    table_dir,
    "11_cluster_level_summary.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 25. Bar plot: total DE calls by contrast
## =========================================================

contrast_plot_data <- contrast_summary |>
  mutate(
    
    contrast_label =
      factor(
        contrast_label,
        levels =
          contrast_labels[
            contrast_levels
          ]
      )
  )


p_contrast <- ggplot(
  contrast_plot_data,
  aes(
    x = contrast_label,
    y = total_DE_calls
  )
) +
  
  geom_col(
    width = 0.7,
    fill = "grey35"
  ) +
  
  geom_text(
    aes(
      label = total_DE_calls
    ),
    vjust = -0.4,
    size = 3.5
  ) +
  
  labs(
    title =
      "Total significant DE calls by contrast",
    subtitle =
      "Summed across independently analysed myeloid clusters",
    x = NULL,
    y =
      "Significant gene calls"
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
    "06_total_DE_calls_by_contrast.pdf"
  ),
  p_contrast,
  width = 10,
  height = 6
)


## =========================================================
## 26. Bar plot: total DE calls by cluster
## =========================================================

cluster_plot_data <- cluster_summary |>
  mutate(
    
    cluster =
      factor(
        cluster,
        levels =
          cluster_levels
      )
  )


p_cluster <- ggplot(
  cluster_plot_data,
  aes(
    x = cluster,
    y = total_DE_calls
  )
) +
  
  geom_col(
    width = 0.7,
    fill = "grey35"
  ) +
  
  geom_text(
    aes(
      label = total_DE_calls
    ),
    vjust = -0.4,
    size = 3
  ) +
  
  labs(
    title =
      "Total significant DE calls by myeloid cluster",
    subtitle =
      "Summed across eligible contrasts",
    x =
      "Myeloid cluster",
    y =
      "Significant gene calls"
  ) +
  
  theme_classic(
    base_size = 11
  ) +
  
  theme(
    plot.title =
      element_text(
        face = "bold"
      )
  )


ggsave(
  file.path(
    plot_dir,
    "07_total_DE_calls_by_cluster.pdf"
  ),
  p_cluster,
  width = 10,
  height = 6
)


## =========================================================
## 27. Save analysis notes
## =========================================================

notes <- c(
  
  paste0(
    "FDR reporting threshold: ",
    fdr_threshold
  ),
  
  paste0(
    "Absolute log2FC reporting threshold: ",
    logfc_threshold
  ),
  
  paste0(
    "Top significant genes retained per cluster/contrast: ",
    top_genes_per_test
  ),
  
  paste0(
    "Maximum genes in focused logFC heatmap: ",
    max_genes_gene_heatmap
  ),
  
  paste0(
    "Number of Stage 9 complete DE files read: ",
    length(all_result_files)
  ),
  
  paste0(
    "Total significant DE calls: ",
    nrow(sig_de)
  ),
  
  paste0(
    "Unique significant genes: ",
    n_distinct(sig_de$gene)
  ),
  
  paste0(
    "Analysed cluster x contrast tests: ",
    sum(
      manifest$status ==
        "ANALYSED"
    )
  ),
  
  paste0(
    "Unsupported cluster x contrast tests: ",
    sum(
      manifest$status !=
        "ANALYSED"
    )
  ),
  
  "",
  "Interpretation note:",
  paste(
    "A DE call is a gene significant within one independently",
    "analysed cluster x contrast test."
  ),
  
  paste(
    "Repeated occurrence of the same gene in multiple clusters",
    "is therefore counted as multiple DE calls but only one",
    "unique gene."
  ),
  
  "",
  "Directional score note:",
  paste(
    "Directional score = number of significant upregulated genes",
    "minus number of significant downregulated genes."
  ),
  
  paste(
    "It is a descriptive visual summary and is not an additional",
    "statistical test."
  )
)


writeLines(
  notes,
  file.path(
    output_dir,
    "12_analysis_notes.txt"
  )
)


## =========================================================
## 28. Session information
## =========================================================

sink(
  file.path(
    output_dir,
    "13_sessionInfo.txt"
  )
)

print(
  sessionInfo()
)

sink()


## =========================================================
## 29. Final summary
## =========================================================

message(
  "\n============================================"
)

message(
  "STAGE 10 COMPLETE"
)

message(
  "============================================"
)


message(
  "\nComplete edgeR result files read: ",
  length(all_result_files)
)


message(
  "Total gene-level rows: ",
  nrow(all_de)
)


message(
  "Significant DE calls: ",
  nrow(sig_de)
)


message(
  "Unique significant genes: ",
  n_distinct(
    sig_de$gene
  )
)


message(
  "Genes recurrent in >=2 clusters within a contrast: ",
  nrow(
    recurrent_multi_cluster
  )
)


message(
  "\nMain tables:"
)


message(
  "  tables/02_all_significant_DE_genes_FDR05_logFC1.csv"
)

message(
  "  tables/03_top10_significant_genes_per_cluster_contrast.csv"
)

message(
  "  tables/04_cluster_contrast_DE_counts.csv"
)

message(
  "  tables/07_DE_genes_recurrent_in_2plus_clusters.csv"
)

message(
  "  tables/08_global_DE_gene_recurrence.csv"
)

message(
  "  tables/10_contrast_level_summary.csv"
)

message(
  "  tables/11_cluster_level_summary.csv"
)


message(
  "\nMain plots:"
)

message(
  "  plots/01_cluster_contrast_total_DE_heatmap.pdf"
)

message(
  "  plots/02_cluster_contrast_UP_heatmap.pdf"
)

message(
  "  plots/03_cluster_contrast_DOWN_heatmap.pdf"
)

message(
  "  plots/04_directional_DE_heatmap.pdf"
)

message(
  "  plots/05_top_DE_gene_logFC_heatmap.pdf"
)

message(
  "  plots/06_total_DE_calls_by_contrast.pdf"
)

message(
  "  plots/07_total_DE_calls_by_cluster.pdf"
)


message(
  "\nVolcano plots:"
)

message(
  "  plots/volcano/"
)


message(
  "\nStage 10 finished successfully: ",
  Sys.time()
)


quit(
  save = "no",
  status = 0
)