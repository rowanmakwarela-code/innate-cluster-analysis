############################################################
## Review_CD8b_candidate_fixed.R
##
## Purpose:
##   Revisit the original 16 lymphocyte clusters and identify
##   the best candidate for the missing CD8b+/NK population.
##
## Key fixes in this version:
##   1. Robust parsing of Seurat AverageExpression() cluster
##      names (e.g. "g0" -> "0").
##   2. More robust candidate ranking based on:
##        - T-cell identity
##        - CD8 identity
##        - cytotoxic/NK program
##        - myeloid contamination penalty
##        - epithelial contamination penalty
##      using z-scored cluster-level mean expression.
##   3. Explicit CD8B presence check in the RNA assay.
##   4. Candidate ranking restricted to biologically relevant
##      review clusters, while still exporting all-cluster scores.
##
## Expected project root:
##   ~/projects/nhp_work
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
  library(tibble)
  library(future)
})

set.seed(1234)

options(
  stringsAsFactors = FALSE,
  future.globals.maxSize = 20 * 1024^3,
  error = function() {
    message("\n========== FATAL R ERROR ==========")
    traceback(2)
    message("===================================\n")
    quit(save = "no", status = 1)
  }
)

message("CD8b candidate review started: ", Sys.time())
message("Working directory: ", getwd())


## =========================================================
## 1. User configuration
## =========================================================

input_object_file <- file.path(
  "checkpoints",
  "figure4A",
  "06_lymphoid_clustered.rds"
)

output_dir <- file.path(
  "output",
  "annotation",
  "figure4A",
  "CD8b_review"
)

plot_dir <- file.path(
  output_dir,
  "plots"
)

table_dir <- file.path(
  output_dir,
  "tables"
)

checkpoint_dir <- file.path(
  "checkpoints",
  "figure4A",
  "CD8b_review"
)


## Previously excluded clusters to revisit.
excluded_clusters <- c(
  "2", "4", "6", "7", "12", "14"
)

## Ambiguous retained cluster.
ambiguous_clusters <- c(
  "5"
)

## Reference CD8/NK-like clusters already supported.
reference_cd8_clusters <- c(
  "3", "9"
)

## Review set.
review_clusters <- unique(
  c(
    excluded_clusters,
    ambiguous_clusters,
    reference_cd8_clusters
  )
)


## =========================================================
## 2. Marker definitions
## =========================================================

marker_panel <- list(

  `T-cell identity` = c(
    "CD3D",
    "CD3E",
    "CD3G",
    "TRAC",
    "CD247",
    "CD2",
    "LCK",
    "ZAP70"
  ),

  `CD8 identity` = c(
    "CD8A",
    "CD8B"
  ),

  `Cytotoxic-memory` = c(
    "NKG7",
    "GNLY",
    "GZMA",
    "GZMK",
    "GZMB",
    "PRF1",
    "KLRD1",
    "KLRK1",
    "HCST",
    "IL2RB",
    "CTSW",
    "CST7"
  ),

  `Activation-trafficking` = c(
    "CD69",
    "CXCR3",
    "CCL5",
    "XCL1",
    "XCL2"
  ),

  `Myeloid contamination` = c(
    "LYZ",
    "LST1",
    "FCER1G",
    "TYROBP",
    "CTSS",
    "C1QA",
    "C1QB",
    "C1QC",
    "S100A8",
    "S100A9",
    "APOE",
    "APOC1"
  ),

  `Epithelial contamination` = c(
    "EPCAM",
    "KRT8",
    "KRT18",
    "KRT19",
    "SCGB3A1",
    "SCGB1A1",
    "SFTPC",
    "VMO1"
  )
)


## Gene programs used for scoring.
tcell_score_genes <- c(
  "CD3D",
  "CD3E",
  "CD3G",
  "TRAC",
  "CD247",
  "CD2",
  "LCK",
  "ZAP70"
)

cd8_score_genes <- c(
  "CD8A",
  "CD8B"
)

cytotoxic_score_genes <- c(
  "NKG7",
  "GNLY",
  "GZMA",
  "GZMK",
  "GZMB",
  "PRF1",
  "KLRD1",
  "KLRK1",
  "HCST",
  "IL2RB",
  "CTSW",
  "CST7"
)

myeloid_penalty_genes <- c(
  "LYZ",
  "LST1",
  "FCER1G",
  "TYROBP",
  "CTSS",
  "C1QA",
  "C1QB",
  "C1QC",
  "S100A8",
  "S100A9",
  "APOE",
  "APOC1"
)

epithelial_penalty_genes <- c(
  "EPCAM",
  "KRT8",
  "KRT18",
  "KRT19",
  "SCGB3A1",
  "SCGB1A1",
  "SFTPC",
  "VMO1"
)


## =========================================================
## 3. Directories
## =========================================================

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  plot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  table_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  checkpoint_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(input_object_file)) {
  stop(
    "Input lymphocyte object not found: ",
    input_object_file
  )
}


## =========================================================
## 4. Helper functions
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


join_rna_layers_if_needed <- function(object) {

  DefaultAssay(object) <- "RNA"

  if (
    "Layers" %in%
      getNamespaceExports("SeuratObject")
  ) {

    count_layers <- Layers(
      object[["RNA"]],
      search = "^counts"
    )

    if (length(count_layers) > 1L) {
      object <- JoinLayers(
        object,
        assay = "RNA"
      )
    }
  }

  object
}


remove_duplicated_markers <- function(marker_list) {

  genes_seen <- character(0)

  cleaned_list <- lapply(
    marker_list,
    function(marker_vector) {

      marker_vector <- unique(marker_vector)

      keep <- marker_vector[
        !marker_vector %in% genes_seen
      ]

      genes_seen <<- c(
        genes_seen,
        keep
      )

      keep
    }
  )

  cleaned_list[
    lengths(cleaned_list) > 0L
  ]
}


## Parse Seurat-generated group names robustly.
## Examples:
##   "g0" -> "0"
##   "g12" -> "12"
##   "0" -> "0"
##   "cluster_3" -> "3" (fallback extracts trailing digits)
parse_cluster_id <- function(x) {

  x <- as.character(x)

  parsed <- sub(
    "^g(?=[0-9]+$)",
    "",
    x,
    perl = TRUE
  )

  needs_fallback <- !grepl(
    "^[0-9]+$",
    parsed
  )

  if (any(needs_fallback)) {

    fallback <- sub(
      ".*?([0-9]+)$",
      "\\1",
      parsed[needs_fallback],
      perl = TRUE
    )

    parsed[needs_fallback] <- fallback
  }

  if (any(!grepl("^[0-9]+$", parsed))) {
    stop(
      "Could not parse one or more cluster IDs: ",
      paste(
        unique(
          x[
            !grepl(
              "^[0-9]+$",
              parsed
            )
          ]
        ),
        collapse = ", "
      )
    )
  }

  parsed
}


safe_zscore <- function(x) {

  if (
    length(x) < 2L ||
    all(is.na(x)) ||
    isTRUE(all.equal(
      sd(x, na.rm = TRUE),
      0
    ))
  ) {
    return(
      rep(
        0,
        length(x)
      )
    )
  }

  as.numeric(
    scale(x)
  )
}


program_score_from_long <- function(
    long_table,
    genes,
    score_name) {

  genes_present <- intersect(
    genes,
    unique(long_table$gene)
  )

  if (length(genes_present) == 0L) {

    warning(
      "No genes found for program: ",
      score_name
    )

    return(
      data.frame(
        cluster = sort(
          unique(
            long_table$cluster
          )
        ),
        score = 0,
        stringsAsFactors = FALSE
      )
    )
  }

  tmp <- long_table |>
    filter(
      gene %in%
        genes_present
    ) |>
    group_by(
      gene
    ) |>
    mutate(
      z_gene = safe_zscore(
        mean_expression
      )
    ) |>
    ungroup() |>
    group_by(
      cluster
    ) |>
    summarise(
      score = mean(
        z_gene,
        na.rm = TRUE
      ),
      .groups = "drop"
    )

  tmp
}


pairwise_marker_test <- function(
    object,
    ident_1,
    ident_2,
    filename) {

  result <- FindMarkers(
    object = object,
    ident.1 = ident_1,
    ident.2 = ident_2,
    assay = "RNA",
    slot = "data",
    test.use = "wilcox",
    min.pct = 0.10,
    logfc.threshold = 0.10,
    only.pos = FALSE,
    densify = FALSE,
    verbose = TRUE
  )

  result$gene <- rownames(
    result
  )

  result$comparison <- paste0(
    ident_1,
    "_vs_",
    ident_2
  )

  result <- result |>
    relocate(
      gene,
      comparison
    )

  write.csv(
    result,
    filename,
    row.names = FALSE
  )

  result
}


## =========================================================
## 5. Load original 16-cluster lymphocyte object
## =========================================================

lymphoid <- readRDS(
  input_object_file
)

if (!("seurat_clusters" %in% colnames(lymphoid@meta.data))) {
  stop(
    "The Seurat object does not contain seurat_clusters metadata."
  )
}

all_clusters <- sort(
  unique(
    as.character(
      lymphoid$seurat_clusters
    )
  )
)

message(
  "Available clusters: ",
  paste(
    all_clusters,
    collapse = ", "
  )
)

missing_review_clusters <- setdiff(
  review_clusters,
  all_clusters
)

if (length(missing_review_clusters) > 0L) {
  stop(
    "Review clusters absent from object: ",
    paste(
      missing_review_clusters,
      collapse = ", "
    )
  )
}

Idents(lymphoid) <- "seurat_clusters"


## =========================================================
## 6. Prepare RNA assay
## =========================================================

rna_checkpoint <- file.path(
  checkpoint_dir,
  "01_RNA_normalized_review_object.rds"
)

if (file.exists(rna_checkpoint)) {

  message(
    "Loading normalized RNA review checkpoint."
  )

  review_object <- readRDS(
    rna_checkpoint
  )

} else {

  review_object <- join_rna_layers_if_needed(
    lymphoid
  )

  review_object <- NormalizeData(
    object = review_object,
    assay = "RNA",
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = TRUE
  )

  saveRDS(
    review_object,
    rna_checkpoint,
    compress = FALSE
  )
}

DefaultAssay(review_object) <- "RNA"
Idents(review_object) <- "seurat_clusters"


## =========================================================
## 7. Key feature presence
## =========================================================

rna_features <- rownames(
  review_object[["RNA"]]
)

key_feature_list <- c(
  "CD8A",
  "CD8B",
  "CD3D",
  "CD3E",
  "CD3G",
  "TRAC",
  "NKG7",
  "GZMK",
  "GZMB",
  "PRF1",
  "KLRD1",
  "HCST",
  "IL2RB"
)

feature_check <- data.frame(
  gene = key_feature_list,
  present_in_RNA =
    key_feature_list %in%
    rna_features,
  stringsAsFactors = FALSE
)

write.csv(
  feature_check,
  file.path(
    table_dir,
    "00_key_feature_presence.csv"
  ),
  row.names = FALSE
)

if (!("CD8B" %in% rna_features)) {

  message(
    "CD8B is not present in the RNA feature set."
  )

  cd8_like_features <- grep(
    "CD8|cd8",
    rna_features,
    value = TRUE
  )

  writeLines(
    cd8_like_features,
    file.path(
      table_dir,
      "00_CD8_like_features.txt"
    )
  )
}


## =========================================================
## 8. RNA dot plot across all 16 clusters
## =========================================================

marker_panel_present <- lapply(
  marker_panel,
  function(marker_vector) {
    intersect(
      marker_vector,
      rna_features
    )
  }
)

marker_panel_present <- marker_panel_present[
  lengths(marker_panel_present) > 0L
]

marker_panel_present <- remove_duplicated_markers(
  marker_panel_present
)

all_cluster_dotplot <- DotPlot(
  object = review_object,
  features = marker_panel_present,
  assay = "RNA",
  group.by = "seurat_clusters",
  dot.scale = 7
) +
  RotatedAxis() +
  labs(
    title = "RNA-based CD8b candidate review",
    subtitle = "All original 16 lymphocyte clusters",
    x = "Marker",
    y = "Numeric cluster"
  )

save_pdf(
  file.path(
    plot_dir,
    "01_all16_RNA_CD8b_review_dotplot.pdf"
  ),
  all_cluster_dotplot,
  width = 22,
  height = 10
)


## =========================================================
## 9. Focused dot plot for candidate/review clusters
## =========================================================

focused_object <- subset(
  review_object,
  idents = review_clusters
)

focused_dotplot <- DotPlot(
  object = focused_object,
  features = marker_panel_present,
  assay = "RNA",
  group.by = "seurat_clusters",
  dot.scale = 8
) +
  RotatedAxis() +
  labs(
    title = "Focused CD8b+/NK candidate review",
    subtitle = paste(
      "Review clusters:",
      paste(
        review_clusters,
        collapse = ", "
      )
    ),
    x = "Marker",
    y = "Numeric cluster"
  )

save_pdf(
  file.path(
    plot_dir,
    "02_focused_CD8b_candidate_dotplot.pdf"
  ),
  focused_dotplot,
  width = 22,
  height = 8
)


## =========================================================
## 10. Cluster-level mean expression and detection
## =========================================================

summary_genes <- unique(
  c(
    tcell_score_genes,
    cd8_score_genes,
    cytotoxic_score_genes,
    myeloid_penalty_genes,
    epithelial_penalty_genes
  )
)

summary_genes <- intersect(
  summary_genes,
  rna_features
)

if (length(summary_genes) == 0L) {
  stop(
    "No targeted summary genes were found in the RNA assay."
  )
}

average_expression_list <- AverageExpression(
  object = review_object,
  assays = "RNA",
  features = summary_genes,
  group.by = "seurat_clusters",
  layer = "data",
  verbose = FALSE
)

avg_expression <- average_expression_list[["RNA"]]

avg_expression_long <- as.data.frame(
  as.matrix(
    avg_expression
  )
) |>
  rownames_to_column(
    "gene"
  ) |>
  pivot_longer(
    cols = -gene,
    names_to = "cluster_raw",
    values_to = "mean_expression"
  ) |>
  mutate(
    cluster = parse_cluster_id(
      cluster_raw
    )
  ) |>
  select(
    gene,
    cluster,
    mean_expression
  )


rna_data <- GetAssayData(
  review_object,
  assay = "RNA",
  layer = "data"
)

selected_rna <- rna_data[
  summary_genes,
  ,
  drop = FALSE
]

cluster_vector <- as.character(
  review_object$seurat_clusters
)

pct_expression_list <- lapply(
  all_clusters,
  function(cluster_id) {

    cluster_cells <- which(
      cluster_vector == cluster_id
    )

    if (length(cluster_cells) == 0L) {
      return(NULL)
    }

    detection <- Matrix::rowMeans(
      selected_rna[
        ,
        cluster_cells,
        drop = FALSE
      ] > 0
    ) * 100

    data.frame(
      gene = names(detection),
      cluster = cluster_id,
      pct_expressed = as.numeric(
        detection
      ),
      stringsAsFactors = FALSE
    )
  }
)

pct_expression_long <- bind_rows(
  pct_expression_list
)

cluster_gene_summary <- avg_expression_long |>
  left_join(
    pct_expression_long,
    by = c(
      "gene",
      "cluster"
    )
  ) |>
  mutate(
    cluster_order = as.integer(
      cluster
    )
  ) |>
  arrange(
    cluster_order,
    gene
  ) |>
  select(
    -cluster_order
  )

write.csv(
  cluster_gene_summary,
  file.path(
    table_dir,
    "01_cluster_gene_expression_detection.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 11. Wide key-gene summary
## =========================================================

key_genes_for_wide_table <- c(
  "CD3D",
  "CD3E",
  "CD3G",
  "TRAC",
  "CD247",
  "LCK",
  "CD8A",
  "CD8B",
  "NKG7",
  "GZMK",
  "GZMB",
  "PRF1",
  "KLRD1",
  "HCST",
  "IL2RB",
  "LYZ",
  "FCER1G",
  "C1QC",
  "S100A8",
  "S100A9",
  "EPCAM",
  "KRT19",
  "SCGB3A1"
)

key_genes_for_wide_table <- intersect(
  key_genes_for_wide_table,
  summary_genes
)

wide_mean <- cluster_gene_summary |>
  filter(
    gene %in%
      key_genes_for_wide_table
  ) |>
  select(
    cluster,
    gene,
    mean_expression
  ) |>
  pivot_wider(
    names_from = gene,
    values_from = mean_expression,
    names_prefix = "mean_"
  )

wide_pct <- cluster_gene_summary |>
  filter(
    gene %in%
      key_genes_for_wide_table
  ) |>
  select(
    cluster,
    gene,
    pct_expressed
  ) |>
  pivot_wider(
    names_from = gene,
    values_from = pct_expressed,
    names_prefix = "pct_"
  )

wide_cluster_summary <- wide_mean |>
  full_join(
    wide_pct,
    by = "cluster"
  ) |>
  mutate(
    cluster_order = as.integer(
      cluster
    )
  ) |>
  arrange(
    cluster_order
  ) |>
  select(
    -cluster_order
  )

write.csv(
  wide_cluster_summary,
  file.path(
    table_dir,
    "02_cluster_key_gene_summary_wide.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 12. Robust program-based candidate ranking
##
## Interpretation:
##   Higher final_score means:
##     stronger T-cell identity
##     stronger CD8 evidence
##     stronger cytotoxic/NK evidence
##     less myeloid contamination
##     less epithelial contamination
##
## Weighting:
##   T-cell identity          0.35
##   CD8 identity            0.20
##   Cytotoxic/NK program    0.25
##   Myeloid penalty        -0.15
##   Epithelial penalty     -0.05
##
## If CD8B is absent, CD8 identity is based on CD8A alone.
## =========================================================

tcell_scores <- program_score_from_long(
  cluster_gene_summary,
  tcell_score_genes,
  "T-cell identity"
) |>
  rename(
    tcell_score = score
  )

cd8_scores <- program_score_from_long(
  cluster_gene_summary,
  cd8_score_genes,
  "CD8 identity"
) |>
  rename(
    cd8_score = score
  )

cytotoxic_scores <- program_score_from_long(
  cluster_gene_summary,
  cytotoxic_score_genes,
  "Cytotoxic/NK"
) |>
  rename(
    cytotoxic_score = score
  )

myeloid_scores <- program_score_from_long(
  cluster_gene_summary,
  myeloid_penalty_genes,
  "Myeloid contamination"
) |>
  rename(
    myeloid_score = score
  )

epithelial_scores <- program_score_from_long(
  cluster_gene_summary,
  epithelial_penalty_genes,
  "Epithelial contamination"
) |>
  rename(
    epithelial_score = score
  )


candidate_ranking_all <- tcell_scores |>
  full_join(
    cd8_scores,
    by = "cluster"
  ) |>
  full_join(
    cytotoxic_scores,
    by = "cluster"
  ) |>
  full_join(
    myeloid_scores,
    by = "cluster"
  ) |>
  full_join(
    epithelial_scores,
    by = "cluster"
  ) |>
  mutate(
    across(
      c(
        tcell_score,
        cd8_score,
        cytotoxic_score,
        myeloid_score,
        epithelial_score
      ),
      ~ ifelse(
          is.na(.x),
          0,
          .x
        )
    ),
    final_score =
      0.35 * tcell_score +
      0.20 * cd8_score +
      0.25 * cytotoxic_score -
      0.15 * myeloid_score -
      0.05 * epithelial_score,
    review_group = case_when(
      cluster %in%
        reference_cd8_clusters ~
        "Known CD8/NK comparator",
      cluster %in%
        ambiguous_clusters ~
        "Ambiguous retained cluster",
      cluster %in%
        excluded_clusters ~
        "Previously excluded cluster",
      TRUE ~
        "Other"
    ),
    cluster_order = as.integer(
      cluster
    )
  ) |>
  arrange(
    desc(
      final_score
    ),
    cluster_order
  ) |>
  select(
    -cluster_order
  )

write.csv(
  candidate_ranking_all,
  file.path(
    table_dir,
    "03_CD8b_candidate_ranking_all_clusters.csv"
  ),
  row.names = FALSE
)


candidate_ranking_review <- candidate_ranking_all |>
  filter(
    cluster %in%
      review_clusters
  )

write.csv(
  candidate_ranking_review,
  file.path(
    table_dir,
    "03_CD8b_candidate_ranking.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 13. Ranking plot
## =========================================================

candidate_ranking_plot_data <- candidate_ranking_review |>
  arrange(
    final_score
  ) |>
  mutate(
    cluster = factor(
      cluster,
      levels = cluster
    )
  )

candidate_ranking_plot <- ggplot(
  candidate_ranking_plot_data,
  aes(
    x = final_score,
    y = cluster
  )
) +
  geom_col() +
  labs(
    title = "CD8b+/NK candidate ranking",
    subtitle = paste0(
      "Higher = stronger T/CD8/cytotoxic evidence ",
      "with less myeloid/epithelial contamination"
    ),
    x = "Candidate evidence score",
    y = "Numeric cluster"
  ) +
  theme_minimal(
    base_size = 12
  )

save_pdf(
  file.path(
    plot_dir,
    "03_CD8b_candidate_ranking.pdf"
  ),
  candidate_ranking_plot,
  width = 10,
  height = 7
)


## =========================================================
## 14. Pairwise DE against clusters 3 and 9
## =========================================================

pairwise_checkpoint <- file.path(
  checkpoint_dir,
  "02_pairwise_candidate_markers.rds"
)

if (file.exists(pairwise_checkpoint)) {

  message(
    "Loading pairwise candidate marker checkpoint."
  )

  pairwise_results <- readRDS(
    pairwise_checkpoint
  )

} else {

  plan(sequential)

  pairwise_results <- list()

  candidate_clusters <- unique(
    c(
      excluded_clusters,
      ambiguous_clusters
    )
  )

  for (candidate_cluster in candidate_clusters) {

    for (reference_cluster in reference_cd8_clusters) {

      comparison_name <- paste0(
        "cluster",
        candidate_cluster,
        "_vs_",
        reference_cluster
      )

      message(
        "Running pairwise comparison: ",
        comparison_name
      )

      output_file <- file.path(
        table_dir,
        paste0(
          comparison_name,
          ".csv"
        )
      )

      pairwise_results[[comparison_name]] <- pairwise_marker_test(
        object = review_object,
        ident_1 = candidate_cluster,
        ident_2 = reference_cluster,
        filename = output_file
      )
    }
  }

  saveRDS(
    pairwise_results,
    pairwise_checkpoint,
    compress = FALSE
  )
}


## =========================================================
## 15. Export top discriminating genes
## =========================================================

top_pairwise_summary <- bind_rows(
  lapply(
    names(pairwise_results),
    function(comparison_name) {

      comparison_result <- pairwise_results[[comparison_name]]

      if (nrow(comparison_result) == 0L) {
        return(NULL)
      }

      comparison_result |>
        filter(
          !is.na(
            avg_log2FC
          )
        ) |>
        arrange(
          desc(
            abs(
              avg_log2FC
            )
          )
        ) |>
        slice_head(
          n = 30
        ) |>
        mutate(
          comparison_name =
            comparison_name
        )
    }
  )
)

write.csv(
  top_pairwise_summary,
  file.path(
    table_dir,
    "04_top30_pairwise_discriminating_genes.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 16. Save review object and session info
## =========================================================

saveRDS(
  review_object,
  file.path(
    output_dir,
    "CD8b_review_RNA_normalized_object.rds"
  ),
  compress = FALSE
)

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    output_dir,
    "CD8b_review_sessionInfo.txt"
  )
)

plan(sequential)

message(
  "\n====================================================\n",
  "CD8b CANDIDATE REVIEW COMPLETED.\n\n",
  "Inspect these files first:\n",
  file.path(
    plot_dir,
    "01_all16_RNA_CD8b_review_dotplot.pdf"
  ),
  "\n",
  file.path(
    plot_dir,
    "02_focused_CD8b_candidate_dotplot.pdf"
  ),
  "\n",
  file.path(
    table_dir,
    "02_cluster_key_gene_summary_wide.csv"
  ),
  "\n",
  file.path(
    table_dir,
    "03_CD8b_candidate_ranking.csv"
  ),
  "\n",
  file.path(
    plot_dir,
    "03_CD8b_candidate_ranking.pdf"
  ),
  "\n",
  file.path(
    table_dir,
    "04_top30_pairwise_discriminating_genes.csv"
  ),
  "\n===================================================="
)

message(
  "CD8b candidate review finished: ",
  Sys.time()
)

quit(
  save = "no",
  status = 0
)
