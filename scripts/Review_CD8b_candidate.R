############################################################
## Review_CD8b_candidate.R
## Targeted RNA-based review of excluded/ambiguous clusters
## for the missing CD8b+/NK population.
############################################################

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

## -------------------- Paths -------------------------------
input_object_file <- file.path("checkpoints", "figure4A", "06_lymphoid_clustered.rds")
output_dir <- file.path("output", "annotation", "figure4A", "CD8b_review")
plot_dir <- file.path(output_dir, "plots")
table_dir <- file.path(output_dir, "tables")
checkpoint_dir <- file.path("checkpoints", "figure4A", "CD8b_review")

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_object_file)) {
  stop("Input lymphocyte object not found: ", input_object_file)
}

## -------------------- Cluster sets ------------------------
excluded_clusters <- c("2", "4", "6", "7", "12", "14")
ambiguous_clusters <- c("5")
reference_cd8_clusters <- c("3", "9")
review_clusters <- unique(c(excluded_clusters, ambiguous_clusters, reference_cd8_clusters))

## -------------------- Marker panel ------------------------
marker_panel <- list(
  `T-cell identity` = c("CD3D", "CD3E", "CD3G", "TRAC", "CD247", "CD2", "LCK", "ZAP70"),
  `CD8 identity` = c("CD8A", "CD8B"),
  `Cytotoxic-memory` = c("NKG7", "GNLY", "GZMA", "GZMK", "GZMB", "PRF1", "KLRD1", "KLRK1", "HCST", "IL2RB", "CTSW", "CST7"),
  `Activation-trafficking` = c("CD69", "CXCR3", "CCL5", "XCL1", "XCL2"),
  `Myeloid contamination` = c("LYZ", "LST1", "FCER1G", "TYROBP", "CTSS", "C1QA", "C1QB", "C1QC", "S100A8", "S100A9", "APOE", "APOC1"),
  `Epithelial contamination` = c("EPCAM", "KRT8", "KRT18", "KRT19", "SCGB3A1", "SCGB1A1", "SFTPC", "VMO1")
)

positive_score_genes <- c(
  "CD3D", "CD3E", "CD3G", "TRAC", "CD247", "LCK",
  "CD8A", "CD8B", "NKG7", "GZMK", "GZMB", "PRF1",
  "KLRD1", "HCST", "IL2RB", "CST7"
)

contamination_score_genes <- c(
  "LYZ", "LST1", "FCER1G", "TYROBP", "CTSS", "C1QA", "C1QB", "C1QC",
  "S100A8", "S100A9", "APOE", "APOC1",
  "EPCAM", "KRT8", "KRT18", "KRT19", "SCGB3A1", "SCGB1A1", "SFTPC", "VMO1"
)

## -------------------- Helpers -----------------------------
save_pdf <- function(filename, plot_object, width = 10, height = 8) {
  pdf(filename, width = width, height = height, useDingbats = FALSE)
  tryCatch(print(plot_object), finally = dev.off())
}

join_rna_layers_if_needed <- function(object) {
  DefaultAssay(object) <- "RNA"
  if ("Layers" %in% getNamespaceExports("SeuratObject")) {
    count_layers <- Layers(object[["RNA"]], search = "^counts")
    if (length(count_layers) > 1L) {
      object <- JoinLayers(object, assay = "RNA")
    }
  }
  object
}

remove_duplicated_markers <- function(marker_list) {
  genes_seen <- character(0)
  cleaned <- lapply(marker_list, function(marker_vector) {
    marker_vector <- unique(marker_vector)
    keep <- marker_vector[!marker_vector %in% genes_seen]
    genes_seen <<- c(genes_seen, keep)
    keep
  })
  cleaned[lengths(cleaned) > 0L]
}

pairwise_marker_test <- function(object, ident_1, ident_2, filename) {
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
  result$gene <- rownames(result)
  result$comparison <- paste0(ident_1, "_vs_", ident_2)
  result <- result |> relocate(gene, comparison)
  write.csv(result, filename, row.names = FALSE)
  result
}

## -------------------- Load object -------------------------
lymphoid <- readRDS(input_object_file)
if (!("seurat_clusters" %in% colnames(lymphoid@meta.data))) {
  stop("The Seurat object does not contain seurat_clusters metadata.")
}

all_clusters <- as.character(sort(as.integer(unique(as.character(lymphoid$seurat_clusters)))))
message("Available clusters: ", paste(all_clusters, collapse = ", "))

missing_review_clusters <- setdiff(review_clusters, all_clusters)
if (length(missing_review_clusters) > 0L) {
  stop("Review clusters absent from object: ", paste(missing_review_clusters, collapse = ", "))
}

Idents(lymphoid) <- "seurat_clusters"

## -------------------- Prepare RNA assay -------------------
rna_checkpoint <- file.path(checkpoint_dir, "01_RNA_normalized_review_object.rds")

if (file.exists(rna_checkpoint)) {
  review_object <- readRDS(rna_checkpoint)
} else {
  review_object <- join_rna_layers_if_needed(lymphoid)
  review_object <- NormalizeData(
    review_object,
    assay = "RNA",
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = TRUE
  )
  saveRDS(review_object, rna_checkpoint, compress = FALSE)
}

DefaultAssay(review_object) <- "RNA"
Idents(review_object) <- "seurat_clusters"
rna_features <- rownames(review_object[["RNA"]])

## -------------------- CD8B presence check -----------------
feature_check_genes <- c("CD8A", "CD8B", "CD3D", "NKG7", "GZMK", "GZMB", "PRF1")
feature_check <- data.frame(
  gene = feature_check_genes,
  present_in_RNA = feature_check_genes %in% rna_features
)
write.csv(feature_check, file.path(table_dir, "00_key_feature_presence.csv"), row.names = FALSE)

if (!("CD8B" %in% rna_features)) {
  cd8_like_features <- grep("CD8|cd8", rna_features, value = TRUE)
  writeLines(cd8_like_features, file.path(table_dir, "00_CD8_like_features.txt"))
}

## -------------------- Dot plots ---------------------------
marker_panel_present <- lapply(marker_panel, function(x) intersect(x, rna_features))
marker_panel_present <- marker_panel_present[lengths(marker_panel_present) > 0L]
marker_panel_present <- remove_duplicated_markers(marker_panel_present)

all_cluster_dotplot <- DotPlot(
  review_object,
  features = marker_panel_present,
  assay = "RNA",
  group.by = "seurat_clusters",
  dot.scale = 7
) + RotatedAxis() +
  labs(
    title = "RNA-based CD8b candidate review",
    subtitle = "All original 16 lymphocyte clusters",
    x = "Marker",
    y = "Numeric cluster"
  )

save_pdf(
  file.path(plot_dir, "01_all16_RNA_CD8b_review_dotplot.pdf"),
  all_cluster_dotplot,
  width = 22,
  height = 10
)

focused_object <- subset(review_object, idents = review_clusters)

focused_dotplot <- DotPlot(
  focused_object,
  features = marker_panel_present,
  assay = "RNA",
  group.by = "seurat_clusters",
  dot.scale = 8
) + RotatedAxis() +
  labs(
    title = "Focused CD8b+/NK candidate review",
    subtitle = paste("Review clusters:", paste(review_clusters, collapse = ", ")),
    x = "Marker",
    y = "Numeric cluster"
  )

save_pdf(
  file.path(plot_dir, "02_focused_CD8b_candidate_dotplot.pdf"),
  focused_dotplot,
  width = 22,
  height = 8
)

## -------------------- Mean expression + detection ---------
summary_genes <- unique(c(positive_score_genes, contamination_score_genes))
summary_genes <- intersect(summary_genes, rna_features)
if (length(summary_genes) == 0L) stop("No targeted summary genes found in RNA assay.")

avg_expression <- AverageExpression(
  review_object,
  assays = "RNA",
  features = summary_genes,
  group.by = "seurat_clusters",
  layer = "data",
  verbose = FALSE
)[["RNA"]]

avg_expression_long <- as.data.frame(as.matrix(avg_expression)) |>
  rownames_to_column("gene") |>
  pivot_longer(cols = -gene, names_to = "cluster", values_to = "mean_expression")

rna_data <- GetAssayData(review_object, assay = "RNA", layer = "data")
selected_rna <- rna_data[summary_genes, , drop = FALSE]
cluster_vector <- as.character(review_object$seurat_clusters)

pct_expression_long <- bind_rows(lapply(all_clusters, function(cluster_id) {
  cluster_cells <- which(cluster_vector == cluster_id)
  if (length(cluster_cells) == 0L) return(NULL)
  detection <- Matrix::rowMeans(selected_rna[, cluster_cells, drop = FALSE] > 0) * 100
  data.frame(
    gene = names(detection),
    cluster = cluster_id,
    pct_expressed = as.numeric(detection),
    stringsAsFactors = FALSE
  )
}))

cluster_gene_summary <- avg_expression_long |>
  left_join(pct_expression_long, by = c("gene", "cluster")) |>
  mutate(cluster_order = as.integer(cluster)) |>
  arrange(cluster_order, gene) |>
  select(-cluster_order)

write.csv(
  cluster_gene_summary,
  file.path(table_dir, "01_cluster_gene_expression_detection.csv"),
  row.names = FALSE
)

## -------------------- Wide key-gene summary ---------------
key_genes <- c(
  "CD3D", "CD3E", "CD3G", "TRAC", "CD247", "LCK", "CD8A", "CD8B",
  "NKG7", "GZMK", "GZMB", "PRF1", "KLRD1", "HCST", "IL2RB",
  "LYZ", "FCER1G", "C1QC", "S100A8", "S100A9", "EPCAM", "KRT19", "SCGB3A1"
)
key_genes <- intersect(key_genes, summary_genes)

wide_mean <- cluster_gene_summary |>
  filter(gene %in% key_genes) |>
  select(cluster, gene, mean_expression) |>
  pivot_wider(names_from = gene, values_from = mean_expression, names_prefix = "mean_")

wide_pct <- cluster_gene_summary |>
  filter(gene %in% key_genes) |>
  select(cluster, gene, pct_expressed) |>
  pivot_wider(names_from = gene, values_from = pct_expressed, names_prefix = "pct_")

wide_cluster_summary <- full_join(wide_mean, wide_pct, by = "cluster") |>
  mutate(cluster_order = as.integer(cluster)) |>
  arrange(cluster_order) |>
  select(-cluster_order)

write.csv(
  wide_cluster_summary,
  file.path(table_dir, "02_cluster_key_gene_summary_wide.csv"),
  row.names = FALSE
)

## -------------------- Candidate ranking -------------------
scoring_table <- cluster_gene_summary |>
  filter(gene %in% c(positive_score_genes, contamination_score_genes)) |>
  select(cluster, gene, mean_expression) |>
  group_by(gene) |>
  mutate(
    z_expression = ifelse(
      sd(mean_expression, na.rm = TRUE) > 0,
      as.numeric(scale(mean_expression)),
      0
    )
  ) |>
  ungroup()

positive_score_table <- scoring_table |>
  filter(gene %in% positive_score_genes) |>
  group_by(cluster) |>
  summarise(
    positive_lymphoid_score = mean(z_expression, na.rm = TRUE),
    .groups = "drop"
  )

contamination_score_table <- scoring_table |>
  filter(gene %in% contamination_score_genes) |>
  group_by(cluster) |>
  summarise(
    contamination_score = mean(z_expression, na.rm = TRUE),
    .groups = "drop"
  )

candidate_ranking <- full_join(positive_score_table, contamination_score_table, by = "cluster") |>
  mutate(
    positive_lymphoid_score = ifelse(is.na(positive_lymphoid_score), 0, positive_lymphoid_score),
    contamination_score = ifelse(is.na(contamination_score), 0, contamination_score),
    candidate_score = positive_lymphoid_score - contamination_score,
    review_group = case_when(
      cluster %in% reference_cd8_clusters ~ "Known CD8/NK comparator",
      cluster %in% ambiguous_clusters ~ "Ambiguous retained cluster",
      cluster %in% excluded_clusters ~ "Previously excluded cluster",
      TRUE ~ "Other"
    )
  ) |>
  mutate(cluster_order = as.integer(cluster)) |>
  arrange(desc(candidate_score), cluster_order) |>
  select(-cluster_order)

write.csv(
  candidate_ranking,
  file.path(table_dir, "03_CD8b_candidate_ranking.csv"),
  row.names = FALSE
)

ranking_plot <- candidate_ranking |>
  filter(cluster %in% review_clusters) |>
  mutate(cluster = factor(cluster, levels = rev(cluster[order(candidate_score)]))) |>
  ggplot(aes(x = candidate_score, y = cluster)) +
  geom_col() +
  labs(
    title = "CD8b+/NK candidate ranking",
    subtitle = "Higher = stronger lymphoid/CD8 evidence with less contamination",
    x = "Candidate evidence score",
    y = "Numeric cluster"
  ) +
  theme_minimal(base_size = 12)

save_pdf(
  file.path(plot_dir, "03_CD8b_candidate_ranking.pdf"),
  ranking_plot,
  width = 10,
  height = 7
)

## -------------------- Pairwise DE -------------------------
pairwise_checkpoint <- file.path(checkpoint_dir, "02_pairwise_candidate_markers.rds")

if (file.exists(pairwise_checkpoint)) {
  pairwise_results <- readRDS(pairwise_checkpoint)
} else {
  plan(sequential)
  pairwise_results <- list()
  candidate_clusters <- unique(c(excluded_clusters, ambiguous_clusters))

  for (candidate_cluster in candidate_clusters) {
    for (reference_cluster in reference_cd8_clusters) {
      comparison_name <- paste0("cluster", candidate_cluster, "_vs_", reference_cluster)
      message("Running pairwise comparison: ", comparison_name)

      pairwise_results[[comparison_name]] <- pairwise_marker_test(
        review_object,
        ident_1 = candidate_cluster,
        ident_2 = reference_cluster,
        filename = file.path(table_dir, paste0(comparison_name, ".csv"))
      )
    }
  }

  saveRDS(pairwise_results, pairwise_checkpoint, compress = FALSE)
}

## -------------------- Top pairwise genes ------------------
top_pairwise_summary <- bind_rows(lapply(names(pairwise_results), function(comparison_name) {
  comparison_result <- pairwise_results[[comparison_name]]
  if (nrow(comparison_result) == 0L) return(NULL)

  comparison_result |>
    filter(!is.na(avg_log2FC)) |>
    arrange(desc(abs(avg_log2FC))) |>
    slice_head(n = 30) |>
    mutate(comparison_name = comparison_name)
}))

write.csv(
  top_pairwise_summary,
  file.path(table_dir, "04_top30_pairwise_discriminating_genes.csv"),
  row.names = FALSE
)

## -------------------- Save -------------------------------
saveRDS(
  review_object,
  file.path(output_dir, "CD8b_review_RNA_normalized_object.rds"),
  compress = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "CD8b_review_sessionInfo.txt")
)

plan(sequential)

message(
  "\n====================================================\n",
  "CD8b CANDIDATE REVIEW COMPLETED.\n\n",
  "Inspect first:\n",
  file.path(plot_dir, "01_all16_RNA_CD8b_review_dotplot.pdf"), "\n",
  file.path(plot_dir, "02_focused_CD8b_candidate_dotplot.pdf"), "\n",
  file.path(table_dir, "02_cluster_key_gene_summary_wide.csv"), "\n",
  file.path(table_dir, "03_CD8b_candidate_ranking.csv"), "\n",
  file.path(plot_dir, "03_CD8b_candidate_ranking.pdf"), "\n",
  file.path(table_dir, "04_top30_pairwise_discriminating_genes.csv"), "\n",
  "===================================================="
)

message("CD8b candidate review finished: ", Sys.time())
quit(save = "no", status = 0)
