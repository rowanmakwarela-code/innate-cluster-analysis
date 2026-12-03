
#---------- Script will perform following -----------------#
# loads the lymphocyte-clustered Seurat object;
# reads your marker CSV;
# exports the top markers for every cluster;
# calculates curated lineage/state scores;
# generates an expanded annotation dot plot;
# flags likely myeloid or epithelial contamination;
# creates an annotation worksheet with provisional identities and confidence;
# leaves uncertain conventional T-cell clusters for manual review.

############################################################
## Figure 4A: annotation support for 16 numeric clusters
############################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(patchwork)
  library(tibble)
})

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

message("Annotation script started: ", Sys.time())
message("Working directory: ", getwd())

## 1. Paths
lymphoid_object_file <- file.path(
  "checkpoints", "figure4A", "06_lymphoid_clustered.rds"
)

marker_file <- file.path(
  "output", "plots", "figure4A",
  "12_lymphocyte_cluster_markers.csv"
)

annotation_dir <- file.path(
  "output", "annotation", "figure4A"
)

dir.create(annotation_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(lymphoid_object_file)) {
  stop("Lymphocyte Seurat checkpoint not found: ", lymphoid_object_file)
}

if (!file.exists(marker_file)) {
  stop("Lymphocyte marker CSV not found: ", marker_file)
}

## 2. Load inputs
lymphoid <- readRDS(lymphoid_object_file)
DefaultAssay(lymphoid) <- "SCT"

if (!("seurat_clusters" %in% colnames(lymphoid@meta.data))) {
  stop("The Seurat object does not contain seurat_clusters metadata.")
}

cluster_markers <- read.csv(
  marker_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_marker_columns <- c(
  "cluster", "gene", "avg_log2FC",
  "pct.1", "pct.2", "p_val_adj"
)

missing_columns <- setdiff(
  required_marker_columns,
  colnames(cluster_markers)
)

if (length(missing_columns) > 0L) {
  stop(
    "Marker table is missing columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

cluster_markers$cluster <- as.character(cluster_markers$cluster)
cluster_markers$gene <- as.character(cluster_markers$gene)

cluster_numbers <- suppressWarnings(
  as.integer(unique(cluster_markers$cluster))
)

if (anyNA(cluster_numbers)) {
  stop("At least one marker-table cluster label is not an integer.")
}

observed_clusters <- as.character(sort(cluster_numbers))

message(
  "Clusters detected: ",
  paste(observed_clusters, collapse = ", ")
)

object_clusters <- unique(as.character(lymphoid$seurat_clusters))

clusters_missing_from_object <- setdiff(
  observed_clusters,
  object_clusters
)

if (length(clusters_missing_from_object) > 0L) {
  stop(
    "Marker-table clusters absent from the Seurat object: ",
    paste(clusters_missing_from_object, collapse = ", ")
  )
}

lymphoid$seurat_clusters <- factor(
  as.character(lymphoid$seurat_clusters),
  levels = observed_clusters
)

Idents(lymphoid) <- "seurat_clusters"

## 3. Export top markers
top_markers_by_cluster <- cluster_markers |>
  filter(
    !is.na(avg_log2FC),
    avg_log2FC > 0,
    pct.1 >= 0.10
  ) |>
  mutate(cluster_order = as.integer(cluster)) |>
  arrange(cluster_order, desc(avg_log2FC), p_val_adj) |>
  group_by(cluster) |>
  slice_head(n = 30) |>
  ungroup() |>
  select(-cluster_order)

write.csv(
  top_markers_by_cluster,
  file.path(annotation_dir, "top30_markers_per_cluster.csv"),
  row.names = FALSE
)

top10_summary <- top_markers_by_cluster |>
  group_by(cluster) |>
  slice_head(n = 10) |>
  summarise(
    top_genes = paste(gene, collapse = ", "),
    .groups = "drop"
  ) |>
  mutate(cluster_order = as.integer(cluster)) |>
  arrange(cluster_order) |>
  select(-cluster_order)

write.csv(
  top10_summary,
  file.path(annotation_dir, "top10_marker_summary.csv"),
  row.names = FALSE
)

## 4. Curated annotation markers
annotation_markers <- list(
  `Pan-T` = c(
    "CD3D", "CD3E", "CD3G", "TRAC",
    "CD247", "CD2", "LCK", "ZAP70"
  ),
  `CD4-memory` = c(
    "CD4", "IL7R", "LTB", "KLRB1",
    "HOPX", "S100A4", "MAL"
  ),
  `Regulatory-T` = c(
    "FOXP3", "IL2RA", "CTLA4", "TIGIT",
    "TNFRSF4", "TNFRSF18", "IKZF2"
  ),
  `CD8-cytotoxic` = c(
    "CD8A", "CD8B", "GZMA", "GZMK",
    "NKG7", "PRF1"
  ),
  `NK-cytotoxic` = c(
    "NKG7", "KLRD1", "GNLY", "PRF1",
    "GZMB", "KLRK1", "KLRC2"
  ),
  `Gamma-delta-T` = c(
    "TRDC", "TRGC1", "TRGC2", "KLRD1", "KLRK1"
  ),
  `B-cell` = c(
    "MS4A1", "CD19", "CD79A", "CD79B",
    "BANK1", "BLK", "IGHM", "HLA-DOB"
  ),
  `Proliferation` = c(
    "MKI67", "TOP2A", "STMN1", "UBE2C",
    "RRM2", "KIF11", "DLGAP5"
  ),
  `IFN-response` = c(
    "ISG15", "IFI6", "IFI27", "IFIT3",
    "IFIT5", "MX1", "MX2", "OAS2", "HERC5"
  ),
  `Myeloid-contamination` = c(
    "LYZ", "LST1", "FCER1G", "TYROBP",
    "CTSS", "C1QA", "C1QB", "C1QC",
    "S100A8", "S100A9", "APOE", "APOC1"
  ),
  `Epithelial-contamination` = c(
    "EPCAM", "KRT8", "KRT18", "KRT19",
    "SCGB1A1", "SCGB3A1", "SFTPC", "VMO1"
  ),
  `Mitochondrial-stress` = c(
    "MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4",
    "MT-ND5", "MT-CO1", "MT-CO2", "MT-CO3"
  )
)

## 5. Keep present markers and remove duplicates
available_features <- rownames(lymphoid[["SCT"]])

annotation_markers_present <- lapply(
  annotation_markers,
  function(marker_vector) {
    intersect(marker_vector, available_features)
  }
)

annotation_markers_present <- annotation_markers_present[
  lengths(annotation_markers_present) > 0L
]

remove_duplicated_markers <- function(marker_list) {
  genes_seen <- character(0)
  
  cleaned_list <- lapply(
    marker_list,
    function(marker_vector) {
      marker_vector <- unique(marker_vector)
      
      unique_genes <- marker_vector[
        !marker_vector %in% genes_seen
      ]
      
      genes_seen <<- c(genes_seen, unique_genes)
      unique_genes
    }
  )
  
  cleaned_list[lengths(cleaned_list) > 0L]
}

annotation_markers_present <- remove_duplicated_markers(
  annotation_markers_present
)

flattened_markers <- unlist(
  annotation_markers_present,
  use.names = FALSE
)

if (anyDuplicated(flattened_markers)) {
  duplicated_genes <- unique(
    flattened_markers[duplicated(flattened_markers)]
  )
  
  stop(
    "Duplicated genes remain in the DotPlot marker panel: ",
    paste(duplicated_genes, collapse = ", ")
  )
}

missing_annotation_markers <- setdiff(
  unique(unlist(annotation_markers, use.names = FALSE)),
  available_features
)

writeLines(
  missing_annotation_markers,
  file.path(annotation_dir, "annotation_markers_not_found.txt")
)

marker_membership <- data.frame(
  marker_program = rep(
    names(annotation_markers_present),
    lengths(annotation_markers_present)
  ),
  gene = unlist(annotation_markers_present, use.names = FALSE),
  stringsAsFactors = FALSE
)

write.csv(
  marker_membership,
  file.path(annotation_dir, "annotation_marker_panel_used.csv"),
  row.names = FALSE
)

## 6. Expanded annotation dot plot
annotation_dotplot <- DotPlot(
  object = lymphoid,
  features = annotation_markers_present,
  assay = "SCT",
  group.by = "seurat_clusters",
  dot.scale = 6
) +
  RotatedAxis() +
  labs(
    title = "Lymphocyte-cluster annotation panel",
    x = "Marker gene",
    y = "Numeric Seurat cluster"
  ) +
  theme(
    axis.text.x = element_text(
      angle = 60,
      hjust = 1,
      vjust = 1
    )
  )

ggsave(
  filename = file.path(
    annotation_dir,
    "01_expanded_annotation_dotplot.pdf"
  ),
  plot = annotation_dotplot,
  width = 24,
  height = 11,
  device = cairo_pdf,
  limitsize = FALSE
)

## 7. Calculate module scores
score_object <- lymphoid
score_column_map <- character(0)

for (score_name in names(annotation_markers_present)) {
  score_prefix <- paste0(
    "score_",
    gsub("[^A-Za-z0-9]+", "_", score_name),
    "_"
  )
  
  before_columns <- colnames(score_object@meta.data)
  
  score_object <- AddModuleScore(
    object = score_object,
    features = list(annotation_markers_present[[score_name]]),
    assay = "SCT",
    name = score_prefix,
    seed = 1234,
    search = FALSE
  )
  
  new_columns <- setdiff(
    colnames(score_object@meta.data),
    before_columns
  )
  
  if (length(new_columns) != 1L) {
    stop(
      "Expected one module-score column for ",
      score_name,
      " but found ",
      length(new_columns),
      "."
    )
  }
  
  score_column_map[new_columns] <- score_name
}

score_columns <- names(score_column_map)

## 8. Cluster-level module scores
score_metadata <- score_object@meta.data |>
  rownames_to_column("cell_barcode") |>
  select(
    cell_barcode,
    seurat_clusters,
    all_of(score_columns)
  )

cluster_score_summary <- score_metadata |>
  mutate(
    seurat_clusters = as.character(seurat_clusters)
  ) |>
  group_by(seurat_clusters) |>
  summarise(
    across(
      all_of(score_columns),
      ~ mean(.x, na.rm = TRUE)
    ),
    n_cells = n(),
    .groups = "drop"
  ) |>
  mutate(cluster_order = as.integer(seurat_clusters)) |>
  arrange(cluster_order) |>
  select(-cluster_order)

write.csv(
  cluster_score_summary,
  file.path(annotation_dir, "02_cluster_module_score_summary.csv"),
  row.names = FALSE
)

## 9. Module-score heat map
score_long <- cluster_score_summary |>
  pivot_longer(
    cols = all_of(score_columns),
    names_to = "score_column",
    values_to = "mean_score"
  ) |>
  mutate(
    marker_program = unname(score_column_map[score_column]),
    seurat_clusters = factor(
      seurat_clusters,
      levels = observed_clusters
    )
  )

score_heatmap <- ggplot(
  score_long,
  aes(
    x = marker_program,
    y = seurat_clusters,
    fill = mean_score
  )
) +
  geom_tile() +
  labs(
    title = "Mean marker-program scores by cluster",
    x = "Marker program",
    y = "Numeric Seurat cluster",
    fill = "Mean score"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1),
    panel.grid = element_blank()
  )

ggsave(
  filename = file.path(
    annotation_dir,
    "03_cluster_module_score_heatmap.pdf"
  ),
  plot = score_heatmap,
  width = 14,
  height = 8,
  device = cairo_pdf
)

## 10. Provisional manual curation
if (!identical(observed_clusters, as.character(0:15))) {
  stop(
    "The provisional table expects clusters 0-15, but observed: ",
    paste(observed_clusters, collapse = ", ")
  )
}

provisional_annotation <- data.frame(
  cluster = as.character(0:15),
  
  provisional_identity = c(
    "CD4-like memory T cell",
    "Myeloid-like contaminant",
    "Macrophage contaminant",
    "T/NK-like; review",
    "Inflammatory contaminant",
    "T-cell state; review",
    "Epithelial contaminant",
    "Mitochondrial-stress cells",
    "B cells",
    "Activated T cells; review",
    "Proliferative T cells",
    "Gamma-delta/NK-like T cells",
    "Myeloid contaminant",
    "IFN-responsive cells",
    "Mitochondrial/stress cells",
    "Regulatory/activated CD4 T"
  ),
  
  confidence = c(
    "moderate", "high", "high", "low",
    "high", "low", "high", "moderate",
    "high", "moderate", "high", "high",
    "high", "high", "moderate", "high"
  ),
  
  proposed_action = c(
    "Retain", "Exclude", "Exclude", "Retain and review",
    "Exclude", "Retain and review", "Exclude", "Review QC",
    "Retain", "Retain and review", "Retain", "Retain",
    "Exclude", "Retain", "Review QC", "Retain"
  ),
  
  stringsAsFactors = FALSE
)

## 11. Annotation worksheet
annotation_worksheet <- provisional_annotation |>
  left_join(top10_summary, by = "cluster") |>
  left_join(
    cluster_score_summary,
    by = c("cluster" = "seurat_clusters")
  )

write.csv(
  annotation_worksheet,
  file.path(annotation_dir, "04_cluster_annotation_worksheet.csv"),
  row.names = FALSE
)

## 12. Add provisional labels to object copy
provisional_map <- setNames(
  provisional_annotation$provisional_identity,
  provisional_annotation$cluster
)

action_map <- setNames(
  provisional_annotation$proposed_action,
  provisional_annotation$cluster
)

confidence_map <- setNames(
  provisional_annotation$confidence,
  provisional_annotation$cluster
)

cluster_character <- as.character(score_object$seurat_clusters)

score_object$provisional_identity <- unname(
  provisional_map[cluster_character]
)

score_object$proposed_action <- unname(
  action_map[cluster_character]
)

score_object$annotation_confidence <- unname(
  confidence_map[cluster_character]
)

if (
  anyNA(score_object$provisional_identity) ||
  anyNA(score_object$proposed_action) ||
  anyNA(score_object$annotation_confidence)
) {
  stop(
    "At least one cluster could not be matched to the provisional annotation."
  )
}

## 13. Provisional plots
provisional_umap <- DimPlot(
  object = score_object,
  reduction = "umap",
  group.by = "provisional_identity",
  label = TRUE,
  repel = TRUE,
  raster = TRUE
) +
  labs(title = "Provisional biological interpretation") +
  NoLegend()

provisional_tsne <- DimPlot(
  object = score_object,
  reduction = "tsne",
  group.by = "provisional_identity",
  label = TRUE,
  repel = TRUE,
  raster = TRUE
) +
  labs(title = "Provisional biological interpretation") +
  NoLegend()

ggsave(
  filename = file.path(
    annotation_dir,
    "05_provisional_annotation_UMAP.pdf"
  ),
  plot = provisional_umap,
  width = 13,
  height = 10,
  device = cairo_pdf
)

ggsave(
  filename = file.path(
    annotation_dir,
    "06_provisional_annotation_tSNE.pdf"
  ),
  plot = provisional_tsne,
  width = 13,
  height = 10,
  device = cairo_pdf
)

## 14. Save annotation-support outputs
saveRDS(
  score_object,
  file.path(
    annotation_dir,
    "lymphoid_annotation_support_object.rds"
  ),
  compress = FALSE
)

annotation_metadata <- score_object@meta.data |>
  rownames_to_column("cell_barcode")

write.csv(
  annotation_metadata,
  file.path(
    annotation_dir,
    "lymphoid_annotation_support_metadata.csv"
  ),
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(annotation_dir, "annotation_sessionInfo.txt")
)

message(
  "Annotation-support outputs written to: ",
  annotation_dir
)

message(
  "Annotation script completed successfully: ",
  Sys.time()
)

quit(save = "no", status = 0)
