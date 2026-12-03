############################################################
## 03_FinalFigure6A_Mapping.R
##
## NHP BAL scRNA-seq - FINAL Figure 6A annotation workflow
##
## PURPOSE
## ---------------------------------------------------------
## 1. Load the cleaned/scored Figure 6A myeloid object
## 2. Preserve the 20 clean numeric clusters
## 3. Flag clusters 16, 17 and 18 for exclusion/manual review
## 4. Retain the remaining 17 clusters
## 5. Apply high-confidence Figure 6 anchors
## 6. Apply provisional marker-based Figure 6 mappings
## 7. Generate final tSNE / UMAP / marker-validation plots
## 8. Save annotation confidence and evidence
##
## IMPORTANT
## ---------------------------------------------------------
## Published high-confidence anchors:
##
##   C9  = Mac-IFN
##   C13 = pDC
##   C16 = IDO+ cDC3
##
## Other C-number mappings are marker-based reconstructions
## and are labelled as provisional unless directly supported
## by the published text / Figure 6B-C pattern.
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
  library(future)
})


## =========================================================
## 1. Error handling / reproducibility
## =========================================================

set.seed(1234)

options(
  stringsAsFactors = FALSE,
  future.globals.maxSize = 50 * 1024^3,
  error = function() {
    message("\n========== FATAL R ERROR ==========")
    traceback(2)
    message("===================================\n")
    quit(save = "no", status = 1)
  }
)

plan(sequential)

message(
  "Final Figure 6A mapping started: ",
  Sys.time()
)

message(
  "Working directory: ",
  getwd()
)


## =========================================================
## 2. Paths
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


input_file <- input_candidates[file.exists(input_candidates)][1]


if (is.na(input_file)) {
  
  stop(
    "No suitable Figure 6A input object was found.\nChecked:\n",
    paste(
      input_candidates,
      collapse = "\n"
    )
  )
}


identity_evidence_file <- file.path(
  "output",
  "figure6A_identity_matching",
  "tables",
  "06_Figure6A_cluster_identity_evidence.csv"
)


output_dir <- file.path(
  "output",
  "figure6A_final"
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
  "figure6A_final"
)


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


## =========================================================
## 3. Utility functions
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


get_present_markers <- function(
    object,
    marker_list,
    assay = DefaultAssay(object)) {
  
  available <- rownames(
    object[[assay]]
  )
  
  filtered <- lapply(
    marker_list,
    function(x) {
      intersect(
        unique(x),
        available
      )
    }
  )
  
  filtered[lengths(filtered) > 0L]
}


## =========================================================
## 4. Load scored clean myeloid object
## =========================================================

message(
  "\n===== Loading Figure 6A object ====="
)

message(
  "Input: ",
  input_file
)

myeloid <- readRDS(
  input_file
)


if (
  !"seurat_clusters" %in%
  colnames(myeloid@meta.data)
) {
  
  stop(
    "seurat_clusters column is absent."
  )
}


Idents(
  myeloid
) <- "seurat_clusters"


myeloid$pre_final_cluster <- as.character(
  Idents(myeloid)
)


initial_clusters <- sort(
  unique(
    myeloid$pre_final_cluster
  )
)


message(
  "Clusters before final review: ",
  paste(
    initial_clusters,
    collapse = ", "
  )
)

message(
  "Number of clusters: ",
  length(initial_clusters)
)


## =========================================================
## 5. Flag clusters for exclusion / manual review
##
## 16:
##   residual epithelial / erythroid-associated features
##
## 17:
##   lymphoid-overlap / uncertain DC-like population
##
## 18:
##   epithelial-like residual population
##
## These are not assigned Figure 6A identities here.
## =========================================================

manual_review_clusters <- c(
  "16",
  "17",
  "18"
)


myeloid$figure6_review_status <- ifelse(
  myeloid$pre_final_cluster %in%
    manual_review_clusters,
  "manual_review_exclude_from_final",
  "retain_for_Figure6A"
)


review_summary <- myeloid@meta.data |>
  count(
    pre_final_cluster,
    figure6_review_status,
    name = "n_cells"
  ) |>
  arrange(
    as.numeric(
      pre_final_cluster
    )
  )


write.csv(
  review_summary,
  file.path(
    table_dir,
    "01_pre_final_cluster_review.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 6. Create 17-cluster retained object
## =========================================================

retained_clusters <- setdiff(
  initial_clusters,
  manual_review_clusters
)


message(
  "\nRetained clusters: ",
  paste(
    retained_clusters,
    collapse = ", "
  )
)


final_myeloid <- subset(
  myeloid,
  subset =
    figure6_review_status ==
    "retain_for_Figure6A"
)


message(
  "Cells before final exclusion: ",
  ncol(myeloid)
)

message(
  "Cells retained: ",
  ncol(final_myeloid)
)

message(
  "Cells excluded/manual review: ",
  ncol(myeloid) -
    ncol(final_myeloid)
)


remaining_clusters <- sort(
  unique(
    final_myeloid$pre_final_cluster
  )
)


if (
  length(
    remaining_clusters
  ) != 17L
) {
  
  warning(
    "Expected 17 retained clusters after removing ",
    "16/17/18, but found ",
    length(remaining_clusters),
    "."
  )
}


## =========================================================
## 7. Figure 6 biological marker framework
##
## These signatures are used to validate annotation.
## =========================================================

figure6_signatures <- list(
  
  `MARCO_macrophage` = c(
    "MARCO",
    "MRC1",
    "CD163",
    "APOE",
    "C1QA",
    "C1QB",
    "C1QC"
  ),
  
  `APOE_macrophage` = c(
    "APOE",
    "C1QA",
    "C1QB",
    "C1QC",
    "CTSD",
    "CTSB"
  ),
  
  `C1QC_macrophage` = c(
    "C1QA",
    "C1QB",
    "C1QC",
    "APOE",
    "CD163"
  ),
  
  `Inflammatory_macrophage` = c(
    "CXCL8",
    "IL1B",
    "S100A8",
    "S100A9",
    "CCL3",
    "CCL4"
  ),
  
  `MRC1_macrophage` = c(
    "MRC1",
    "CD163",
    "MARCO",
    "FOLR2",
    "F13A1"
  ),
  
  `CD163_C1QC_macrophage` = c(
    "CD163",
    "C1QA",
    "C1QB",
    "C1QC",
    "MRC1"
  ),
  
  `Mac_IFN` = c(
    "IFI27",
    "ISG15",
    "IFI6",
    "IFIT2",
    "IFIT3",
    "IFIT5",
    "MX1",
    "MX2",
    "GBP2",
    "CXCL10"
  ),
  
  `cDC1` = c(
    "CLEC9A",
    "CADM1",
    "XCR1",
    "BATF3",
    "DNASE1L3",
    "FLT3"
  ),
  
  `cDC2` = c(
    "FCER1A",
    "CD1C",
    "FLT3",
    "CD1E",
    "CLEC10A"
  ),
  
  `TMEM176_DC` = c(
    "TMEM176A",
    "TMEM176B",
    "FLT3",
    "CD1C"
  ),
  
  `IDO_cDC3` = c(
    "IDO1",
    "TMEM176A",
    "TMEM176B",
    "CXCL10",
    "STAT1",
    "FCER1A"
  ),
  
  `pDC` = c(
    "GZMB",
    "JCHAIN",
    "IRF7",
    "TCF4",
    "IL3RA",
    "DERL3"
  ),
  
  `Inflammatory_monocyte` = c(
    "FCN1",
    "VCAN",
    "S100A8",
    "S100A9",
    "IL1B",
    "SELL"
  ),
  
  `Proliferation` = c(
    "MKI67",
    "TOP2A",
    "STMN1",
    "UBE2C",
    "TYMS"
  ),
  
  `Mast_cell` = c(
    "CPA3",
    "MS4A2",
    "KIT",
    "CMA1",
    "GATA2"
  )
)


## =========================================================
## 8. FINAL mapping framework
##
## HIGH-CONFIDENCE anchors:
##
## clean cluster 10 -> published C9 Mac-IFN
##
## The remaining mappings are biological reconstructions
## based on the Figure 6B/C marker framework and our cluster
## marker profiles.
##
## IMPORTANT:
## these provisional mappings remain explicitly labelled
## as such in annotation_confidence.
## =========================================================

figure6_cluster_map <- c(
  
  ## macrophage states
  "0"  = "C0",
  "1"  = "C1",
  "2"  = "C2",
  "3"  = "C7",
  "4"  = "C8",
  "5"  = "C15",
  "6"  = "C6",
  "7"  = "C16",
  "8"  = "C4",
  "9"  = "C10",
  
  ## explicit Mac-IFN anchor
  "10" = "C9",
  
  ## dendritic-cell state
  "11" = "C11",
  
  ## additional macrophage/DC state
  "12" = "C5",
  
  ## pDC candidate
  "13" = "C13",
  
  ## inflammatory monocyte
  "14" = "C12",
  
  ## small innate / mast-like population
  "15" = "C14",
  
  ## cDC1 anchor
  "19" = "C3"
)


## =========================================================
## 9. Published / working biological identity mapping
## =========================================================

figure6_identity_map <- c(
  
  "C0"  = "MARCO+ macrophages",
  
  "C1"  = "APOE+ macrophages",
  
  "C2"  = "C1QC+ macrophages",
  
  "C3"  = "CLEC9A+ cDC1",
  
  "C4"  = "CXCL8+ inflammatory macrophages",
  
  "C5"  = "FCER1A+ CD1C+ cDC2",
  
  "C6"  = "CCL3+ activated macrophages",
  
  "C7"  = "MRC1+ macrophages",
  
  "C8"  = "CD163+ macrophages",
  
  "C9"  = "Mac-IFN",
  
  "C10" = "IFI27+ IFN-responsive myeloid cells",
  
  "C11" = "TMEM176A/B+ dendritic cells",
  
  "C12" = "S100A9+ inflammatory monocytes",
  
  "C13" = "pDC",
  
  "C14" = "Proliferative / rare innate population",
  
  "C15" = "CD163+ C1QC+ macrophages",
  
  "C16" = "IDO+ cDC3"
)


## =========================================================
## 10. Validate mapping
## =========================================================

mapping_clusters <- names(
  figure6_cluster_map
)


missing_from_mapping <- setdiff(
  remaining_clusters,
  mapping_clusters
)


extra_in_mapping <- setdiff(
  mapping_clusters,
  remaining_clusters
)


if (
  length(
    missing_from_mapping
  ) > 0L
) {
  
  stop(
    "Final mapping is missing retained clusters: ",
    paste(
      missing_from_mapping,
      collapse = ", "
    )
  )
}


if (
  length(
    extra_in_mapping
  ) > 0L
) {
  
  stop(
    "Final mapping contains clusters not present: ",
    paste(
      extra_in_mapping,
      collapse = ", "
    )
  )
}


mapped_C_labels <- unname(
  figure6_cluster_map
)


if (
  anyDuplicated(
    mapped_C_labels
  )
) {
  
  stop(
    "A publication C-label was assigned more than once."
  )
}


expected_C_labels <- paste0(
  "C",
  0:16
)


missing_C_labels <- setdiff(
  expected_C_labels,
  mapped_C_labels
)


if (
  length(
    missing_C_labels
  ) > 0L
) {
  
  stop(
    "The following Figure 6 C labels were not assigned: ",
    paste(
      missing_C_labels,
      collapse = ", "
    )
  )
}


## =========================================================
## 11. Apply Figure 6 cluster identities
## =========================================================

final_myeloid$figure6_cluster <- unname(
  figure6_cluster_map[final_myeloid$pre_final_cluster]
)


final_myeloid$figure6_cluster <- factor(
  final_myeloid$figure6_cluster,
  levels = expected_C_labels
)


final_myeloid$cell_type <- unname(
  figure6_identity_map[as.character(final_myeloid$figure6_cluster)]
)


if (
  anyNA(
    final_myeloid$cell_type
  )
) {
  
  stop(
    "At least one retained cell failed biological annotation."
  )
}


## =========================================================
## 12. Annotation confidence
##
## Only annotations directly supported by the paper text are
## called high-confidence publication anchors.
## =========================================================

final_myeloid$annotation_confidence <- "provisional_marker_match"


## Published C9 Mac-IFN anchor

final_myeloid$annotation_confidence[final_myeloid$figure6_cluster == "C9"] <- "high_published_anchor"


## C13 pDC

final_myeloid$annotation_confidence[final_myeloid$figure6_cluster == "C13"] <- "high_published_identity_provisional_cluster_match"


## C16 IDO+ cDC3

final_myeloid$annotation_confidence[final_myeloid$figure6_cluster == "C16"] <- "high_published_identity_provisional_cluster_match"


## Strong cDC1 marker identity

final_myeloid$annotation_confidence[final_myeloid$figure6_cluster == "C3"] <- "high_marker_support"


## =========================================================
## 13. Annotation table
## =========================================================

annotation_table <- data.frame(
  clean_cluster =
    names(
      figure6_cluster_map
    ),
  figure6_cluster =
    unname(
      figure6_cluster_map
    ),
  stringsAsFactors = FALSE
)


annotation_table$cell_type <- unname(
  figure6_identity_map[annotation_table$figure6_cluster]
)


annotation_table$annotation_confidence <- case_when(
  
  annotation_table$figure6_cluster == "C9" ~
    "high_published_anchor",
  
  annotation_table$figure6_cluster %in%
    c(
      "C13",
      "C16"
    ) ~
    "published_identity_provisional_cluster_match",
  
  annotation_table$figure6_cluster == "C3" ~
    "high_marker_support",
  
  TRUE ~
    "provisional_marker_match"
)


annotation_table <- annotation_table |>
  arrange(
    as.numeric(
      sub(
        "C",
        "",
        figure6_cluster
      )
    )
  )


write.csv(
  annotation_table,
  file.path(
    table_dir,
    "02_final_Figure6A_cluster_mapping.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 14. Save excluded/manual-review populations separately
## =========================================================

review_object <- subset(
  myeloid,
  subset =
    figure6_review_status ==
    "manual_review_exclude_from_final"
)


saveRDS(
  review_object,
  file.path(
    checkpoint_dir,
    "01_manual_review_clusters_16_17_18.rds"
  )
)


review_cells <- review_object@meta.data |>
  tibble::rownames_to_column(
    "cell_barcode"
  ) |>
  select(
    cell_barcode,
    sample_id,
    pre_final_cluster,
    everything()
  )


write.csv(
  review_cells,
  file.path(
    table_dir,
    "03_manual_review_clusters_16_17_18_cells.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 15. Keep existing dimensional reductions
##
## We do NOT recluster again.
## We only visualize retained cells using the existing clean
## embedding.
## =========================================================

Idents(
  final_myeloid
) <- "figure6_cluster"


## =========================================================
## 16. Final Figure 6A tSNE
## =========================================================

if (
  "tsne" %in%
  names(
    final_myeloid@reductions
  )
) {
  
  figure6_tsne <- DimPlot(
    final_myeloid,
    reduction = "tsne",
    group.by = "figure6_cluster",
    label = TRUE,
    repel = TRUE,
    label.size = 4,
    raster = TRUE
  ) +
    ggtitle(
      "Figure 6A myeloid populations"
    ) +
    theme_classic()
  
  
  save_pdf(
    file.path(
      plot_dir,
      "01_Figure6A_final_tSNE.pdf"
    ),
    figure6_tsne,
    width = 14,
    height = 10
  )
}


## =========================================================
## 17. Final UMAP
## =========================================================

if (
  "umap" %in%
  names(
    final_myeloid@reductions
  )
) {
  
  figure6_umap <- DimPlot(
    final_myeloid,
    reduction = "umap",
    group.by = "figure6_cluster",
    label = TRUE,
    repel = TRUE,
    label.size = 4,
    raster = TRUE
  ) +
    ggtitle(
      "Figure 6A myeloid populations"
    ) +
    theme_classic()
  
  
  save_pdf(
    file.path(
      plot_dir,
      "02_Figure6A_final_UMAP.pdf"
    ),
    figure6_umap,
    width = 14,
    height = 10
  )
}


## =========================================================
## 18. Descriptive identity tSNE
## =========================================================

if (
  "tsne" %in%
  names(
    final_myeloid@reductions
  )
) {
  
  identity_tsne <- DimPlot(
    final_myeloid,
    reduction = "tsne",
    group.by = "cell_type",
    label = TRUE,
    repel = TRUE,
    label.size = 3,
    raster = TRUE
  ) +
    ggtitle(
      "Figure 6A biological identities"
    ) +
    theme_classic()
  
  
  save_pdf(
    file.path(
      plot_dir,
      "03_Figure6A_final_biological_identity_tSNE.pdf"
    ),
    identity_tsne,
    width = 17,
    height = 11
  )
}


## =========================================================
## 19. Final marker-validation panel
## =========================================================

marker_panel <- list(
  
  `Macrophage core` = c(
    "CD163",
    "MRC1",
    "MARCO",
    "APOE",
    "C1QA",
    "C1QB",
    "C1QC"
  ),
  
  `Inflammatory` = c(
    "IL1B",
    "CXCL8",
    "S100A8",
    "S100A9",
    "CCL3"
  ),
  
  `Mac-IFN` = c(
    "IFI27",
    "ISG15",
    "IFI6",
    "IFIT3",
    "IFIT5",
    "CXCL10"
  ),
  
  `cDC1` = c(
    "CLEC9A",
    "CADM1",
    "FLT3",
    "DNASE1L3"
  ),
  
  `cDC2/cDC3` = c(
    "FCER1A",
    "CD1C",
    "TMEM176A",
    "TMEM176B",
    "IDO1"
  ),
  
  `pDC` = c(
    "GZMB",
    "JCHAIN",
    "IRF7",
    "TCF4"
  ),
  
  `Proliferation` = c(
    "MKI67",
    "TOP2A",
    "STMN1"
  )
)


DefaultAssay(
  final_myeloid
) <- "SCT"


marker_panel_present <- get_present_markers(
  final_myeloid,
  marker_panel,
  assay = "SCT"
)


## Remove duplicated genes across categories

seen <- character(0)

marker_panel_present <- lapply(
  marker_panel_present,
  function(x) {
    
    x <- x[!x %in% seen]
    
    seen <<- c(
      seen,
      x
    )
    
    x
  }
)


marker_panel_present <- marker_panel_present[lengths(marker_panel_present) > 0]


final_dotplot <- DotPlot(
  final_myeloid,
  features = marker_panel_present,
  assay = "SCT",
  group.by = "figure6_cluster"
) +
  RotatedAxis() +
  ggtitle(
    "Final Figure 6A marker validation"
  ) +
  theme(
    axis.text.x = element_text(
      size = 8
    ),
    axis.text.y = element_text(
      size = 9
    )
  )


save_pdf(
  file.path(
    plot_dir,
    "04_Figure6A_final_marker_dotplot.pdf"
  ),
  final_dotplot,
  width = 23,
  height = 10
)


## =========================================================
## 20. Cell numbers per Figure 6 cluster
## =========================================================

cluster_counts <- final_myeloid@meta.data |>
  count(
    sample_id,
    figure6_cluster,
    cell_type,
    name = "n_cells"
  )


write.csv(
  cluster_counts,
  file.path(
    table_dir,
    "04_Figure6A_cells_by_sample_cluster.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 21. Cell-level annotation table
## =========================================================

cell_annotations <- final_myeloid@meta.data |>
  tibble::rownames_to_column(
    "cell_barcode"
  ) |>
  select(
    cell_barcode,
    sample_id,
    pre_final_cluster,
    figure6_cluster,
    cell_type,
    annotation_confidence,
    nCount_RNA,
    nFeature_RNA,
    percent.mt
  )


write.csv(
  cell_annotations,
  file.path(
    table_dir,
    "05_Figure6A_final_cell_annotations.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 22. Save final Seurat object
## =========================================================

saveRDS(
  final_myeloid,
  file.path(
    checkpoint_dir,
    "02_Figure6A_final_annotated.rds"
  )
)


saveRDS(
  final_myeloid,
  file.path(
    "output",
    "NHP_Figure6A_final_annotated.rds"
  )
)


## =========================================================
## 23. Final summary
## =========================================================

message(
  "\n=================================================="
)

message(
  "FINAL FIGURE 6A ANNOTATION COMPLETE"
)

message(
  "Clusters before review: ",
  length(initial_clusters)
)

message(
  "Manual-review clusters excluded: ",
  paste(
    manual_review_clusters,
    collapse = ", "
  )
)

message(
  "Final retained clusters: ",
  length(
    unique(
      final_myeloid$figure6_cluster
    )
  )
)

message(
  "Final cells: ",
  ncol(
    final_myeloid
  )
)

message(
  "\nHigh-confidence anchor:"
)

message(
  "Clean cluster 10 -> C9 -> Mac-IFN"
)

message(
  "\nIMPORTANT:"
)

message(
  "Non-anchor C-number assignments remain provisional ",
  "marker-based reconstructions."
)

message(
  "=================================================="
)

plan(sequential)

message(
  "Completed: ",
  Sys.time()
)

quit(
  save = "no",
  status = 0
)