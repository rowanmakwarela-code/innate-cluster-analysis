############################################################
## 05_Figure6_DiscriminatingGenes.R
##
## NHP BAL scRNA-seq
## Figure 6A - discriminating genes for final cluster mapping
##
## PURPOSE
## ---------------------------------------------------------
## 1. Load the cleaned 20-cluster innate/myeloid object
## 2. Exclude clusters 16, 17, 18 from the PRIMARY analysis
## 3. Preserve clean numeric cluster identities
## 4. Recalculate cluster-vs-all marker genes using the
##    same basic marker criteria described for the paper:
##
##       only.pos        = TRUE
##       min.pct         = 0.25
##       logfc.threshold = 0.25
##
## 5. Rank cluster-specific discriminating genes
## 6. Calculate specificity metrics
## 7. Produce top-10/top-20/top-30 tables
## 8. Generate a discriminating-marker heatmap/dotplot
## 9. Preserve established paper anchors:
##
##       clean 19 -> C3
##       clean 10 -> C9
##       clean 11 -> C11
##       clean 14 -> C12
##       clean 7  -> C14
##
## IMPORTANT
## ---------------------------------------------------------
## This script DOES NOT force the remaining clean clusters
## into C0-C16.
##
## Its purpose is to identify the genes that actually
## distinguish OUR remaining populations so they can be
## matched against Figure 6B/C without circular annotation.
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
## 1. Reproducibility / error handling
## =========================================================

set.seed(1234)

options(
  stringsAsFactors = FALSE,
  future.globals.maxSize = 50 * 1024^3,
  error = function() {
    
    message("\n========== FATAL R ERROR ==========")
    
    traceback(2)
    
    message("===================================\n")
    
    quit(
      save = "no",
      status = 1
    )
  }
)


## Marker testing can otherwise export a very large Seurat
## object to workers.
plan(sequential)


message(
  "Figure 6 discriminating-gene analysis started: ",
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


input_file <- input_candidates[
  file.exists(input_candidates)
][1]


if (is.na(input_file)) {
  
  stop(
    "Could not find a cleaned Figure 6A object.\nChecked:\n",
    paste(
      input_candidates,
      collapse = "\n"
    )
  )
}


output_dir <- file.path(
  "output",
  "figure6A_discriminating_genes"
)

table_dir <- file.path(
  output_dir,
  "tables"
)

plot_dir <- file.path(
  output_dir,
  "plots"
)

checkpoint_dir <- file.path(
  "checkpoints",
  "figure6A_discriminating_genes"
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


safe_numeric_cluster <- function(x) {
  
  suppressWarnings(
    as.numeric(
      as.character(x)
    )
  )
}


## =========================================================
## 4. Load clean object
## =========================================================

message(
  "\n===== Loading cleaned myeloid object ====="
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


myeloid$clean_cluster <- as.character(
  Idents(myeloid)
)


all_clusters <- sort(
  unique(
    myeloid$clean_cluster
  )
)


message(
  "All clean clusters: ",
  paste(
    all_clusters,
    collapse = ", "
  )
)


## =========================================================
## 5. Define retained and review populations
## =========================================================

review_clusters <- c(
  "16",
  "17",
  "18"
)


retained_clusters <- setdiff(
  all_clusters,
  review_clusters
)


message(
  "Primary retained clusters: ",
  paste(
    retained_clusters,
    collapse = ", "
  )
)


message(
  "Held-out review clusters: ",
  paste(
    review_clusters,
    collapse = ", "
  )
)


## =========================================================
## 6. Subset PRIMARY 17-cluster object
## =========================================================

primary <- subset(
  myeloid,
  subset =
    clean_cluster %in%
    retained_clusters
)


Idents(
  primary
) <- "clean_cluster"


message(
  "Primary cells: ",
  ncol(primary)
)

message(
  "Primary clusters: ",
  length(
    levels(
      Idents(primary)
    )
  )
)


## =========================================================
## 7. Prepare RNA assay
##
## We deliberately use RNA rather than SCT for this
## biological marker-discovery stage.
## =========================================================

DefaultAssay(
  primary
) <- "RNA"


## Join Seurat v5 RNA layers.

primary <- JoinLayers(
  primary,
  assay = "RNA"
)


## Ensure normalized RNA data exist.

primary <- NormalizeData(
  primary,
  assay = "RNA",
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)


## =========================================================
## 8. Calculate cluster-vs-all discriminating genes
##
## These settings reproduce the marker-testing thresholds
## reported in the Figure 6 legend.
##
## We use Wilcoxon because that is the method reported by
## the paper for cluster-specific marker identification.
## =========================================================

message(
  "\n===== Finding discriminating genes ====="
)

message(
  "only.pos = TRUE"
)

message(
  "min.pct = 0.25"
)

message(
  "logfc.threshold = 0.25"
)

message(
  "test.use = wilcox"
)


all_markers <- FindAllMarkers(
  
  object = primary,
  
  assay = "RNA",
  
  only.pos = TRUE,
  
  min.pct = 0.25,
  
  logfc.threshold = 0.25,
  
  test.use = "wilcox",
  
  return.thresh = 1,
  
  verbose = TRUE
)


if (
  nrow(all_markers) == 0L
) {
  
  stop(
    "FindAllMarkers returned no marker genes."
  )
}


all_markers$cluster <- as.character(
  all_markers$cluster
)


## =========================================================
## 9. Standardise fold-change column
## =========================================================

fc_col <- if (
  "avg_log2FC" %in%
  colnames(all_markers)
) {
  
  "avg_log2FC"
  
} else if (
  "avg_logFC" %in%
  colnames(all_markers)
) {
  
  "avg_logFC"
  
} else {
  
  stop(
    "Could not identify avg_log2FC or avg_logFC."
  )
}


message(
  "Fold-change column: ",
  fc_col
)


## =========================================================
## 10. Calculate additional specificity metrics
##
## pct.1 = fraction expressing gene in target cluster
## pct.2 = fraction expressing gene outside target cluster
##
## delta_pct gives a simple expression-specificity measure.
##
## discrimination_score combines:
##
##   logFC × expression difference
##
## and therefore favours genes that are BOTH:
##   - strongly upregulated
##   - preferentially expressed in the target cluster
## =========================================================

all_markers <- all_markers |>
  mutate(
    
    delta_pct =
      pct.1 - pct.2,
    
    expression_ratio =
      (pct.1 + 0.01) /
      (pct.2 + 0.01),
    
    discrimination_score =
      .data[[fc_col]] *
      pmax(
        delta_pct,
        0
      )
  )


## =========================================================
## 11. Save COMPLETE marker table
## =========================================================

all_markers <- all_markers |>
  arrange(
    safe_numeric_cluster(
      cluster
    ),
    desc(
      discrimination_score
    ),
    desc(
      .data[[fc_col]]
    )
  )


write.csv(
  all_markers,
  file.path(
    table_dir,
    "01_ALL_cluster_vs_all_discriminating_genes.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 12. Significant discriminating markers
##
## We retain:
##
## adjusted P < 0.05
## positive delta_pct
##
## The paper's FindAllMarkers settings already enforce
## positive logFC and min.pct.
## =========================================================

significant_markers <- all_markers |>
  filter(
    p_val_adj < 0.05,
    delta_pct > 0
  )


write.csv(
  significant_markers,
  file.path(
    table_dir,
    "02_significant_discriminating_genes.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 13. Rank markers within each cluster
## =========================================================

ranked_markers <- significant_markers |>
  group_by(
    cluster
  ) |>
  arrange(
    desc(
      discrimination_score
    ),
    desc(
      .data[[fc_col]]
    ),
    .by_group = TRUE
  ) |>
  mutate(
    discrimination_rank =
      row_number()
  ) |>
  ungroup()


write.csv(
  ranked_markers,
  file.path(
    table_dir,
    "03_ranked_discriminating_genes.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 14. Top markers by cluster
## =========================================================

top10 <- ranked_markers |>
  group_by(
    cluster
  ) |>
  slice_head(
    n = 10
  ) |>
  ungroup()


top20 <- ranked_markers |>
  group_by(
    cluster
  ) |>
  slice_head(
    n = 20
  ) |>
  ungroup()


top30 <- ranked_markers |>
  group_by(
    cluster
  ) |>
  slice_head(
    n = 30
  ) |>
  ungroup()


write.csv(
  top10,
  file.path(
    table_dir,
    "04_top10_discriminating_genes_per_cluster.csv"
  ),
  row.names = FALSE
)


write.csv(
  top20,
  file.path(
    table_dir,
    "05_top20_discriminating_genes_per_cluster.csv"
  ),
  row.names = FALSE
)


write.csv(
  top30,
  file.path(
    table_dir,
    "06_top30_discriminating_genes_per_cluster.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 15. Compact wide table
##
## One row per clean cluster.
##
## This will be one of the most useful files for comparing
## our populations with the paper's Figure 6B/C.
## =========================================================

marker_summary <- ranked_markers |>
  group_by(
    cluster
  ) |>
  summarise(
    
    top10_genes = paste(
      head(
        gene,
        10
      ),
      collapse = "; "
    ),
    
    top20_genes = paste(
      head(
        gene,
        20
      ),
      collapse = "; "
    ),
    
    top30_genes = paste(
      head(
        gene,
        30
      ),
      collapse = "; "
    ),
    
    n_significant_markers =
      n(),
    
    .groups = "drop"
  ) |>
  arrange(
    safe_numeric_cluster(
      cluster
    )
  )


write.csv(
  marker_summary,
  file.path(
    table_dir,
    "07_cluster_discriminating_gene_summary.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 16. Established paper-anchor table
##
## These are NOT inferred again here.
##
## They come from the crosswalk evidence we have already
## established.
## =========================================================

established_anchors <- data.frame(
  
  clean_cluster = c(
    "19",
    "10",
    "11",
    "14",
    "7"
  ),
  
  paper_cluster = c(
    "C3",
    "C9",
    "C11",
    "C12",
    "C14"
  ),
  
  working_identity = c(
    "cDC1",
    "Mac-IFN",
    "TMEM176A/B dendritic population",
    "Inflammatory monocyte",
    "Proliferative myeloid"
  ),
  
  status = c(
    "strong",
    "very_strong",
    "strong",
    "very_strong",
    "strong"
  ),
  
  stringsAsFactors = FALSE
)


write.csv(
  established_anchors,
  file.path(
    table_dir,
    "08_established_paper_anchors.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 17. Remaining clusters requiring C-number resolution
## =========================================================

anchor_clusters <- established_anchors$clean_cluster


remaining_for_mapping <- setdiff(
  retained_clusters,
  anchor_clusters
)


remaining_summary <- marker_summary |>
  filter(
    cluster %in%
      remaining_for_mapping
  )


write.csv(
  remaining_summary,
  file.path(
    table_dir,
    "09_remaining_clusters_for_Figure6BC_mapping.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 18. Strongly specific markers only
##
## This deliberately focuses on genes with large
## target-vs-rest expression differences.
##
## Useful for distinguishing the highly overlapping
## macrophage states.
## =========================================================

high_specificity <- ranked_markers |>
  filter(
    delta_pct >= 0.20
  ) |>
  group_by(
    cluster
  ) |>
  slice_head(
    n = 20
  ) |>
  ungroup()


write.csv(
  high_specificity,
  file.path(
    table_dir,
    "10_high_specificity_markers_deltaPct20.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 19. Pairwise uniqueness matrix
##
## For each cluster, count how many of its top-30 genes
## appear in another cluster's top-30 list.
##
## Lower overlap = more discriminating marker set.
## =========================================================

top30_sets <- split(
  top30$gene,
  top30$cluster
)


overlap_matrix <- matrix(
  
  0,
  
  nrow = length(
    retained_clusters
  ),
  
  ncol = length(
    retained_clusters
  ),
  
  dimnames = list(
    retained_clusters,
    retained_clusters
  )
)


for (
  i in retained_clusters
) {
  
  for (
    j in retained_clusters
  ) {
    
    genes_i <- unique(
      top30_sets[[i]]
    )
    
    genes_j <- unique(
      top30_sets[[j]]
    )
    
    
    overlap_matrix[
      i,
      j
    ] <- length(
      intersect(
        genes_i,
        genes_j
      )
    )
  }
}


write.csv(
  overlap_matrix,
  file.path(
    table_dir,
    "11_top30_marker_overlap_matrix.csv"
  ),
  row.names = TRUE
)


## =========================================================
## 20. DotPlot marker selection
##
## Use top 5 discriminating genes per cluster.
##
## Remove duplicated genes between clusters so that Seurat
## does not produce duplicate factor-level errors.
## =========================================================

dotplot_markers <- top10 |>
  group_by(
    cluster
  ) |>
  slice_head(
    n = 5
  ) |>
  ungroup()


dotplot_gene_list <- split(
  dotplot_markers$gene,
  dotplot_markers$cluster
)


## Remove duplicates while preserving first occurrence.

seen <- character(0)


dotplot_gene_list_unique <- lapply(
  dotplot_gene_list,
  function(x) {
    
    x <- x[
      !x %in% seen
    ]
    
    seen <<- c(
      seen,
      x
    )
    
    x
  }
)


dotplot_gene_list_unique <-
  dotplot_gene_list_unique[
    lengths(
      dotplot_gene_list_unique
    ) > 0
  ]


## =========================================================
## 21. Discriminating-marker DotPlot
## =========================================================

Idents(
  primary
) <- "clean_cluster"


marker_dotplot <- DotPlot(
  
  object = primary,
  
  features =
    dotplot_gene_list_unique,
  
  assay = "RNA",
  
  group.by =
    "clean_cluster"
) +
  
  RotatedAxis() +
  
  labs(
    
    title =
      "Top discriminating genes across retained Figure 6A clusters",
    
    subtitle =
      "Top cluster-vs-all markers ranked by logFC × expression specificity",
    
    x =
      "Cluster-specific discriminating genes",
    
    y =
      "Our clean cluster"
  ) +
  
  theme(
    
    axis.text.x =
      element_text(
        size = 6
      ),
    
    axis.text.y =
      element_text(
        size = 9
      )
  )


save_pdf(
  
  file.path(
    plot_dir,
    "01_top_discriminating_gene_dotplot.pdf"
  ),
  
  marker_dotplot,
  
  width = 30,
  
  height = 11
)


## =========================================================
## 22. Heatmap
##
## Downsample cells ONLY for visualization.
##
## Marker discovery above uses ALL retained cells.
## =========================================================

message(
  "\n===== Preparing discriminating-marker heatmap ====="
)


cells_per_cluster_heatmap <- 100


heatmap_cells <- unlist(
  lapply(
    retained_clusters,
    function(cl) {
      
      cells <- WhichCells(
        primary,
        idents = cl
      )
      
      
      if (
        length(cells) >
        cells_per_cluster_heatmap
      ) {
        
        sample(
          cells,
          cells_per_cluster_heatmap
        )
        
      } else {
        
        cells
      }
    }
  ),
  use.names = FALSE
)


heatmap_genes <- unique(
  top10$gene
)


## Scale only genes needed for the plot.

primary <- ScaleData(
  
  object = primary,
  
  assay = "RNA",
  
  features = heatmap_genes,
  
  verbose = FALSE
)


marker_heatmap <- DoHeatmap(
  
  object = primary,
  
  features = heatmap_genes,
  
  cells = heatmap_cells,
  
  assay = "RNA",
  
  group.by = "clean_cluster",
  
  raster = TRUE
) +
  
  ggtitle(
    "Top discriminating genes - Figure 6A retained clusters"
  )


save_pdf(
  
  file.path(
    plot_dir,
    "02_top10_discriminating_gene_heatmap.pdf"
  ),
  
  marker_heatmap,
  
  width = 20,
  
  height = 15
)


## =========================================================
## 23. Focused remaining-cluster DotPlot
##
## Excludes the five already-established anchor populations.
##
## This is specifically intended for resolving the
## macrophage/DC C-number ambiguity.
## =========================================================

remaining_markers <- top10 |>
  filter(
    cluster %in%
      remaining_for_mapping
  ) |>
  group_by(
    cluster
  ) |>
  slice_head(
    n = 6
  ) |>
  ungroup()


remaining_gene_list <- split(
  remaining_markers$gene,
  remaining_markers$cluster
)


seen2 <- character(0)


remaining_gene_list_unique <- lapply(
  remaining_gene_list,
  function(x) {
    
    x <- x[
      !x %in% seen2
    ]
    
    seen2 <<- c(
      seen2,
      x
    )
    
    x
  }
)


remaining_gene_list_unique <-
  remaining_gene_list_unique[
    lengths(
      remaining_gene_list_unique
    ) > 0
  ]


remaining_dotplot <- DotPlot(
  
  object = primary,
  
  features =
    remaining_gene_list_unique,
  
  assay = "RNA",
  
  group.by =
    "clean_cluster"
) +
  
  RotatedAxis() +
  
  labs(
    
    title =
      "Discriminating genes for unresolved Figure 6A populations",
    
    subtitle =
      "Established clean clusters 7, 10, 11, 14 and 19 remain visible as biological controls",
    
    x =
      "Discriminating marker",
    
    y =
      "Our clean cluster"
  ) +
  
  theme(
    
    axis.text.x =
      element_text(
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
    "03_unresolved_cluster_discriminating_dotplot.pdf"
  ),
  
  remaining_dotplot,
  
  width = 28,
  
  height = 11
)


## =========================================================
## 24. Held-out clusters 16/17/18
##
## We still characterize them separately because pDC or
## another rare innate population could have been removed
## during the earlier curation.
## =========================================================

review_object <- subset(
  myeloid,
  subset =
    clean_cluster %in%
    review_clusters
)


if (
  ncol(review_object) > 0L
) {
  
  DefaultAssay(
    review_object
  ) <- "RNA"
  
  
  review_object <- JoinLayers(
    review_object,
    assay = "RNA"
  )
  
  
  review_object <- NormalizeData(
    review_object,
    assay = "RNA",
    verbose = FALSE
  )
  
  
  Idents(
    review_object
  ) <- "clean_cluster"
  
  
  review_markers <- FindAllMarkers(
    
    object =
      review_object,
    
    assay =
      "RNA",
    
    only.pos =
      TRUE,
    
    min.pct =
      0.25,
    
    logfc.threshold =
      0.25,
    
    test.use =
      "wilcox",
    
    return.thresh =
      1,
    
    verbose =
      TRUE
  )
  
  
  if (
    nrow(review_markers) > 0
  ) {
    
    review_markers$cluster <-
      as.character(
        review_markers$cluster
      )
    
    
    review_fc_col <- if (
      "avg_log2FC" %in%
      colnames(review_markers)
    ) {
      
      "avg_log2FC"
      
    } else {
      
      "avg_logFC"
    }
    
    
    review_markers <- review_markers |>
      mutate(
        
        delta_pct =
          pct.1 - pct.2,
        
        discrimination_score =
          .data[[review_fc_col]] *
          pmax(
            delta_pct,
            0
          )
      ) |>
      group_by(
        cluster
      ) |>
      arrange(
        desc(
          discrimination_score
        ),
        .by_group = TRUE
      ) |>
      mutate(
        rank =
          row_number()
      ) |>
      ungroup()
    
    
    write.csv(
      
      review_markers,
      
      file.path(
        table_dir,
        "12_review_clusters_16_17_18_markers.csv"
      ),
      
      row.names = FALSE
    )
    
    
    review_top30 <- review_markers |>
      group_by(
        cluster
      ) |>
      slice_head(
        n = 30
      ) |>
      ungroup()
    
    
    write.csv(
      
      review_top30,
      
      file.path(
        table_dir,
        "13_review_clusters_16_17_18_top30.csv"
      ),
      
      row.names = FALSE
    )
  }
}


## =========================================================
## 25. Final mapping-review template
##
## We intentionally leave the remaining paper cluster blank.
## =========================================================

mapping_review <- marker_summary |>
  mutate(
    
    established_paper_cluster =
      established_anchors$paper_cluster[
        match(
          cluster,
          established_anchors$clean_cluster
        )
      ],
    
    established_identity =
      established_anchors$working_identity[
        match(
          cluster,
          established_anchors$clean_cluster
        )
      ],
    
    mapping_status =
      ifelse(
        cluster %in%
          anchor_clusters,
        "ESTABLISHED_ANCHOR",
        "REQUIRES_FIGURE6BC_REVIEW"
      ),
    
    final_paper_cluster =
      ifelse(
        cluster %in%
          anchor_clusters,
        established_paper_cluster,
        ""
      ),
    
    final_identity =
      ifelse(
        cluster %in%
          anchor_clusters,
        established_identity,
        ""
      ),
    
    reviewer_notes =
      ""
  )


write.csv(
  
  mapping_review,
  
  file.path(
    table_dir,
    "14_FINAL_Figure6BC_mapping_review_template.csv"
  ),
  
  row.names = FALSE
)


## =========================================================
## 26. Save object
## =========================================================

saveRDS(
  
  primary,
  
  file.path(
    checkpoint_dir,
    "01_Figure6A_discriminating_genes_object.rds"
  )
)


## =========================================================
## 27. Console summary
## =========================================================

message(
  "\n===== DISCRIMINATING GENE SUMMARY ====="
)


print(
  
  as.data.frame(
    marker_summary[
      ,
      c(
        "cluster",
        "n_significant_markers",
        "top10_genes"
      )
    ]
  ),
  
  row.names = FALSE
)


message(
  "\nEstablished anchors:"
)


print(
  established_anchors,
  row.names = FALSE
)


message(
  "\nClusters still requiring Figure 6B/C resolution: ",
  paste(
    remaining_for_mapping,
    collapse = ", "
  )
)


## =========================================================
## 28. Finish
## =========================================================

plan(sequential)


message(
  "\n=================================================="
)

message(
  "FIGURE 6 DISCRIMINATING-GENE ANALYSIS COMPLETE"
)

message(
  "Retained clusters analysed: ",
  length(
    retained_clusters
  )
)

message(
  "Established anchors preserved: ",
  nrow(
    established_anchors
  )
)

message(
  "Clusters requiring further mapping: ",
  length(
    remaining_for_mapping
  )
)

message(
  "\nPriority outputs:"
)

message(
  file.path(
    table_dir,
    "07_cluster_discriminating_gene_summary.csv"
  )
)

message(
  file.path(
    table_dir,
    "09_remaining_clusters_for_Figure6BC_mapping.csv"
  )
)

message(
  file.path(
    table_dir,
    "10_high_specificity_markers_deltaPct20.csv"
  )
)

message(
  file.path(
    table_dir,
    "13_review_clusters_16_17_18_top30.csv"
  )
)

message(
  file.path(
    table_dir,
    "14_FINAL_Figure6BC_mapping_review_template.csv"
  )
)

message(
  file.path(
    plot_dir,
    "03_unresolved_cluster_discriminating_dotplot.pdf"
  )
)

message(
  "=================================================="
)

message(
  "Completed: ",
  Sys.time()
)


quit(
  save = "no",
  status = 0
)