############################################################
## 13_finalize_Figure6A_myeloid_annotation.R
##
## NHP BAL scRNA-seq
##
## Final annotation transfer for the 17 retained myeloid /
## innate clusters used for Figure 6A.
##
## IMPORTANT:
##   - Original cluster identities are preserved.
##   - clean_cluster / seurat_clusters are NOT overwritten.
##   - A new metadata column "myeloid_celltype" is created.
##   - Annotation confidence is stored separately.
##   - The script validates the mapping before saving.
##   - Figure 6A is regenerated with both cluster numbers
##     and biological annotations.
############################################################


## =========================================================
## 0. Packages
## =========================================================

suppressPackageStartupMessages({
  
  library(Seurat)
  library(SeuratObject)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  
})


## =========================================================
## 1. Reproducibility / error handling
## =========================================================

set.seed(1234)


options(
  
  stringsAsFactors = FALSE,
  
  error = function() {
    
    message(
      "\n========== FATAL R ERROR =========="
    )
    
    traceback(2)
    
    message(
      "===================================\n"
    )
    
    quit(
      save = "no",
      status = 1
    )
  }
)


cat(
  "\n============================================\n"
)

cat(
  "FINAL FIGURE 6A MYELOID ANNOTATION\n"
)

cat(
  "============================================\n"
)

cat(
  "Started: ",
  as.character(Sys.time()),
  "\n",
  sep = ""
)

cat(
  "Working directory: ",
  getwd(),
  "\n"
)


## =========================================================
## 2. Candidate source objects
##
## Priority is given to the latest identity-scored object.
## Unlike the compact Figure 6B object, this object should
## still contain the Figure 6A dimensional reduction.
## =========================================================

input_candidates <- c(
  
  "checkpoints/figure6A_identity_matching/01_Figure6A_identity_scored.rds",
  
  "checkpoints/figure6A_clean/03_clean_myeloid_with_markers.rds",
  
  "output/NHP_Figure6A_clean_myeloid.rds"
)


existing_inputs <- input_candidates[
  file.exists(input_candidates)
]


if (length(existing_inputs) == 0L) {
  
  stop(
    "None of the expected Figure 6A Seurat objects was found.\n",
    paste(
      input_candidates,
      collapse = "\n"
    )
  )
}


input_file <- existing_inputs[1]


cat(
  "\nUsing source object:\n",
  input_file,
  "\n",
  sep = ""
)


cat(
  "\nSource object size:\n"
)

print(
  file.info(input_file)[
    ,
    c("size", "mtime"),
    drop = FALSE
  ]
)


## =========================================================
## 3. Load source object
## =========================================================

cat(
  "\nLoading Seurat object...\n"
)


obj <- readRDS(
  input_file
)


cat(
  "\nObject loaded successfully.\n"
)


cat(
  "Cells: ",
  ncol(obj),
  "\n",
  sep = ""
)


cat(
  "Features: ",
  nrow(obj),
  "\n",
  sep = ""
)


cat(
  "Assays: ",
  paste(
    Assays(obj),
    collapse = ", "
  ),
  "\n",
  sep = ""
)


cat(
  "Reductions: ",
  paste(
    Reductions(obj),
    collapse = ", "
  ),
  "\n",
  sep = ""
)


## =========================================================
## 4. Determine cluster metadata column
## =========================================================

if (
  "clean_cluster" %in%
  colnames(obj@meta.data)
) {
  
  cluster_column <- "clean_cluster"
  
} else if (
  "figure6_cluster" %in%
  colnames(obj@meta.data)
) {
  
  cluster_column <- "figure6_cluster"
  
} else if (
  "seurat_clusters" %in%
  colnames(obj@meta.data)
) {
  
  cluster_column <- "seurat_clusters"
  
} else {
  
  stop(
    "Could not find clean_cluster, figure6_cluster, ",
    "or seurat_clusters in metadata."
  )
}


cat(
  "\nCluster column used: ",
  cluster_column,
  "\n",
  sep = ""
)


## =========================================================
## 5. Define the 17 retained clusters
## =========================================================

retained_clusters <- c(
  
  "0", "1", "2", "3", "4", "5",
  "6", "7", "8", "9", "10", "11",
  "12", "13", "14", "15", "19"
  
)


original_cluster <- as.character(
  obj@meta.data[[cluster_column]]
)


## =========================================================
## 6. Restrict to the final 17 populations if necessary
##
## This is important if the source object predates removal
## of clusters 16, 17 and 18.
## =========================================================

cells_keep <- colnames(obj)[
  original_cluster %in%
    retained_clusters
]


if (length(cells_keep) == 0L) {
  
  stop(
    "No cells belonging to the expected 17 clusters were found."
  )
}


cat(
  "\nCells before retained-cluster filter: ",
  ncol(obj),
  "\n",
  sep = ""
)


obj <- subset(
  obj,
  cells = cells_keep
)


cat(
  "Cells after retained-cluster filter:  ",
  ncol(obj),
  "\n",
  sep = ""
)


## =========================================================
## 7. Create permanent original-cluster metadata
##
## This gives us a stable metadata column regardless of
## whether the source used clean_cluster or seurat_clusters.
## =========================================================

obj$figure6_cluster <- as.character(
  obj@meta.data[[cluster_column]]
)


obj$figure6_cluster <- factor(
  obj$figure6_cluster,
  levels = retained_clusters
)


## =========================================================
## 8. Validate retained clusters
## =========================================================

cluster_counts <- table(
  obj$figure6_cluster,
  useNA = "ifany"
)


cat(
  "\n============================================\n"
)

cat(
  "RETAINED CLUSTER DISTRIBUTION\n"
)

cat(
  "============================================\n"
)


print(
  cluster_counts
)


observed_clusters <- names(
  cluster_counts
)[
  cluster_counts > 0
]


missing_clusters <- setdiff(
  retained_clusters,
  observed_clusters
)


unexpected_clusters <- setdiff(
  observed_clusters,
  retained_clusters
)


if (length(missing_clusters) > 0L) {
  
  stop(
    "Expected retained clusters are missing: ",
    paste(
      missing_clusters,
      collapse = ", "
    )
  )
}


if (length(unexpected_clusters) > 0L) {
  
  stop(
    "Unexpected clusters remain: ",
    paste(
      unexpected_clusters,
      collapse = ", "
    )
  )
}


if (length(observed_clusters) != 17L) {
  
  stop(
    "Expected exactly 17 retained clusters but found ",
    length(observed_clusters),
    "."
  )
}


cat(
  "\nAll 17 intended clusters are present.\n"
)


## =========================================================
## 9. Final biological annotation
##
## These are annotations of OUR independently derived
## clusters. They are not forced paper C0-C16 labels.
## =========================================================

final_myeloid_labels <- c(
  
  "0" =
    "Proliferative inflammatory myeloid",
  
  "1" =
    "Macrophage-1",
  
  "2" =
    "Alveolar/resident macrophage-1",
  
  "3" =
    "Alveolar/resident macrophage-2",
  
  "4" =
    "Inflammatory macrophage-1",
  
  "5" =
    "DC3-like",
  
  "6" =
    "Macrophage-2",
  
  "7" =
    "Proliferative pDC-like",
  
  "8" =
    "Alveolar/resident macrophage-3",
  
  "9" =
    "Inflammatory macrophage-2",
  
  "10" =
    "Mac-IFN",
  
  "11" =
    "cDC2",
  
  "12" =
    "Activated cDC2/DC3",
  
  "13" =
    "pDC",
  
  "14" =
    "Inflammatory monocyte",
  
  "15" =
    "Mast cell",
  
  "19" =
    "cDC1"
)


## =========================================================
## 10. Annotation confidence
##
## This is retained in metadata so that provisional
## assignments remain distinguishable from very strong
## marker-supported assignments.
## =========================================================

annotation_confidence <- c(
  
  "0"  = "Moderate",
  
  "1"  = "Moderate",
  
  "2"  = "High",
  
  "3"  = "High",
  
  "4"  = "High",
  
  "5"  = "Moderate-High",
  
  "6"  = "Moderate",
  
  "7"  = "Moderate",
  
  "8"  = "Moderate-High",
  
  "9"  = "Moderate",
  
  "10" = "Very high",
  
  "11" = "High",
  
  "12" = "Moderate-High",
  
  "13" = "Moderate-High",
  
  "14" = "High",
  
  "15" = "Very high",
  
  "19" = "Very high"
)


## =========================================================
## 11. Annotation evidence
##
## Concise audit trail for why each population received its
## current label.
## =========================================================

annotation_evidence <- c(
  
  "0" =
    "MKI67/CXCL8 pattern; proliferative inflammatory phenotype",
  
  "1" =
    "APOE/C1QC macrophage program without a uniquely dominant canonical subtype",
  
  "2" =
    "CCL18, FABP4, MARCO, APOC1, APOE, FCER1G and CAMP",
  
  "3" =
    "Strong MRC1, CD163 and MARCO resident macrophage program",
  
  "4" =
    "S100A8/A9, CLEC4E, FOLR3, PYCARD, MS4A7 and MCEMP1",
  
  "5" =
    "TMEM176A/B, FOLR2, CPVL, GAS6, GPR183, TREM2 and CSF1R",
  
  "6" =
    "Macrophage marker program; discriminating markers less subtype-specific",
  
  "7" =
    "MKI67 with GZMB/JCHAIN-associated pDC-like program",
  
  "8" =
    "Strong macrophage phenotype including MRC1/CD163/MARCO/C1QC pattern",
  
  "9" =
    "CXCL8/IL1B inflammatory program on macrophage background",
  
  "10" =
    "IFI27, ISG15, IFI6, IFIT3, IFIT5 and CXCL10; strong Mac-IFN anchor",
  
  "11" =
    "CD1C, TMEM176A/B, CPVL, FOLR2, GAS6 and GPR183",
  
  "12" =
    "CD1C/TMEM176A/B with GPR183, CD83, HLA-DQA1 and ID2",
  
  "13" =
    "DERL3 with GZMB/JCHAIN-associated canonical pDC pattern",
  
  "14" =
    "FCN1, S100A8/A9, VCAN, CCL2/3 and IDO1 inflammatory monocytic program",
  
  "15" =
    "CPA3, MS4A2, KIT, GATA2, HPGD, SIGLEC6, GCSAML and ENPP3",
  
  "19" =
    "CLEC9A, FLT3, DNASE1L3, CADM1, C1orf54, SERPINB9 and TSPAN33"
)


## =========================================================
## 12. Validate mapping itself
## =========================================================

if (
  !setequal(
    names(final_myeloid_labels),
    retained_clusters
  )
) {
  
  stop(
    "Annotation mapping does not contain exactly the ",
    "17 retained clusters."
  )
}


if (
  !setequal(
    names(annotation_confidence),
    retained_clusters
  )
) {
  
  stop(
    "Confidence mapping does not contain exactly the ",
    "17 retained clusters."
  )
}


if (
  !setequal(
    names(annotation_evidence),
    retained_clusters
  )
) {
  
  stop(
    "Evidence mapping does not contain exactly the ",
    "17 retained clusters."
  )
}


## =========================================================
## 13. Transfer biological labels
## =========================================================

cluster_character <- as.character(
  obj$figure6_cluster
)


obj$myeloid_celltype <- unname(
  final_myeloid_labels[
    cluster_character
  ]
)


obj$myeloid_annotation_confidence <- unname(
  annotation_confidence[
    cluster_character
  ]
)


## =========================================================
## 14. Check for failed transfers
## =========================================================

if (
  anyNA(
    obj$myeloid_celltype
  )
) {
  
  failed_clusters <- unique(
    cluster_character[
      is.na(
        obj$myeloid_celltype
      )
    ]
  )
  
  stop(
    "Annotation transfer produced NA values for clusters: ",
    paste(
      failed_clusters,
      collapse = ", "
    )
  )
}


if (
  anyNA(
    obj$myeloid_annotation_confidence
  )
) {
  
  stop(
    "Annotation confidence transfer produced NA values."
  )
}


cat(
  "\nAnnotation transfer: PASSED\n"
)


## =========================================================
## 15. Biological ordering
## =========================================================

celltype_order <- c(
  
  "Alveolar/resident macrophage-1",
  "Alveolar/resident macrophage-2",
  "Alveolar/resident macrophage-3",
  
  "Macrophage-1",
  "Macrophage-2",
  
  "Inflammatory macrophage-1",
  "Inflammatory macrophage-2",
  "Inflammatory monocyte",
  
  "Mac-IFN",
  
  "DC3-like",
  "cDC2",
  "Activated cDC2/DC3",
  "cDC1",
  
  "pDC",
  "Proliferative pDC-like",
  
  "Proliferative inflammatory myeloid",
  
  "Mast cell"
)


obj$myeloid_celltype <- factor(
  obj$myeloid_celltype,
  levels = celltype_order
)


## =========================================================
## 16. Short figure labels
##
## Keep detailed biological names in myeloid_celltype.
## These shorter labels are for Figure 6A.
## =========================================================

short_label_map <- c(
  
  "Alveolar/resident macrophage-1" =
    "Mac-Res1",
  
  "Alveolar/resident macrophage-2" =
    "Mac-Res2",
  
  "Alveolar/resident macrophage-3" =
    "Mac-Res3",
  
  "Macrophage-1" =
    "Mac1",
  
  "Macrophage-2" =
    "Mac2",
  
  "Inflammatory macrophage-1" =
    "Mac-Inflam1",
  
  "Inflammatory macrophage-2" =
    "Mac-Inflam2",
  
  "Inflammatory monocyte" =
    "Mono-Inflam",
  
  "Mac-IFN" =
    "Mac-IFN",
  
  "DC3-like" =
    "DC3-like",
  
  "cDC2" =
    "cDC2",
  
  "Activated cDC2/DC3" =
    "Act-cDC2/DC3",
  
  "cDC1" =
    "cDC1",
  
  "pDC" =
    "pDC",
  
  "Proliferative pDC-like" =
    "Prolif-pDC",
  
  "Proliferative inflammatory myeloid" =
    "Prolif-Myeloid",
  
  "Mast cell" =
    "Mast"
)


obj$myeloid_figure_label <- unname(
  short_label_map[
    as.character(
      obj$myeloid_celltype
    )
  ]
)


if (
  anyNA(
    obj$myeloid_figure_label
  )
) {
  
  stop(
    "Short figure-label transfer produced NA values."
  )
}


## =========================================================
## 17. Make cluster IDs the active identity temporarily
## =========================================================

Idents(obj) <- "figure6_cluster"


## =========================================================
## 18. Output directories
## =========================================================

output_root <- file.path(
  "output",
  "Figure6A_final_annotation"
)


table_dir <- file.path(
  output_root,
  "tables"
)


plot_dir <- file.path(
  output_root,
  "plots"
)


checkpoint_dir <- file.path(
  "checkpoints",
  "Figure6A_final_annotation"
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
## 19. Build annotation key
## =========================================================

annotation_key <- data.frame(
  
  cluster =
    retained_clusters,
  
  cell_type =
    unname(
      final_myeloid_labels[
        retained_clusters
      ]
    ),
  
  figure_label =
    unname(
      short_label_map[
        final_myeloid_labels[
          retained_clusters
        ]
      ]
    ),
  
  confidence =
    unname(
      annotation_confidence[
        retained_clusters
      ]
    ),
  
  evidence =
    unname(
      annotation_evidence[
        retained_clusters
      ]
    ),
  
  stringsAsFactors = FALSE
)


## Add cell numbers.

cell_count_df <- as.data.frame(
  table(
    obj$figure6_cluster
  ),
  stringsAsFactors = FALSE
)


colnames(
  cell_count_df
) <- c(
  "cluster",
  "n_cells"
)


cell_count_df$cluster <- as.character(
  cell_count_df$cluster
)


annotation_key <- annotation_key |>
  left_join(
    cell_count_df,
    by = "cluster"
  )


## =========================================================
## 20. Save annotation key
## =========================================================

write.csv(
  
  annotation_key,
  
  file.path(
    table_dir,
    "01_final_myeloid_annotation_key.csv"
  ),
  
  row.names = FALSE
)


## =========================================================
## 21. Save cluster x annotation QC table
## =========================================================

annotation_qc <- as.data.frame.matrix(
  
  table(
    obj$figure6_cluster,
    obj$myeloid_celltype
  )
)


annotation_qc$cluster <- rownames(
  annotation_qc
)


annotation_qc <- annotation_qc |>
  select(
    cluster,
    everything()
  )


write.csv(
  
  annotation_qc,
  
  file.path(
    table_dir,
    "02_cluster_annotation_transfer_QC.csv"
  ),
  
  row.names = FALSE
)


## =========================================================
## 22. Save cell-level annotation metadata
##
## This provides a lightweight CSV that can be used without
## loading the Seurat object.
## =========================================================

cell_metadata <- data.frame(
  
  cell =
    colnames(obj),
  
  figure6_cluster =
    as.character(
      obj$figure6_cluster
    ),
  
  myeloid_celltype =
    as.character(
      obj$myeloid_celltype
    ),
  
  figure_label =
    obj$myeloid_figure_label,
  
  annotation_confidence =
    obj$myeloid_annotation_confidence,
  
  stringsAsFactors = FALSE
)


## Preserve sample information if available.

candidate_sample_columns <- c(
  "sample_id",
  "sample",
  "Sample",
  "orig.ident"
)


sample_column <- candidate_sample_columns[
  candidate_sample_columns %in%
    colnames(obj@meta.data)
][1]


if (!is.na(sample_column)) {
  
  cell_metadata$sample_id <- as.character(
    obj@meta.data[[sample_column]]
  )
}


write.csv(
  
  cell_metadata,
  
  file.path(
    table_dir,
    "03_cell_level_final_annotation.csv"
  ),
  
  row.names = FALSE
)


## =========================================================
## 23. Determine dimensional reduction for Figure 6A
##
## Prefer tSNE if available because the published Figure 6A
## used tSNE. Otherwise use UMAP.
## =========================================================

available_reductions <- Reductions(
  obj
)


cat(
  "\nAvailable reductions: ",
  paste(
    available_reductions,
    collapse = ", "
  ),
  "\n",
  sep = ""
)


if (
  "tsne" %in%
  available_reductions
) {
  
  figure_reduction <- "tsne"
  
} else if (
  "umap" %in%
  available_reductions
) {
  
  figure_reduction <- "umap"
  
} else {
  
  figure_reduction <- NA_character_
  
  warning(
    "Neither tSNE nor UMAP is present. ",
    "Annotation tables/object will be saved, ",
    "but Figure 6A DimPlots cannot be generated."
  )
}


cat(
  "Reduction selected for Figure 6A: ",
  figure_reduction,
  "\n",
  sep = ""
)


## =========================================================
## 24. Figure 6A - original cluster IDs
## =========================================================

if (!is.na(figure_reduction)) {
  
  Idents(obj) <- "figure6_cluster"
  
  
  p_cluster <- DimPlot(
    
    obj,
    
    reduction =
      figure_reduction,
    
    group.by =
      "figure6_cluster",
    
    label = TRUE,
    
    repel = TRUE,
    
    label.size = 5,
    
    pt.size = 0.25
    
  ) +
    
    labs(
      title =
        "Myeloid populations",
      
      subtitle =
        "Independently derived cluster identities"
    ) +
    
    theme_classic(
      base_size = 12
    ) +
    
    theme(
      
      plot.title =
        element_text(
          face = "bold"
        ),
      
      legend.title =
        element_text(
          face = "bold"
        )
    )
  
  
  ggsave(
    
    file.path(
      plot_dir,
      paste0(
        "01_Figure6A_original_clusters_",
        figure_reduction,
        ".pdf"
      )
    ),
    
    p_cluster,
    
    width = 10,
    height = 8,
    useDingbats = FALSE
  )
  
  
  ggsave(
    
    file.path(
      plot_dir,
      paste0(
        "01_Figure6A_original_clusters_",
        figure_reduction,
        ".png"
      )
    ),
    
    p_cluster,
    
    width = 10,
    height = 8,
    dpi = 400
  )
  
  
  ## =======================================================
  ## 25. Figure 6A - biological annotations
  ## =======================================================
  
  Idents(obj) <- "myeloid_celltype"
  
  
  p_annotated <- DimPlot(
    
    obj,
    
    reduction =
      figure_reduction,
    
    group.by =
      "myeloid_celltype",
    
    label = TRUE,
    
    repel = TRUE,
    
    label.size = 3.5,
    
    pt.size = 0.25
    
  ) +
    
    labs(
      
      title =
        "Annotated myeloid populations",
      
      subtitle =
        "Final biological annotation based on transcriptome-wide and canonical-marker QC"
    ) +
    
    theme_classic(
      base_size = 12
    ) +
    
    theme(
      
      plot.title =
        element_text(
          face = "bold"
        ),
      
      legend.title =
        element_blank()
    )
  
  
  ggsave(
    
    file.path(
      plot_dir,
      paste0(
        "02_Figure6A_final_annotation_",
        figure_reduction,
        ".pdf"
      )
    ),
    
    p_annotated,
    
    width = 14,
    height = 9,
    useDingbats = FALSE
  )
  
  
  ggsave(
    
    file.path(
      plot_dir,
      paste0(
        "02_Figure6A_final_annotation_",
        figure_reduction,
        ".png"
      )
    ),
    
    p_annotated,
    
    width = 14,
    height = 9,
    dpi = 400
  )
  
  
  ## =======================================================
  ## 26. Figure 6A - short publication-style labels
  ## =======================================================
  
  Idents(obj) <- "myeloid_figure_label"
  
  
  p_short <- DimPlot(
    
    obj,
    
    reduction =
      figure_reduction,
    
    group.by =
      "myeloid_figure_label",
    
    label = TRUE,
    
    repel = TRUE,
    
    label.size = 4,
    
    pt.size = 0.25
    
  ) +
    
    labs(
      
      title =
        "Myeloid populations",
      
      subtitle =
        "Final annotation"
    ) +
    
    theme_classic(
      base_size = 12
    ) +
    
    theme(
      
      plot.title =
        element_text(
          face = "bold"
        ),
      
      legend.title =
        element_blank()
    )
  
  
  ggsave(
    
    file.path(
      plot_dir,
      paste0(
        "03_Figure6A_short_labels_",
        figure_reduction,
        ".pdf"
      )
    ),
    
    p_short,
    
    width = 12,
    height = 8.5,
    useDingbats = FALSE
  )
  
  
  ggsave(
    
    file.path(
      plot_dir,
      paste0(
        "03_Figure6A_short_labels_",
        figure_reduction,
        ".png"
      )
    ),
    
    p_short,
    
    width = 12,
    height = 8.5,
    dpi = 400
  )
  
  
  ## =======================================================
  ## 27. Side-by-side QC figure
  ## =======================================================
  
  p_compare <-
    p_cluster +
    p_short +
    plot_layout(
      ncol = 2
    )
  
  
  ggsave(
    
    file.path(
      plot_dir,
      paste0(
        "04_Figure6A_cluster_vs_annotation_",
        figure_reduction,
        ".pdf"
      )
    ),
    
    p_compare,
    
    width = 20,
    height = 8,
    useDingbats = FALSE
  )
  
}


## =========================================================
## 28. Restore original cluster identity before saving
##
## This is deliberate:
## biological annotations exist in metadata, but the active
## Seurat identity remains the original independent cluster.
## =========================================================

Idents(obj) <- "figure6_cluster"


## =========================================================
## 29. Save final annotated Seurat object
## =========================================================

output_rds <- file.path(
  
  checkpoint_dir,
  
  "01_Figure6A_myeloid17_final_annotated.rds"
)


cat(
  "\nSaving final annotated object...\n"
)


saveRDS(
  obj,
  output_rds,
  compress = TRUE
)


## =========================================================
## 30. Read-back validation
## =========================================================

cat(
  "\nTesting saved RDS...\n"
)


test_obj <- readRDS(
  output_rds
)


required_metadata <- c(
  
  "figure6_cluster",
  
  "myeloid_celltype",
  
  "myeloid_figure_label",
  
  "myeloid_annotation_confidence"
)


missing_metadata <- setdiff(
  
  required_metadata,
  
  colnames(
    test_obj@meta.data
  )
)


if (length(missing_metadata) > 0L) {
  
  stop(
    "Saved object is missing metadata columns: ",
    paste(
      missing_metadata,
      collapse = ", "
    )
  )
}


if (
  anyNA(
    test_obj$myeloid_celltype
  )
) {
  
  stop(
    "Saved object contains NA biological annotations."
  )
}


if (
  ncol(test_obj) !=
  ncol(obj)
) {
  
  stop(
    "Saved object cell count differs from source object."
  )
}


cat(
  "Saved RDS read-back validation: PASSED\n"
)


rm(
  test_obj
)


## =========================================================
## 31. Save analysis information
## =========================================================

analysis_information <- data.frame(
  
  parameter = c(
    
    "source_object",
    
    "cluster_column_used",
    
    "n_cells",
    
    "n_clusters",
    
    "clusters",
    
    "figure_reduction",
    
    "output_object"
    
  ),
  
  value = c(
    
    input_file,
    
    cluster_column,
    
    as.character(
      ncol(obj)
    ),
    
    as.character(
      length(retained_clusters)
    ),
    
    paste(
      retained_clusters,
      collapse = ","
    ),
    
    ifelse(
      is.na(figure_reduction),
      "NONE",
      figure_reduction
    ),
    
    output_rds
  ),
  
  stringsAsFactors = FALSE
)


write.csv(
  
  analysis_information,
  
  file.path(
    table_dir,
    "04_annotation_analysis_information.csv"
  ),
  
  row.names = FALSE
)


## =========================================================
## 32. Session information
## =========================================================

sink(
  
  file.path(
    output_root,
    "05_sessionInfo.txt"
  )
)


print(
  sessionInfo()
)


sink()


## =========================================================
## 33. Final console report
## =========================================================

cat(
  "\n============================================\n"
)

cat(
  "FINAL ANNOTATION COMPLETE\n"
)

cat(
  "============================================\n"
)


cat(
  "\nCells: ",
  ncol(obj),
  "\n",
  sep = ""
)


cat(
  "Clusters: ",
  length(retained_clusters),
  "\n",
  sep = ""
)


cat(
  "NA annotations: ",
  sum(
    is.na(
      obj$myeloid_celltype
    )
  ),
  "\n",
  sep = ""
)


cat(
  "\nFinal cluster -> annotation mapping:\n\n"
)


print(
  annotation_key[
    ,
    c(
      "cluster",
      "cell_type",
      "figure_label",
      "confidence",
      "n_cells"
    )
  ],
  row.names = FALSE
)


cat(
  "\nFinal annotated object:\n",
  output_rds,
  "\n",
  sep = ""
)


cat(
  "\nOutput directory:\n",
  output_root,
  "\n",
  sep = ""
)


cat(
  "\nFinished: ",
  as.character(Sys.time()),
  "\n",
  sep = ""
)


cat(
  "============================================\n"
)


quit(
  save = "no",
  status = 0
)