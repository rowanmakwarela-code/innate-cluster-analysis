############################################################
## NHP BAL scRNA-seq
## Figure 6A - Cluster identity matching
##
## PURPOSE
## ---------------------------------------------------------
## Starting point:
##   Cleaned innate/myeloid Seurat object containing the
##   20 reclustered populations.
##
## This script:
##   1. Loads the cleaned Figure 6A object
##   2. Preserves clean numeric cluster IDs
##   3. Loads/reuses clean FindAllMarkers results
##   4. Calculates biological program scores
##   5. Summarises diagnostic markers by cluster
##   6. Generates focused DotPlots
##   7. Generates cluster-by-program heatmap
##   8. Creates an identity-matching evidence table
##   9. Flags possible residual contaminants
##  10. Produces a template for manual C0-C16 matching
##
## IMPORTANT
## ---------------------------------------------------------
## This script DOES NOT automatically force our clusters
## onto the paper's C0-C16 numbering.
##
## Published identities should be assigned after comparing:
##   - cluster markers
##   - program scores
##   - Figure 6B/C
##   - cluster morphology/location
############################################################


## =========================================================
## 0. Packages
## =========================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(future)
})


## =========================================================
## 1. Error handling / reproducibility
## =========================================================

options(
  error = function() {
    message("\n========== FATAL R ERROR ==========")
    traceback(2)
    message("===================================\n")
    quit(save = "no", status = 1)
  },
  stringsAsFactors = FALSE
)

set.seed(1234)

## Memory-safe execution
plan(sequential)

options(
  future.globals.maxSize = 50 * 1024^3
)

message(
  "Figure 6A cluster identity matching started: ",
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
    "figure6A_clean",
    "03_clean_myeloid_with_markers.rds"
  ),
  file.path(
    "checkpoints",
    "figure6A_clean",
    "02_clean_myeloid_reclustered.rds"
  ),
  file.path(
    "output",
    "NHP_Figure6A_clean_myeloid.rds"
  )
)

input_file <- input_candidates[file.exists(input_candidates)][1]


if (is.na(input_file)) {
  stop(
    "Could not find a cleaned Figure 6A Seurat object.\n",
    "Checked:\n",
    paste(
      input_candidates,
      collapse = "\n"
    )
  )
}


marker_candidates <- c(
  file.path(
    "output",
    "figure6A_clean",
    "markers",
    "07_clean_myeloid_cluster_markers.csv"
  ),
  file.path(
    "output",
    "figure6A_clean",
    "markers",
    "08_top30_markers_per_clean_cluster.csv"
  )
)


output_dir <- file.path(
  "output",
  "figure6A_identity_matching"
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
  "figure6A_identity_matching"
)


dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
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


message(
  "Using Seurat object: ",
  input_file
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


present_genes <- function(
    object,
    genes,
    assay = "RNA") {
  
  intersect(
    unique(genes),
    rownames(
      object[[assay]]
    )
  )
}


## Function for obtaining top N genes as a single string.

collapse_top_genes <- function(
    df,
    n = 15) {
  
  if (nrow(df) == 0) {
    return(NA_character_)
  }
  
  paste(
    head(
      unique(df$gene),
      n
    ),
    collapse = "; "
  )
}


## =========================================================
## 4. Load cleaned object
## =========================================================

message(
  "\n===== Loading cleaned myeloid object ====="
)

myeloid <- readRDS(
  input_file
)


message(
  "Cells: ",
  ncol(myeloid)
)

message(
  "Features: ",
  nrow(myeloid)
)


if (
  !"seurat_clusters" %in%
  colnames(myeloid@meta.data)
) {
  
  stop(
    "seurat_clusters is absent from the object."
  )
}


Idents(
  myeloid
) <- "seurat_clusters"


cluster_ids <- levels(
  Idents(myeloid)
)


message(
  "Clean clusters: ",
  paste(
    cluster_ids,
    collapse = ", "
  )
)


message(
  "Number of clean clusters: ",
  length(cluster_ids)
)


## Preserve this identity permanently.

myeloid$clean_cluster <- as.character(
  Idents(myeloid)
)


## =========================================================
## 5. Cluster sizes
## =========================================================

cluster_sizes <- myeloid@meta.data |>
  count(
    clean_cluster,
    name = "n_cells"
  ) |>
  mutate(
    cluster_numeric =
      as.numeric(clean_cluster)
  ) |>
  arrange(
    cluster_numeric
  )


write.csv(
  cluster_sizes,
  file.path(
    table_dir,
    "01_cluster_sizes.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 6. Load full marker table
## =========================================================

full_marker_file <- marker_candidates[file.exists(marker_candidates)][1]


if (is.na(full_marker_file)) {
  
  stop(
    "No clean marker table was found."
  )
}


message(
  "Using marker table: ",
  full_marker_file
)


markers <- read.csv(
  full_marker_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


## Standardise gene column.

if (!"gene" %in% colnames(markers)) {
  
  if ("Gene" %in% colnames(markers)) {
    
    markers$gene <- markers$Gene
    
  } else {
    
    stop(
      "Could not identify gene column in marker table."
    )
  }
}


## Standardise cluster column.

if (!"cluster" %in% colnames(markers)) {
  stop(
    "Marker table does not contain cluster column."
  )
}


markers$cluster <- as.character(
  markers$cluster
)


## Identify fold-change column.

fc_column <- if (
  "avg_log2FC" %in%
  colnames(markers)
) {
  
  "avg_log2FC"
  
} else if (
  "avg_logFC" %in%
  colnames(markers)
) {
  
  "avg_logFC"
  
} else {
  
  stop(
    "Could not identify avg_log2FC or avg_logFC."
  )
}


message(
  "Fold-change column: ",
  fc_column
)


## =========================================================
## 7. Top markers per cluster
## =========================================================

top30 <- markers |>
  group_by(
    cluster
  ) |>
  arrange(
    desc(
      .data[[fc_column]]
    ),
    .by_group = TRUE
  ) |>
  slice_head(
    n = 30
  ) |>
  ungroup()


write.csv(
  top30,
  file.path(
    table_dir,
    "02_top30_markers_per_cluster.csv"
  ),
  row.names = FALSE
)


top15_summary <- top30 |>
  group_by(
    cluster
  ) |>
  summarise(
    top15_markers =
      paste(
        head(
          unique(gene),
          15
        ),
        collapse = "; "
      ),
    .groups = "drop"
  )


## =========================================================
## 8. Define biological programs
##
## These are used as matching evidence, NOT automatic labels.
## =========================================================

programs <- list(
  
  `Macrophage_core` = c(
    "CD163",
    "MRC1",
    "MARCO",
    "APOE",
    "C1QA",
    "C1QB",
    "C1QC",
    "FCER1G",
    "TYROBP",
    "LST1"
  ),
  
  `Inflammatory_myeloid` = c(
    "IL1B",
    "CXCL8",
    "S100A8",
    "S100A9",
    "S100A10",
    "CCL3",
    "CCL4"
  ),
  
  `IFN_myeloid` = c(
    "IFI27",
    "ISG15",
    "IFI6",
    "IFIT1",
    "IFIT2",
    "IFIT3",
    "IFIT5",
    "MX1",
    "MX2",
    "CXCL10",
    "CXCL11",
    "STAT1"
  ),
  
  `cDC1` = c(
    "CLEC9A",
    "XCR1",
    "BATF3",
    "CADM1",
    "FLT3",
    "DNASE1L3"
  ),
  
  `cDC2_cDC3` = c(
    "FCER1A",
    "CD1C",
    "FLT3",
    "TMEM176A",
    "TMEM176B"
  ),
  
  `IDO_cDC3` = c(
    "IDO1",
    "CXCL10",
    "STAT1",
    "FCER1A",
    "CD1C",
    "FLT3"
  ),
  
  `pDC` = c(
    "GZMB",
    "JCHAIN",
    "IRF7",
    "TCF4",
    "IL3RA",
    "GZMB",
    "DERL3"
  ),
  
  `Mast_cell` = c(
    "CPA3",
    "MS4A2",
    "KIT",
    "CMA1",
    "GATA2",
    "TPSAB1",
    "TPSB2"
  ),
  
  `Proliferation` = c(
    "MKI67",
    "TOP2A",
    "STMN1",
    "TYMS",
    "TUBA1B",
    "UBE2C"
  ),
  
  `T_NK_contamination` = c(
    "CD3D",
    "CD3E",
    "CD3G",
    "TRAC",
    "CD247",
    "CD8A",
    "NKG7",
    "GNLY"
  ),
  
  `B_cell_contamination` = c(
    "MS4A1",
    "CD79A",
    "CD79B",
    "CD37",
    "CD74",
    "CD22"
  ),
  
  `Epithelial_contamination` = c(
    "EPCAM",
    "KRT8",
    "KRT18",
    "KRT19",
    "SCGB1A1",
    "SCGB3A1",
    "AQP5",
    "KRT4"
  ),
  
  `Ciliated_epithelial` = c(
    "FOXJ1",
    "PIFO",
    "C9orf24",
    "ROPN1L",
    "CAPS"
  )
)


## =========================================================
## 9. Record which program genes are actually available
## =========================================================

DefaultAssay(
  myeloid
) <- "RNA"


available_programs <- lapply(
  programs,
  function(x) {
    present_genes(
      myeloid,
      x,
      assay = "RNA"
    )
  }
)


program_gene_availability <- bind_rows(
  lapply(
    names(programs),
    function(program_name) {
      
      requested <- programs[[program_name]]
      
      present <- available_programs[[program_name]]
      
      data.frame(
        program = program_name,
        requested_n = length(
          unique(requested)
        ),
        present_n = length(
          unique(present)
        ),
        present_genes = paste(
          present,
          collapse = "; "
        ),
        stringsAsFactors = FALSE
      )
    }
  )
)


write.csv(
  program_gene_availability,
  file.path(
    table_dir,
    "03_program_gene_availability.csv"
  ),
  row.names = FALSE
)


## Remove programs with no available genes.

available_programs <- available_programs[lengths(available_programs) > 0]


## =========================================================
## 10. Calculate program scores
##
## AddModuleScore is used at cell level and then summarised
## by clean cluster.
## =========================================================

message(
  "\n===== Calculating biological program scores ====="
)


DefaultAssay(
  myeloid
) <- "SCT"


program_score_columns <- character(0)


for (i in seq_along(
  available_programs
)) {
  
  program_name <- names(
    available_programs
  )[i]
  
  genes <- available_programs[[i]]
  
  
  message(
    "Scoring: ",
    program_name,
    " [",
    length(genes),
    " genes]"
  )
  
  
  score_prefix <- paste0(
    "MATCH_",
    program_name,
    "_"
  )
  
  
  myeloid <- AddModuleScore(
    object = myeloid,
    features = list(
      genes
    ),
    assay = "SCT",
    name = score_prefix,
    seed = 1234
  )
  
  
  generated_column <- paste0(
    score_prefix,
    "1"
  )
  
  
  program_score_columns <- c(
    program_score_columns,
    generated_column
  )
}


## =========================================================
## 11. Cluster-level median program scores
## =========================================================

score_data <- myeloid@meta.data |>
  mutate(
    clean_cluster =
      as.character(
        clean_cluster
      )
  ) |>
  select(
    clean_cluster,
    all_of(
      program_score_columns
    )
  )


cluster_program_scores <- score_data |>
  group_by(
    clean_cluster
  ) |>
  summarise(
    across(
      all_of(
        program_score_columns
      ),
      ~ median(
        .x,
        na.rm = TRUE
      )
    ),
    .groups = "drop"
  )


## Clean column names.

clean_score_names <- gsub(
  "^MATCH_",
  "",
  names(
    cluster_program_scores
  )
)


clean_score_names <- gsub(
  "_1$",
  "",
  clean_score_names
)


names(
  cluster_program_scores
) <- clean_score_names


write.csv(
  cluster_program_scores,
  file.path(
    table_dir,
    "04_cluster_program_scores.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 12. Determine strongest biological program
##
## This is a candidate/evidence field only.
## =========================================================

biological_program_names <- intersect(
  c(
    "Macrophage_core",
    "Inflammatory_myeloid",
    "IFN_myeloid",
    "cDC1",
    "cDC2_cDC3",
    "IDO_cDC3",
    "pDC",
    "Mast_cell",
    "Proliferation"
  ),
  colnames(
    cluster_program_scores
  )
)


score_matrix <- as.matrix(
  cluster_program_scores[
    ,
    biological_program_names,
    drop = FALSE
  ]
)


strongest_program_index <- apply(
  score_matrix,
  1,
  which.max
)


cluster_program_scores$strongest_program <- biological_program_names[
  strongest_program_index
]


cluster_program_scores$strongest_program_score <- apply(
  score_matrix,
  1,
  max,
  na.rm = TRUE
)


## =========================================================
## 13. Residual contamination assessment
## =========================================================

contamination_program_names <- intersect(
  c(
    "T_NK_contamination",
    "B_cell_contamination",
    "Epithelial_contamination",
    "Ciliated_epithelial"
  ),
  colnames(
    cluster_program_scores
  )
)


if (
  length(
    contamination_program_names
  ) > 0
) {
  
  contamination_matrix <- as.matrix(
    cluster_program_scores[
      ,
      contamination_program_names,
      drop = FALSE
    ]
  )
  
  
  cluster_program_scores$max_contamination_score <- apply(
    contamination_matrix,
    1,
    max,
    na.rm = TRUE
  )
  
  
  max_contamination_index <- apply(
    contamination_matrix,
    1,
    which.max
  )
  
  
  cluster_program_scores$strongest_contamination_program <-
    contamination_program_names[
      max_contamination_index
    ]
  
} else {
  
  cluster_program_scores$max_contamination_score <- NA_real_
  
  cluster_program_scores$strongest_contamination_program <-
    NA_character_
}


## =========================================================
## 14. Diagnostic marker expression
##
## Calculate average RNA expression for a focused marker
## panel across the 20 clusters.
## =========================================================

diagnostic_markers <- unique(
  c(
    ## macrophage
    "CD163",
    "MRC1",
    "MARCO",
    "APOE",
    "C1QA",
    "C1QB",
    "C1QC",
    
    ## inflammatory
    "IL1B",
    "CXCL8",
    "S100A8",
    "S100A9",
    "CCL3",
    
    ## IFN
    "IFI27",
    "ISG15",
    "IFI6",
    "IFIT3",
    "IFIT5",
    "CXCL10",
    
    ## cDC1
    "CLEC9A",
    "XCR1",
    "BATF3",
    "CADM1",
    "FLT3",
    
    ## cDC2/3
    "FCER1A",
    "CD1C",
    "TMEM176A",
    "TMEM176B",
    
    ## IDO cDC3
    "IDO1",
    
    ## pDC
    "GZMB",
    "JCHAIN",
    "IRF7",
    "IL3RA",
    "TCF4",
    
    ## mast
    "CPA3",
    "MS4A2",
    "KIT",
    "CMA1",
    "GATA2",
    
    ## proliferation
    "MKI67",
    "TOP2A",
    "STMN1",
    
    ## contamination
    "CD3D",
    "CD3E",
    "TRAC",
    "NKG7",
    "EPCAM",
    "KRT8",
    "KRT18",
    "SCGB1A1",
    "AQP5"
  )
)


diagnostic_markers <- present_genes(
  myeloid,
  diagnostic_markers,
  assay = "SCT"
)


write.csv(
  data.frame(
    gene = diagnostic_markers
  ),
  file.path(
    table_dir,
    "05_diagnostic_markers_present.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 15. Focused DotPlot
## =========================================================

Idents(
  myeloid
) <- "clean_cluster"


focused_dotplot <- DotPlot(
  object = myeloid,
  features = diagnostic_markers,
  assay = "SCT",
  group.by = "clean_cluster"
) +
  RotatedAxis() +
  ggtitle(
    "Figure 6A cluster identity matching"
  ) +
  theme(
    axis.text.x = element_text(
      size = 7
    ),
    axis.text.y = element_text(
      size = 9
    )
  )


save_pdf(
  file.path(
    plot_dir,
    "01_Figure6A_identity_matching_dotplot.pdf"
  ),
  focused_dotplot,
  width = 25,
  height = 11
)


## =========================================================
## 16. Program-score heatmap
##
## Use ggplot rather than forcing identities from scores.
## Scores are z-scaled within each biological program so
## clusters can be compared for relative enrichment.
## =========================================================

program_long <- cluster_program_scores |>
  select(
    clean_cluster,
    all_of(
      c(
        biological_program_names,
        contamination_program_names
      )
    )
  ) |>
  pivot_longer(
    cols = -clean_cluster,
    names_to = "program",
    values_to = "score"
  ) |>
  group_by(
    program
  ) |>
  mutate(
    z_score = as.numeric(
      scale(
        score
      )
    )
  ) |>
  ungroup()


## Handle programs with zero variance.

program_long$z_score[!is.finite(program_long$z_score)] <- 0


program_long$clean_cluster <- factor(
  program_long$clean_cluster,
  levels = cluster_ids
)


program_long$program <- factor(
  program_long$program,
  levels = rev(
    unique(
      program_long$program
    )
  )
)


program_heatmap <- ggplot(
  program_long,
  aes(
    x = clean_cluster,
    y = program,
    fill = z_score
  )
) +
  geom_tile(
    colour = "white",
    linewidth = 0.3
  ) +
  scale_fill_gradient2(
    midpoint = 0
  ) +
  labs(
    title = "Figure 6A biological-program enrichment",
    x = "Clean myeloid cluster",
    y = NULL,
    fill = "Relative\nscore"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      angle = 0,
      hjust = 0.5
    ),
    axis.text.y = element_text(
      size = 9
    )
  )


save_pdf(
  file.path(
    plot_dir,
    "02_Figure6A_program_score_heatmap.pdf"
  ),
  program_heatmap,
  width = 14,
  height = 8
)


## =========================================================
## 17. tSNE with clean numeric identities
## =========================================================

if (
  "tsne" %in%
  names(
    myeloid@reductions
  )
) {
  
  numeric_tsne <- DimPlot(
    myeloid,
    reduction = "tsne",
    group.by = "clean_cluster",
    label = TRUE,
    repel = TRUE,
    raster = TRUE
  ) +
    ggtitle(
      "Clean Figure 6A clusters - identity matching"
    )
  
  
  save_pdf(
    file.path(
      plot_dir,
      "03_Figure6A_clean_clusters_tSNE.pdf"
    ),
    numeric_tsne,
    width = 13,
    height = 10
  )
}


## =========================================================
## 18. Construct evidence table
## =========================================================

identity_evidence <- cluster_sizes |>
  select(
    clean_cluster,
    n_cells
  ) |>
  left_join(
    top15_summary,
    by = c(
      "clean_cluster" = "cluster"
    )
  ) |>
  left_join(
    cluster_program_scores,
    by = "clean_cluster"
  )


## =========================================================
## 19. Add known high-value anchor evidence
##
## These are candidate descriptions only.
##
## We do NOT assign paper C-numbers automatically.
## =========================================================

identity_evidence <- identity_evidence |>
  mutate(
    
    evidence_note = case_when(
      
      clean_cluster == "10" ~
        paste(
          "Strong IFN-myeloid candidate.",
          "Review against published Mac-IFN population."
        ),
      
      clean_cluster == "19" ~
        paste(
          "Strong CLEC9A/FLT3 cDC1 candidate.",
          "Review against Figure 6 DC populations."
        ),
      
      clean_cluster == "11" ~
        paste(
          "Strong CD1C/TMEM176A/TMEM176B DC candidate.",
          "Review cDC2/cDC3 identity."
        ),
      
      clean_cluster == "15" ~
        paste(
          "Strong CPA3/MS4A2/KIT/CMA1 mast-cell program.",
          "Determine whether represented in published Figure 6A."
        ),
      
      clean_cluster == "14" ~
        paste(
          "Strong inflammatory-myeloid candidate.",
          "Review CXCL8/S100A8/S100A9 program."
        ),
      
      TRUE ~
        paste(
          "Review top markers, program scores and Figure 6B/C."
        )
    )
  )


## =========================================================
## 20. Manual publication-matching columns
##
## These columns are intentionally blank.
## They will be filled only after biological review.
## =========================================================

identity_evidence$paper_cluster <- NA_character_

identity_evidence$final_identity <- NA_character_

identity_evidence$annotation_confidence <- NA_character_

identity_evidence$manual_review_notes <- NA_character_


## Arrange useful columns first.

first_columns <- c(
  "clean_cluster",
  "n_cells",
  "strongest_program",
  "strongest_program_score",
  "strongest_contamination_program",
  "max_contamination_score",
  "top15_markers",
  "evidence_note",
  "paper_cluster",
  "final_identity",
  "annotation_confidence",
  "manual_review_notes"
)


first_columns <- intersect(
  first_columns,
  colnames(
    identity_evidence
  )
)


identity_evidence <- identity_evidence |>
  select(
    all_of(
      first_columns
    ),
    everything()
  )


write.csv(
  identity_evidence,
  file.path(
    table_dir,
    "06_Figure6A_cluster_identity_evidence.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 21. Create concise manual mapping template
## =========================================================

mapping_template <- identity_evidence |>
  select(
    clean_cluster,
    n_cells,
    strongest_program,
    top15_markers,
    evidence_note
  ) |>
  mutate(
    paper_cluster = "",
    final_identity = "",
    confidence = "",
    rationale = ""
  )


write.csv(
  mapping_template,
  file.path(
    table_dir,
    "07_Figure6A_manual_mapping_template.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 22. Save scored object
## =========================================================

saveRDS(
  myeloid,
  file.path(
    checkpoint_dir,
    "01_Figure6A_identity_scored.rds"
  )
)


## =========================================================
## 23. Console summary
## =========================================================

console_summary <- identity_evidence |>
  select(
    clean_cluster,
    n_cells,
    strongest_program,
    evidence_note
  )


message(
  "\n===== CLUSTER IDENTITY SUMMARY ====="
)

print(
  as.data.frame(
    console_summary
  ),
  row.names = FALSE
)


message(
  "\nKey outputs:"
)

message(
  file.path(
    table_dir,
    "06_Figure6A_cluster_identity_evidence.csv"
  )
)

message(
  file.path(
    table_dir,
    "07_Figure6A_manual_mapping_template.csv"
  )
)

message(
  file.path(
    plot_dir,
    "01_Figure6A_identity_matching_dotplot.pdf"
  )
)

message(
  file.path(
    plot_dir,
    "02_Figure6A_program_score_heatmap.pdf"
  )
)


## =========================================================
## 24. Finish
## =========================================================

plan(
  sequential
)

message(
  "\n=================================================="
)

message(
  "FIGURE 6A CLUSTER IDENTITY MATCHING COMPLETE"
)

message(
  "Clusters evaluated: ",
  length(cluster_ids)
)

message(
  "No publication C0-C16 labels were forced."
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