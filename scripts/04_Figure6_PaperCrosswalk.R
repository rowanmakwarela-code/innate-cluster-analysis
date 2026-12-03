############################################################
## 04_Figure6_PaperCrosswalk.R
##
## NHP BAL scRNA-seq
## Figure 6 paper-to-own-data crosswalk
##
## PURPOSE
## ---------------------------------------------------------
## Use PAPER-DEFINED Figure 6 biological signatures as the
## reference and determine which of OUR retained clean
## clusters best matches each published C0-C16 population.
##
## This script:
##
## 1. Loads the clean 20-cluster innate/myeloid object
## 2. Excludes clean clusters 16, 17, 18 from primary matching
##    but keeps them available as review controls
## 3. Defines Figure 6 paper/reference signatures
## 4. Calculates average expression by clean cluster
## 5. Converts expression to gene-wise Z scores
## 6. Scores every clean cluster against every paper signature
## 7. Ranks best and second-best matches
## 8. Calculates reciprocal matches
## 9. Produces heatmaps/dotplots
## 10. Creates final crosswalk tables for manual review
##
## IMPORTANT
## ---------------------------------------------------------
## No C-number labels are written back into the Seurat object.
## This is an evidence-generation step.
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
## 1. Reproducibility / memory-safe execution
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
  "Figure 6 paper-to-data crosswalk started: ",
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
    "No suitable cleaned myeloid object was found.\nChecked:\n",
    paste(
      input_candidates,
      collapse = "\n"
    )
  )
}


output_dir <- file.path(
  "output",
  "figure6A_paper_crosswalk"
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
  "figure6A_paper_crosswalk"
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


safe_zscore <- function(x) {
  
  if (
    length(x) < 2 ||
    sd(x, na.rm = TRUE) == 0 ||
    all(is.na(x))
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


## =========================================================
## 4. Load cleaned object
## =========================================================

message(
  "\n===== Loading cleaned Figure 6 object ====="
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
  "Clusters available: ",
  paste(
    all_clusters,
    collapse = ", "
  )
)


## =========================================================
## 5. Define primary and review clusters
## =========================================================

review_clusters <- c(
  "16",
  "17",
  "18"
)


primary_clusters <- setdiff(
  all_clusters,
  review_clusters
)


message(
  "Primary crosswalk clusters: ",
  paste(
    primary_clusters,
    collapse = ", "
  )
)

message(
  "Manual-review clusters: ",
  paste(
    review_clusters,
    collapse = ", "
  )
)


## =========================================================
## 6. PAPER / FIGURE 6 REFERENCE SIGNATURES
##
## IMPORTANT:
##
## C9, C13 and C16 have explicit textual support from
## the paper.
##
## For several macrophage/DC states, these signatures
## represent the marker framework visible in Figure 6B/C
## and should be treated as reconstruction signatures,
## not as independently validated cell-type definitions.
##
## We therefore preserve a source/confidence field below.
## =========================================================

paper_signatures <- list(
  
  ## -------------------------------------------------------
  ## Macrophage states
  ## -------------------------------------------------------
  
  C0 = c(
    "MARCO",
    "MRC1",
    "CD163"
  ),
  
  C1 = c(
    "APOE",
    "C1QA",
    "C1QB",
    "C1QC"
  ),
  
  C2 = c(
    "C1QA",
    "C1QB",
    "C1QC",
    "CD163"
  ),
  
  ## -------------------------------------------------------
  ## Conventional DC / macrophage states
  ## -------------------------------------------------------
  
  C3 = c(
    "CLEC9A",
    "CADM1",
    "XCR1",
    "FLT3",
    "DNASE1L3"
  ),
  
  C4 = c(
    "CXCL8",
    "IL1B",
    "S100A8",
    "S100A9"
  ),
  
  C5 = c(
    "FCER1A",
    "CD1C",
    "FLT3"
  ),
  
  C6 = c(
    "CCL3",
    "CCL4",
    "IL1B"
  ),
  
  C7 = c(
    "MRC1",
    "CD163",
    "FOLR2",
    "F13A1"
  ),
  
  C8 = c(
    "CD163",
    "MARCO",
    "MRC1"
  ),
  
  ## -------------------------------------------------------
  ## Explicit paper anchor:
  ##
  ## C9 Mac-IFN
  ## paper text: IFI27, ISG15, IFI6
  ## -------------------------------------------------------
  
  C9 = c(
    "IFI27",
    "ISG15",
    "IFI6",
    "IFIT3",
    "IFIT5",
    "IFIT2",
    "GBP2",
    "CXCL10",
    "MX1",
    "MX2"
  ),
  
  ## -------------------------------------------------------
  ## Additional IFN-responsive myeloid state
  ## -------------------------------------------------------
  
  C10 = c(
    "IFI27",
    "ISG15",
    "STAT1",
    "CXCL10"
  ),
  
  ## -------------------------------------------------------
  ## Dendritic-cell state
  ## -------------------------------------------------------
  
  C11 = c(
    "TMEM176A",
    "TMEM176B",
    "CD1C",
    "FLT3"
  ),
  
  ## -------------------------------------------------------
  ## Inflammatory monocyte state
  ## -------------------------------------------------------
  
  C12 = c(
    "S100A8",
    "S100A9",
    "FCN1",
    "VCAN",
    "SELL"
  ),
  
  ## -------------------------------------------------------
  ## Explicit paper identity:
  ##
  ## C13 pDC
  ## -------------------------------------------------------
  
  C13 = c(
    "GZMB",
    "JCHAIN",
    "IRF7",
    "TCF4",
    "IL3RA",
    "GZMB"
  ),
  
  ## -------------------------------------------------------
  ## Proliferative state
  ## -------------------------------------------------------
  
  C14 = c(
    "MKI67",
    "TOP2A",
    "STMN1",
    "UBE2C",
    "TYMS"
  ),
  
  ## -------------------------------------------------------
  ## Additional macrophage state
  ## -------------------------------------------------------
  
  C15 = c(
    "CD163",
    "C1QA",
    "C1QB",
    "C1QC",
    "MRC1"
  ),
  
  ## -------------------------------------------------------
  ## Explicit paper identity:
  ##
  ## C16 IDO+ cDC3
  ##
  ## TMEM176A/B + IDO1 are particularly important.
  ## -------------------------------------------------------
  
  C16 = c(
    "IDO1",
    "TMEM176A",
    "TMEM176B",
    "CD1C",
    "FCER1A",
    "FLT3",
    "STAT1",
    "CXCL10"
  )
)


## =========================================================
## 7. Paper/reference metadata
## =========================================================

paper_reference <- data.frame(
  
  paper_cluster = paste0(
    "C",
    0:16
  ),
  
  reference_identity = c(
    
    "MARCO-associated macrophage",
    "APOE/C1Q macrophage",
    "C1QC macrophage",
    "CLEC9A+ cDC1",
    "CXCL8/S100 inflammatory myeloid",
    "FCER1A/CD1C cDC2",
    "CCL3 activated macrophage",
    "MRC1/FOLR2 macrophage",
    "CD163 macrophage",
    "Mac-IFN",
    "IFN-responsive myeloid",
    "TMEM176A/B dendritic cell",
    "S100A9/FCN1 inflammatory monocyte",
    "pDC",
    "Proliferative myeloid",
    "CD163/C1QC macrophage",
    "IDO+ cDC3"
  ),
  
  reference_strength = c(
    
    "figure_marker_reconstruction",
    "figure_marker_reconstruction",
    "figure_marker_reconstruction",
    "figure_marker_reconstruction",
    "figure_marker_reconstruction",
    "figure_marker_reconstruction",
    "figure_marker_reconstruction",
    "figure_marker_reconstruction",
    "figure_marker_reconstruction",
    
    "explicit_paper_anchor",
    
    "figure_marker_reconstruction",
    "figure_marker_reconstruction",
    "figure_marker_reconstruction",
    
    "explicit_paper_identity",
    
    "figure_marker_reconstruction",
    "figure_marker_reconstruction",
    
    "explicit_paper_identity"
  ),
  
  stringsAsFactors = FALSE
)


paper_reference$signature_genes <- vapply(
  paper_reference$paper_cluster,
  function(x) {
    
    paste(
      unique(
        paper_signatures[[x]]
      ),
      collapse = "; "
    )
  },
  character(1)
)


write.csv(
  paper_reference,
  file.path(
    table_dir,
    "01_paper_reference_signatures.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 8. Determine available reference genes
## =========================================================

DefaultAssay(
  myeloid
) <- "RNA"


available_genes <- rownames(
  myeloid[["RNA"]]
)


signature_availability <- bind_rows(
  lapply(
    names(
      paper_signatures
    ),
    function(cl) {
      
      requested <- unique(
        paper_signatures[[cl]]
      )
      
      present <- intersect(
        requested,
        available_genes
      )
      
      missing <- setdiff(
        requested,
        available_genes
      )
      
      
      data.frame(
        
        paper_cluster = cl,
        
        requested_n = length(
          requested
        ),
        
        present_n = length(
          present
        ),
        
        coverage = length(
          present
        ) /
          length(
            requested
          ),
        
        present_genes = paste(
          present,
          collapse = "; "
        ),
        
        missing_genes = paste(
          missing,
          collapse = "; "
        ),
        
        stringsAsFactors = FALSE
      )
    }
  )
)


write.csv(
  signature_availability,
  file.path(
    table_dir,
    "02_signature_gene_availability.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 9. Normalize RNA if necessary
## =========================================================

## Join Seurat v5 layers if needed.

if (
  "JoinLayers" %in%
  getNamespaceExports(
    "SeuratObject"
  )
) {
  
  myeloid <- JoinLayers(
    myeloid,
    assay = "RNA"
  )
}


myeloid <- NormalizeData(
  myeloid,
  assay = "RNA",
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)


## =========================================================
## 10. Average RNA expression by OUR clean cluster
## =========================================================

Idents(
  myeloid
) <- "clean_cluster"


all_signature_genes <- unique(
  unlist(
    paper_signatures,
    use.names = FALSE
  )
)


all_signature_genes <- intersect(
  all_signature_genes,
  rownames(
    myeloid[["RNA"]]
  )
)


message(
  "Reference genes available for matching: ",
  length(
    all_signature_genes
  )
)


avg_expression_list <- AverageExpression(
  object = myeloid,
  assays = "RNA",
  features = all_signature_genes,
  group.by = "clean_cluster",
  layer = "data",
  verbose = FALSE
)


avg_expression <- avg_expression_list$RNA


write.csv(
  as.data.frame(
    avg_expression
  ),
  file.path(
    table_dir,
    "03_average_expression_reference_genes.csv"
  ),
  row.names = TRUE
)


## =========================================================
## 11. Gene-wise Z scoring
##
## For each reference gene, determine which OUR clusters
## express it relatively highly.
##
## This avoids high-abundance genes dominating scores.
## =========================================================

z_expression <- t(
  apply(
    as.matrix(
      avg_expression
    ),
    1,
    safe_zscore
  )
)


rownames(
  z_expression
) <- rownames(
  avg_expression
)


colnames(
  z_expression
) <- colnames(
  avg_expression
)


write.csv(
  as.data.frame(
    z_expression
  ),
  file.path(
    table_dir,
    "04_gene_zscores_by_clean_cluster.csv"
  ),
  row.names = TRUE
)


## =========================================================
## 12. Score PAPER signatures against OUR clusters
##
## score =
## mean gene-wise Z score across genes in the signature.
## =========================================================

crosswalk_scores <- bind_rows(
  lapply(
    names(
      paper_signatures
    ),
    function(paper_cl) {
      
      signature <- intersect(
        unique(
          paper_signatures[[paper_cl]]
        ),
        rownames(
          z_expression
        )
      )
      
      
      if (
        length(
          signature
        ) == 0L
      ) {
        
        return(NULL)
      }
      
      
      scores <- colMeans(
        z_expression[
          signature,
          ,
          drop = FALSE
        ],
        na.rm = TRUE
      )
      
      
      data.frame(
        
        paper_cluster = paper_cl,
        
        clean_cluster =
          names(scores),
        
        score =
          as.numeric(scores),
        
        n_signature_genes =
          length(signature),
        
        genes_used =
          paste(
            signature,
            collapse = "; "
          ),
        
        stringsAsFactors = FALSE
      )
    }
  )
)


crosswalk_scores <- crosswalk_scores |>
  mutate(
    clean_cluster =
      as.character(
        clean_cluster
      ),
    
    matching_set = ifelse(
      clean_cluster %in%
        review_clusters,
      "manual_review",
      "primary"
    )
  )


write.csv(
  crosswalk_scores,
  file.path(
    table_dir,
    "05_all_paper_to_clean_cluster_scores.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 13. Rank OUR clusters for each PAPER population
## =========================================================

primary_scores <- crosswalk_scores |>
  filter(
    matching_set == "primary"
  )


paper_ranked <- primary_scores |>
  group_by(
    paper_cluster
  ) |>
  arrange(
    desc(score),
    .by_group = TRUE
  ) |>
  mutate(
    paper_rank = row_number()
  ) |>
  ungroup()


write.csv(
  paper_ranked,
  file.path(
    table_dir,
    "06_ranked_clean_clusters_for_each_paper_cluster.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 14. Best + second-best PAPER -> OUR match
## =========================================================

paper_best <- paper_ranked |>
  filter(
    paper_rank <= 2
  ) |>
  select(
    paper_cluster,
    paper_rank,
    clean_cluster,
    score
  ) |>
  pivot_wider(
    names_from = paper_rank,
    values_from = c(
      clean_cluster,
      score
    ),
    names_prefix = "rank"
  )


names(
  paper_best
) <- gsub(
  "clean_cluster_rank1",
  "best_clean_cluster",
  names(
    paper_best
  )
)

names(
  paper_best
) <- gsub(
  "clean_cluster_rank2",
  "second_clean_cluster",
  names(
    paper_best
  )
)

names(
  paper_best
) <- gsub(
  "score_rank1",
  "best_score",
  names(
    paper_best
  )
)

names(
  paper_best
) <- gsub(
  "score_rank2",
  "second_score",
  names(
    paper_best
  )
)


paper_best$score_margin <-
  paper_best$best_score -
  paper_best$second_score


paper_best <- paper_reference |>
  left_join(
    paper_best,
    by = "paper_cluster"
  ) |>
  left_join(
    signature_availability |>
      select(
        paper_cluster,
        present_n,
        requested_n,
        coverage
      ),
    by = "paper_cluster"
  )


## =========================================================
## 15. Rank PAPER populations for each OUR cluster
##
## Reciprocal evidence:
## Which paper identity is the best match for each clean
## cluster?
## =========================================================

our_ranked <- primary_scores |>
  group_by(
    clean_cluster
  ) |>
  arrange(
    desc(score),
    .by_group = TRUE
  ) |>
  mutate(
    clean_rank = row_number()
  ) |>
  ungroup()


write.csv(
  our_ranked,
  file.path(
    table_dir,
    "07_ranked_paper_identities_for_each_clean_cluster.csv"
  ),
  row.names = FALSE
)


our_best <- our_ranked |>
  filter(
    clean_rank == 1
  ) |>
  select(
    clean_cluster,
    reciprocal_best_paper_cluster =
      paper_cluster,
    reciprocal_best_score =
      score
  )


## =========================================================
## 16. Reciprocal-match evaluation
##
## Strongest configuration:
##
## paper Cx says clean Y is best
## AND
## clean Y says paper Cx is best
## =========================================================

crosswalk <- paper_best |>
  left_join(
    our_best,
    by = c(
      "best_clean_cluster" =
        "clean_cluster"
    )
  ) |>
  mutate(
    
    reciprocal_match =
      paper_cluster ==
      reciprocal_best_paper_cluster,
    
    confidence = case_when(
      
      reference_strength ==
        "explicit_paper_anchor" &
        reciprocal_match ~
        "VERY_HIGH",
      
      reference_strength ==
        "explicit_paper_identity" &
        reciprocal_match ~
        "HIGH",
      
      reciprocal_match &
        score_margin >= 0.50 &
        coverage >= 0.60 ~
        "HIGH",
      
      reciprocal_match &
        score_margin >= 0.20 ~
        "MODERATE_HIGH",
      
      score_margin >= 0.50 &
        coverage >= 0.60 ~
        "MODERATE",
      
      TRUE ~
        "LOW_REVIEW"
    )
  )


write.csv(
  crosswalk,
  file.path(
    table_dir,
    "08_FINAL_paper_to_own_data_crosswalk.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 17. Detect collisions
##
## Multiple paper populations may currently choose the same
## OUR cluster. That is biologically important and should
## NOT be hidden.
## =========================================================

collision_table <- crosswalk |>
  count(
    best_clean_cluster,
    name =
      "n_paper_clusters_using_same_clean_cluster"
  ) |>
  filter(
    n_paper_clusters_using_same_clean_cluster > 1
  )


write.csv(
  collision_table,
  file.path(
    table_dir,
    "09_crosswalk_collisions.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 18. Crosswalk heatmap
##
## Rows = PAPER Figure 6 clusters
## Columns = OUR clean clusters
## =========================================================

heatmap_data <- primary_scores |>
  mutate(
    
    paper_cluster = factor(
      paper_cluster,
      levels = paste0(
        "C",
        0:16
      )
    ),
    
    clean_cluster = factor(
      clean_cluster,
      levels = primary_clusters
    )
  )


crosswalk_heatmap <- ggplot(
  heatmap_data,
  aes(
    x = clean_cluster,
    y = paper_cluster,
    fill = score
  )
) +
  
  geom_tile(
    colour = "white",
    linewidth = 0.3
  ) +
  
  geom_text(
    aes(
      label = sprintf(
        "%.2f",
        score
      )
    ),
    size = 2.6
  ) +
  
  scale_fill_gradient2(
    midpoint = 0
  ) +
  
  labs(
    title =
      "Paper Figure 6 signatures vs our clean myeloid clusters",
    subtitle =
      "Higher score = stronger transcriptional match",
    x =
      "Our clean cluster",
    y =
      "Paper Figure 6 cluster",
    fill =
      "Signature\nscore"
  ) +
  
  theme_classic() +
  
  theme(
    axis.text.x = element_text(
      size = 9
    ),
    
    axis.text.y = element_text(
      size = 9
    )
  )


save_pdf(
  file.path(
    plot_dir,
    "01_paper_to_clean_cluster_crosswalk_heatmap.pdf"
  ),
  crosswalk_heatmap,
  width = 15,
  height = 11
)


## =========================================================
## 19. Best-match score-margin plot
## =========================================================

margin_plot_data <- crosswalk |>
  mutate(
    paper_cluster = factor(
      paper_cluster,
      levels = paste0(
        "C",
        0:16
      )
    )
  )


margin_plot <- ggplot(
  margin_plot_data,
  aes(
    x = paper_cluster,
    y = score_margin
  )
) +
  
  geom_col() +
  
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  
  labs(
    title =
      "Separation between best and second-best clean-cluster match",
    x =
      "Paper Figure 6 cluster",
    y =
      "Best score - second-best score"
  ) +
  
  theme_classic()


save_pdf(
  file.path(
    plot_dir,
    "02_best_vs_second_best_score_margin.pdf"
  ),
  margin_plot,
  width = 12,
  height = 7
)


## =========================================================
## 20. Paper-signature DotPlot
##
## This gives us the visual biological check corresponding
## directly to the signature matrix used in the crosswalk.
## =========================================================

signature_dotplot_list <- lapply(
  paper_signatures,
  function(x) {
    
    intersect(
      unique(x),
      rownames(
        myeloid[["RNA"]]
      )
    )
  }
)


## Remove duplicate genes between signature blocks so
## DotPlot does not throw duplicate factor-level errors.

seen <- character(0)


signature_dotplot_unique <- lapply(
  signature_dotplot_list,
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


signature_dotplot_unique <-
  signature_dotplot_unique[
    lengths(
      signature_dotplot_unique
    ) > 0
  ]


DefaultAssay(
  myeloid
) <- "RNA"


Idents(
  myeloid
) <- "clean_cluster"


paper_dotplot <- DotPlot(
  object = myeloid,
  features =
    signature_dotplot_unique,
  assay = "RNA",
  group.by =
    "clean_cluster"
) +
  
  RotatedAxis() +
  
  labs(
    title =
      "Paper Figure 6 reference signatures in our clean clusters",
    x =
      "Paper/reference marker genes",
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
    "03_paper_signature_dotplot.pdf"
  ),
  paper_dotplot,
  width = 28,
  height = 11
)


## =========================================================
## 21. Manual-review clusters 16/17/18
##
## Score them against the same signatures without allowing
## them to define the primary crosswalk.
## =========================================================

review_scores <- crosswalk_scores |>
  filter(
    matching_set ==
      "manual_review"
  ) |>
  group_by(
    clean_cluster
  ) |>
  arrange(
    desc(score),
    .by_group = TRUE
  ) |>
  mutate(
    rank = row_number()
  ) |>
  ungroup()


write.csv(
  review_scores,
  file.path(
    table_dir,
    "10_review_clusters_16_17_18_signature_scores.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 22. Final review template
##
## This is the file we will ultimately use to freeze the
## mapping after manual inspection.
## =========================================================

manual_template <- crosswalk |>
  select(
    paper_cluster,
    reference_identity,
    reference_strength,
    signature_genes,
    best_clean_cluster,
    best_score,
    second_clean_cluster,
    second_score,
    score_margin,
    coverage,
    reciprocal_match,
    confidence
  ) |>
  mutate(
    
    final_clean_cluster =
      "",
    
    final_identity =
      "",
    
    final_confidence =
      "",
    
    reviewer_notes =
      ""
  )


write.csv(
  manual_template,
  file.path(
    table_dir,
    "11_FINAL_manual_crosswalk_review_template.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 23. Save scored object
##
## No annotation mapping is changed.
## =========================================================

saveRDS(
  myeloid,
  file.path(
    checkpoint_dir,
    "01_myeloid_paper_crosswalk_scored.rds"
  )
)


## =========================================================
## 24. Console summary
## =========================================================

console_table <- crosswalk |>
  select(
    paper_cluster,
    reference_identity,
    best_clean_cluster,
    best_score,
    second_clean_cluster,
    second_score,
    score_margin,
    reciprocal_match,
    confidence
  )


message(
  "\n===== PAPER -> OWN DATA CROSSWALK ====="
)


print(
  as.data.frame(
    console_table
  ),
  row.names = FALSE
)


if (
  nrow(
    collision_table
  ) > 0
) {
  
  message(
    "\nWARNING: Crosswalk collisions detected."
  )
  
  print(
    as.data.frame(
      collision_table
    ),
    row.names = FALSE
  )
  
} else {
  
  message(
    "\nNo duplicate best-cluster assignments detected."
  )
}


## =========================================================
## 25. Finish
## =========================================================

plan(
  sequential
)


message(
  "\n=================================================="
)

message(
  "FIGURE 6 PAPER-TO-DATA CROSSWALK COMPLETE"
)

message(
  "Primary clean clusters evaluated: ",
  length(
    primary_clusters
  )
)

message(
  "Paper signatures evaluated: ",
  length(
    paper_signatures
  )
)

message(
  "\nMost important output:"
)

message(
  file.path(
    table_dir,
    "08_FINAL_paper_to_own_data_crosswalk.csv"
  )
)

message(
  file.path(
    plot_dir,
    "01_paper_to_clean_cluster_crosswalk_heatmap.pdf"
  )
)

message(
  file.path(
    plot_dir,
    "03_paper_signature_dotplot.pdf"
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