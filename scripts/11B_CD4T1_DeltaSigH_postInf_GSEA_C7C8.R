############################################################
## 11B_CD4T1_DeltaSigH_postInf_GSEA_C7C8.R
##
## RUN ON UCT HPC
##
## CD4+ T cells-1
## DeltaSigH_postInf vs Unvaccinated_postInf
##
## ## Preranked GSEA using:
##
##   Human MSigDB C7/C8 gene sets projected by msigdbr
##   to Macaca mulatta gene symbols, followed by restriction
##   to genes represented in the Macaca fascicularis
##   CD4+ T-cell edgeR ranked universe:
##
##   C7 Immunologic Signatures
##   C8 Cell-Type Signatures
##
## NO INTERNET REQUIRED
############################################################


## =========================================================
## 0. Packages
## =========================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(fgsea)
})


## =========================================================
## 1. Project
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
## 2. Input files
## =========================================================

de_file <- file.path(
  "output",
  "pseudobulk",
  "edgeR_min10",
  "CD4_T_cells_1",
  "DE_DeltaSigH_postInf_vs_Unvaccinated_postInf.csv"
)


mapping_dir <- file.path(
  "data",
  "MSigDB_NHP_mapping"
)


c7_file <- file.path(
  mapping_dir,
  "06_C7_NHP_gene_sets.rds"
)


c8_file <- file.path(
  mapping_dir,
  "07_C8_NHP_gene_sets.rds"
)


pathway_mapping_qc_file <- file.path(
  mapping_dir,
  "09_pathway_mapping_QC.csv"
)


required_files <- c(
  de_file,
  c7_file,
  c8_file,
  pathway_mapping_qc_file
)


missing_files <- required_files[
  !file.exists(required_files)
]


if (length(missing_files) > 0L) {
  
  stop(
    paste0(
      "Required files missing:\n",
      paste(
        missing_files,
        collapse = "\n"
      )
    )
  )
}


## =========================================================
## 3. Output
## =========================================================

output_dir <- file.path(
  "output",
  "lymphoid_GSEA",
  "CD4_T_cells_1",
  "DeltaSigH_postInf_vs_Unvaccinated_postInf"
)


table_dir <- file.path(
  output_dir,
  "tables"
)


plot_dir <- file.path(
  output_dir,
  "plots"
)


enrichment_dir <- file.path(
  plot_dir,
  "enrichment_curves"
)


dir.create(
  table_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


dir.create(
  enrichment_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


## =========================================================
## 4. Settings
## =========================================================

set.seed(12345)

min_size <- 15
max_size <- 500

padj_threshold <- 0.05

top_n_up <- 15
top_n_down <- 15

top_n_enrichment <- 5


## =========================================================
## 5. Read edgeR results
## =========================================================

de <- read.csv(
  de_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


cat(
  "\nedgeR rows: ",
  nrow(de),
  "\n",
  sep = ""
)


## =========================================================
## 6. Identify gene column
## =========================================================

gene_candidates <- c(
  "gene",
  "Gene",
  "genes",
  "GeneID",
  "feature",
  "Feature",
  "X"
)


gene_col <- gene_candidates[
  gene_candidates %in%
    colnames(de)
][1]


if (is.na(gene_col)) {
  
  stop(
    paste0(
      "Could not identify gene column.\n",
      "Available columns:\n",
      paste(
        colnames(de),
        collapse = ", "
      )
    )
  )
}


de$gene <- as.character(
  de[[gene_col]]
)


if (!all(
  c("logFC", "PValue") %in%
  colnames(de)
)) {
  
  stop(
    "edgeR table must contain logFC and PValue."
  )
}


de$logFC <- as.numeric(
  de$logFC
)


de$PValue <- as.numeric(
  de$PValue
)


## =========================================================
## 7. Ranking statistic
##
## Preferred:
##   sign(logFC) * sqrt(F)
##
## Fallback:
##   sign(logFC) * -log10(PValue)
## =========================================================

if ("F" %in% colnames(de)) {
  
  de$F <- as.numeric(
    de$F
  )
  
  
  de$rank_stat <-
    sign(de$logFC) *
    sqrt(
      pmax(
        de$F,
        0
      )
    )
  
  
  ranking_method <-
    "sign(logFC) * sqrt(edgeR QL F statistic)"
  
  
} else {
  
  de$rank_stat <-
    sign(de$logFC) *
    -log10(
      pmax(
        de$PValue,
        .Machine$double.xmin
      )
    )
  
  
  ranking_method <-
    "sign(logFC) * -log10(PValue)"
}


## =========================================================
## 8. Ranked gene universe
## =========================================================

rank_df <- de |>
  filter(
    !is.na(gene),
    gene != "",
    !is.na(rank_stat),
    is.finite(rank_stat)
  ) |>
  arrange(
    desc(abs(rank_stat))
  ) |>
  distinct(
    gene,
    .keep_all = TRUE
  )


ranks <- rank_df$rank_stat

names(ranks) <- rank_df$gene


ranks <- sort(
  ranks,
  decreasing = TRUE
)

n_ties <- sum(duplicated(ranks))

cat(
  "Duplicated ranking statistics: ",
  n_ties,
  " (",
  round(100 * n_ties / length(ranks), 2),
  "%)\n",
  sep = ""
)

cat(
  "\nRanked NHP genes: ",
  length(ranks),
  "\n",
  sep = ""
)


write.csv(
  rank_df,
  file.path(
    table_dir,
    "01_ranked_NHP_gene_list.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 9. Load NHP-adapted C7/C8
## =========================================================

C7_NHP <- readRDS(
  c7_file
)


C8_NHP <- readRDS(
  c8_file
)


cat(
  "\nNHP C7 pathways loaded: ",
  length(C7_NHP),
  "\n",
  sep = ""
)


cat(
  "NHP C8 pathways loaded: ",
  length(C8_NHP),
  "\n",
  sep = ""
)


## =========================================================
## 10. Restrict pathways to genes actually present
##     in this CD4 T-cell edgeR universe
## =========================================================

restrict_pathways <- function(
    pathways,
    universe
) {
  
  lapply(
    pathways,
    function(x) {
      intersect(
        unique(x),
        universe
      )
    }
  )
}


C7_detected <- restrict_pathways(
  C7_NHP,
  names(ranks)
)


C8_detected <- restrict_pathways(
  C8_NHP,
  names(ranks)
)


## =========================================================
## 11. Dataset-specific pathway QC
## =========================================================

make_detection_qc <- function(
    pathways_original,
    pathways_detected,
    collection
) {
  
  tibble(
    
    collection =
      collection,
    
    pathway =
      names(pathways_original),
    
    nhp_orthologue_count =
      vapply(
        pathways_original,
        function(x) {
          length(
            unique(x)
          )
        },
        integer(1)
      ),
    
    nhp_detected_count =
      vapply(
        pathways_detected,
        function(x) {
          length(
            unique(x)
          )
        },
        integer(1)
      )
    
  ) |>
    mutate(
      
      detected_percent =
        ifelse(
          nhp_orthologue_count > 0,
          100 *
            nhp_detected_count /
            nhp_orthologue_count,
          NA_real_
        ),
      
      eligible_fgsea =
        nhp_detected_count >= min_size &
        nhp_detected_count <= max_size
    )
}


qc_c7 <- make_detection_qc(
  C7_NHP,
  C7_detected,
  "C7"
)


qc_c8 <- make_detection_qc(
  C8_NHP,
  C8_detected,
  "C8"
)


detection_qc <- bind_rows(
  qc_c7,
  qc_c8
)


## Add original human mapping information

mapping_qc <- read.csv(
  pathway_mapping_qc_file,
  stringsAsFactors = FALSE
)


detection_qc <- detection_qc |>
  left_join(
    mapping_qc,
    by = c(
      "collection",
      "pathway"
    ),
    suffix = c(
      "_dataset",
      "_mapping"
    )
  )


write.csv(
  detection_qc,
  file.path(
    table_dir,
    "02_pathway_NHP_detection_QC.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 12. Global overlap QC
## =========================================================

global_qc <- tibble(
  
  collection =
    c(
      "C7",
      "C8"
    ),
  
  ranked_NHP_genes =
    length(ranks),
  
  NHP_gene_set_genes =
    c(
      length(
        unique(
          unlist(
            C7_NHP,
            use.names = FALSE
          )
        )
      ),
      length(
        unique(
          unlist(
            C8_NHP,
            use.names = FALSE
          )
        )
      )
    ),
  
  overlapping_ranked_genes =
    c(
      length(
        intersect(
          names(ranks),
          unique(
            unlist(
              C7_NHP,
              use.names = FALSE
            )
          )
        )
      ),
      length(
        intersect(
          names(ranks),
          unique(
            unlist(
              C8_NHP,
              use.names = FALSE
            )
          )
        )
      )
    ),
  
  eligible_pathways =
    c(
      sum(qc_c7$eligible_fgsea),
      sum(qc_c8$eligible_fgsea)
    )
)


global_qc <- global_qc |>
  mutate(
    
    ranked_gene_overlap_percent =
      100 *
      overlapping_ranked_genes /
      ranked_NHP_genes
  )


write.csv(
  global_qc,
  file.path(
    table_dir,
    "03_global_gene_set_overlap_QC.csv"
  ),
  row.names = FALSE
)


cat(
  "\nDataset-specific mapping QC:\n"
)

print(
  global_qc
)


## =========================================================
## 13. Run fgsea
## =========================================================

run_fgsea <- function(
    pathways,
    collection
) {
  
  cat(
    "\nRunning ",
    collection,
    " fgsea...\n",
    sep = ""
  )
  
  
  result <- fgseaMultilevel(
    
    pathways = pathways,
    
    stats = ranks,
    
    minSize = min_size,
    
    maxSize = max_size,
    
    eps = 0
    
  )
  
  
  result <- as.data.frame(
    result
  )
  
  
  result$collection <-
    collection
  
  
  result |>
    arrange(
      padj,
      desc(abs(NES))
    )
}


fgsea_c7 <- run_fgsea(
  C7_detected,
  "C7"
)


fgsea_c8 <- run_fgsea(
  C8_detected,
  "C8"
)


## =========================================================
## 14. Add pathway mapping/detection QC to GSEA
## =========================================================

fgsea_c7 <- fgsea_c7 |>
  left_join(
    detection_qc |>
      filter(
        collection == "C7"
      ),
    by = c(
      "collection",
      "pathway"
    )
  )


fgsea_c8 <- fgsea_c8 |>
  left_join(
    detection_qc |>
      filter(
        collection == "C8"
      ),
    by = c(
      "collection",
      "pathway"
    )
  )


## =========================================================
## 15. CSV helper
## =========================================================

flatten_fgsea <- function(x) {
  
  y <- x
  
  
  if (
    "leadingEdge" %in%
    colnames(y)
  ) {
    
    y$leadingEdge <- vapply(
      
      y$leadingEdge,
      
      function(z) {
        
        paste(
          z,
          collapse = ";"
        )
      },
      
      character(1)
    )
  }
  
  
  y
}


## =========================================================
## 16. Save all results
## =========================================================

write.csv(
  flatten_fgsea(fgsea_c7),
  file.path(
    table_dir,
    "04_C7_fgsea_all_results.csv"
  ),
  row.names = FALSE
)


write.csv(
  flatten_fgsea(fgsea_c8),
  file.path(
    table_dir,
    "05_C8_fgsea_all_results.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 17. Significant results
## =========================================================

sig_c7 <- fgsea_c7 |>
  filter(
    !is.na(padj),
    padj < padj_threshold
  )


sig_c8 <- fgsea_c8 |>
  filter(
    !is.na(padj),
    padj < padj_threshold
  )


write.csv(
  flatten_fgsea(sig_c7),
  file.path(
    table_dir,
    "06_C7_fgsea_FDR05.csv"
  ),
  row.names = FALSE
)


write.csv(
  flatten_fgsea(sig_c8),
  file.path(
    table_dir,
    "07_C8_fgsea_FDR05.csv"
  ),
  row.names = FALSE
)


cat(
  "\nC7 FDR < 0.05: ",
  nrow(sig_c7),
  "\n",
  sep = ""
)


cat(
  "C8 FDR < 0.05: ",
  nrow(sig_c8),
  "\n",
  sep = ""
)


## =========================================================
## 18. Plot helpers
## =========================================================

clean_pathway <- function(x) {
  
  gsub(
    "_",
    " ",
    x
  )
}


select_top <- function(
    fg
) {
  
  sig <- fg |>
    filter(
      !is.na(padj),
      padj < padj_threshold
    )
  
  
  up <- sig |>
    filter(
      NES > 0
    ) |>
    arrange(
      desc(NES)
    ) |>
    slice_head(
      n = top_n_up
    )
  
  
  down <- sig |>
    filter(
      NES < 0
    ) |>
    arrange(
      NES
    ) |>
    slice_head(
      n = top_n_down
    )
  
  
  bind_rows(
    down,
    up
  )
}


make_nes_plot <- function(
    fg,
    collection
) {
  
  d <- select_top(
    fg
  )
  
  
  if (nrow(d) == 0L) {
    
    warning(
      "No FDR < 0.05 pathways for ",
      collection
    )
    
    return(NULL)
  }
  
  
  d <- d |>
    mutate(
      
      pathway_label =
        clean_pathway(
          pathway
        ),
      
      pathway_label =
        factor(
          pathway_label,
          levels =
            pathway_label[
              order(NES)
            ]
        )
    )
  
  
  ggplot(
    d,
    aes(
      x = NES,
      y = pathway_label
    )
  ) +
    
    geom_col(
      aes(
        fill =
          padj < padj_threshold
      ),
      width = 0.82
    ) +
    
    geom_vline(
      xintercept = 0,
      linewidth = 0.45
    ) +
    
    scale_fill_manual(
      
      values = c(
        "FALSE" = "#F8766D",
        "TRUE" = "#00BFC4"
      ),
      
      name =
        "FDR < 0.05"
    ) +
    
    labs(
      
      title =
        paste0(
          "MSigDB ",
          collection
        ),
      
      subtitle =
        paste0(
          "CD4+ T cells-1 | ",
          "DeltaSigH post-infection vs ",
          "Unvaccinated post-infection"
        ),
      
      x =
        "Normalized Enrichment Score",
      
      y =
        "Gene set"
    ) +
    
    theme_minimal(
      base_size = 10
    ) +
    
    theme(
      
      panel.grid.major.y =
        element_blank(),
      
      axis.text.y =
        element_text(
          size = 7
        ),
      
      plot.title =
        element_text(
          face = "bold"
        )
    )
}


## =========================================================
## 19. NES plots
## =========================================================

p_c7 <- make_nes_plot(
  fgsea_c7,
  "C7 Immunologic Signatures"
)


p_c8 <- make_nes_plot(
  fgsea_c8,
  "C8 Cell-Type Signatures"
)


if (!is.null(p_c7)) {
  
  ggsave(
    file.path(
      plot_dir,
      "01_C7_NES_summary.pdf"
    ),
    p_c7,
    width = 13,
    height = 9,
    useDingbats = FALSE
  )
}


if (!is.null(p_c8)) {
  
  ggsave(
    file.path(
      plot_dir,
      "02_C8_NES_summary.pdf"
    ),
    p_c8,
    width = 13,
    height = 9,
    useDingbats = FALSE
  )
}


## =========================================================
## 20. Enrichment curves
## =========================================================

save_curves <- function(
    fg,
    pathways,
    collection
) {
  
  sig <- fg |>
    filter(
      !is.na(padj),
      padj < padj_threshold
    )
  
  
  if (nrow(sig) == 0L) {
    
    return(
      invisible(NULL)
    )
  }
  
  
  selected <- bind_rows(
    
    sig |>
      filter(
        NES > 0
      ) |>
      arrange(
        padj,
        desc(NES)
      ) |>
      slice_head(
        n = top_n_enrichment
      ),
    
    sig |>
      filter(
        NES < 0
      ) |>
      arrange(
        padj,
        NES
      ) |>
      slice_head(
        n = top_n_enrichment
      )
  )
  
  
  for (
    i in seq_len(
      nrow(selected)
    )
  ) {
    
    pathway_name <-
      selected$pathway[i]
    
    
    p <- plotEnrichment(
      
      pathways[[pathway_name]],
      
      ranks
      
    ) +
      
      labs(
        
        title =
          clean_pathway(
            pathway_name
          ),
        
        subtitle =
          paste0(
            collection,
            " | NES = ",
            round(
              selected$NES[i],
              2
            ),
            " | FDR = ",
            signif(
              selected$padj[i],
              3
            )
          ),
        
        x =
          "Rank in ordered NHP gene list",
        
        y =
          "Running enrichment score"
      ) +
      
      theme_classic(
        base_size = 11
      )
    
    
    safe_name <- gsub(
      "[^A-Za-z0-9_-]+",
      "_",
      pathway_name
    )
    
    
    ggsave(
      
      file.path(
        enrichment_dir,
        paste0(
          collection,
          "__",
          safe_name,
          ".pdf"
        )
      ),
      
      p,
      
      width = 9,
      height = 6,
      
      useDingbats = FALSE
    )
  }
  
  
  selected
}


selected_c7 <- save_curves(
  fgsea_c7,
  C7_detected,
  "C7"
)


selected_c8 <- save_curves(
  fgsea_c8,
  C8_detected,
  "C8"
)


## =========================================================
## 21. Leading-edge genes
## =========================================================

extract_leading_edge <- function(
    fg,
    collection
) {
  
  sig <- fg |>
    filter(
      !is.na(padj),
      padj < padj_threshold
    )
  
  
  if (nrow(sig) == 0L) {
    
    return(
      tibble()
    )
  }
  
  
  bind_rows(
    
    lapply(
      
      seq_len(
        nrow(sig)
      ),
      
      function(i) {
        
        tibble(
          
          collection =
            collection,
          
          pathway =
            sig$pathway[i],
          
          NES =
            sig$NES[i],
          
          padj =
            sig$padj[i],
          
          gene =
            sig$leadingEdge[[i]]
        )
      }
    )
  )
}


leading_edges <- bind_rows(
  
  extract_leading_edge(
    fgsea_c7,
    "C7"
  ),
  
  extract_leading_edge(
    fgsea_c8,
    "C8"
  )
)


write.csv(
  leading_edges,
  file.path(
    table_dir,
    "08_significant_pathway_leading_edge_genes.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 22. Notes
## =========================================================

writeLines(
  
  c(
    
    "Cell type: CD4+ T cells-1",
    
    paste0(
      "Contrast: DeltaSigH_postInf_vs_Unvaccinated_postInf"
    ),
    
    paste0(
      "Ranking method: ",
      ranking_method
    ),
    
    paste0(
      "Ranked NHP genes: ",
      length(ranks)
    ),
    
    paste0(
      "fgsea minSize: ",
      min_size
    ),
    
    paste0(
      "fgsea maxSize: ",
      max_size
    ),
    
    paste0(
      "Significance threshold: FDR < ",
      padj_threshold
    ),
    
    "",
    
    paste0(
      "Human MSigDB C7/C8 gene sets were projected to ",
      "Macaca mulatta gene symbols using msigdbr."
    ),
    
    paste0(
      "The experimental transcriptomic dataset is Macaca fascicularis. ",
      "Projected gene sets were subsequently restricted to genes ",
      "represented in the Macaca fascicularis CD4+ T-cell edgeR ",
      "ranked universe."
    ),
    
    paste0(
      "Positive NES = enrichment toward DeltaSigH_postInf."
    ),
    
    paste0(
      "Negative NES = enrichment toward Unvaccinated_postInf."
    )
    
  ),
  
  file.path(
    table_dir,
    "09_analysis_notes.txt"
  )
)
## =========================================================
## 23. Session information
## =========================================================

sink(
  file.path(
    table_dir,
    "10_sessionInfo.txt"
  )
)

print(
  sessionInfo()
)

sink()


## =========================================================
## 24. Final report
## =========================================================

cat(
  "\n===============================================\n"
)

cat(
  "NHP-ADAPTED C7/C8 GSEA COMPLETE\n"
)

cat(
  "===============================================\n"
)


cat(
  "\nRanking: ",
  ranking_method,
  "\n",
  sep = ""
)


cat(
  "Ranked genes: ",
  length(ranks),
  "\n",
  sep = ""
)


cat(
  "C7 pathways tested: ",
  nrow(fgsea_c7),
  "\n",
  sep = ""
)


cat(
  "C7 FDR < 0.05: ",
  nrow(sig_c7),
  "\n",
  sep = ""
)


cat(
  "C8 pathways tested: ",
  nrow(fgsea_c8),
  "\n",
  sep = ""
)


cat(
  "C8 FDR < 0.05: ",
  nrow(sig_c8),
  "\n",
  sep = ""
)


cat(
  "\nOutput:\n  ",
  output_dir,
  "\n",
  sep = ""
)


cat(
  "\n===============================================\n"
)