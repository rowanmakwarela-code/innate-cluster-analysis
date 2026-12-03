############################################################
## 12_reproduce_Figure6B_heatmap.R
##
## Reimagined Figure 6B
##
## Columns = 17 independently derived myeloid clusters
## Rows    = canonical Figure 6B marker genes
##
## Genes are hierarchically clustered according to their
## expression profiles across the 17 clusters.
##
## Colour represents gene-wise relative expression:
##
##   Blue  = relatively low expression
##   White = average expression
##   Red   = relatively high expression
##
## IMPORTANT:
## This is NOT treatment differential expression.
## "High" and "low" refer to relative expression of each
## marker across clusters.
############################################################


## =========================================================
## 0. Packages
## =========================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})


## =========================================================
## 1. Input
## =========================================================

input_file <- "~/Documents/PostDoc/2025/others/Ian/IAN/NHP_project/Myeloid clusters/Figure6BC_local/Figure6BC_myeloid17_compact.rds"


if (!file.exists(input_file)) {
  
  stop(
    "Cannot find input object: ",
    input_file
  )
}


obj <- readRDS(
  input_file
)


DefaultAssay(obj) <- "RNA"


## =========================================================
## 2. Define our 17 myeloid clusters
## =========================================================

cluster_order <- c(
  "0", "1", "2", "3", "4", "5",
  "6", "7", "8", "9", "10", "11",
  "12", "13", "14", "15", "19"
)


if (!"figure6_cluster" %in% colnames(obj@meta.data)) {
  
  stop(
    "Metadata column 'figure6_cluster' is absent."
  )
}


obj$figure6_cluster <- factor(
  as.character(obj$figure6_cluster),
  levels = cluster_order
)


Idents(obj) <- "figure6_cluster"


cat(
  "\n============================================\n"
)

cat(
  "CELL DISTRIBUTION\n"
)

cat(
  "============================================\n"
)


print(
  table(
    obj$figure6_cluster,
    useNA = "ifany"
  )
)


## =========================================================
## 3. Validate all 17 clusters
## =========================================================

observed_clusters <- names(
  table(
    obj$figure6_cluster
  )
)


observed_clusters <- observed_clusters[
  table(obj$figure6_cluster) > 0
]


missing_clusters <- setdiff(
  cluster_order,
  observed_clusters
)


if (length(missing_clusters) > 0) {
  
  stop(
    "Expected 17 clusters but the following are absent: ",
    paste(
      missing_clusters,
      collapse = ", "
    )
  )
}


cat(
  "\nAll 17 intended myeloid clusters are present.\n"
)


## =========================================================
## 4. Canonical Figure 6B markers
## =========================================================

paper_markers <- c(
  
  ## Macrophage / myeloid
  "APOE",
  "C1QC",
  "MRC1",
  "CD163",
  "S100A9",
  "MARCO",
  
  ## Proliferation
  "MKI67",
  
  ## Inflammatory
  "CXCL8",
  "IL1B",
  "CCL3",
  
  ## pDC-associated
  "GZMB",
  "IRF7",
  "JCHAIN",
  "DERL3",
  
  ## Dendritic-cell-associated
  "CLEC9A",
  "FCER1A",
  "CD1C",
  "FLT3",
  "TMEM176A",
  "TMEM176B",
  "IDO1",
  
  ## IFN response
  "ISG15",
  "IFI27",
  "IFI6"
)


## =========================================================
## 5. Check marker availability
## =========================================================

available_markers <- paper_markers[
  paper_markers %in% rownames(obj)
]


missing_markers <- setdiff(
  paper_markers,
  available_markers
)


cat(
  "\nCanonical markers requested: ",
  length(paper_markers),
  "\n",
  sep = ""
)


cat(
  "Canonical markers available: ",
  length(available_markers),
  "\n",
  sep = ""
)


if (length(missing_markers) > 0) {
  
  cat(
    "\nMissing markers:\n"
  )
  
  print(
    missing_markers
  )
}


if (length(available_markers) < 2L) {
  
  stop(
    "Fewer than two canonical markers are available."
  )
}


## =========================================================
## 6. Calculate average normalized RNA expression
## =========================================================

cat(
  "\n============================================\n"
)

cat(
  "CALCULATING AVERAGE EXPRESSION\n"
)

cat(
  "============================================\n"
)


avg_raw <- AverageExpression(
  obj,
  assays = "RNA",
  features = available_markers,
  group.by = "figure6_cluster",
  layer = "data",
  verbose = FALSE
)$RNA


cat(
  "\nRaw average-expression matrix: ",
  nrow(avg_raw),
  " genes x ",
  ncol(avg_raw),
  " clusters\n",
  sep = ""
)


cat(
  "\nCluster names returned by Seurat:\n"
)


print(
  colnames(avg_raw)
)


## =========================================================
## 7. Fix Seurat's numeric-cluster prefix
##
## Seurat converts:
##
##     0  -> g0
##     1  -> g1
##     ...
##     19 -> g19
##
## Strip a leading "g" ONLY when followed entirely by
## numeric characters.
## =========================================================

colnames(avg_raw) <- sub(
  "^g(?=[0-9]+$)",
  "",
  colnames(avg_raw),
  perl = TRUE
)


cat(
  "\nCluster names after removing Seurat prefix:\n"
)


print(
  colnames(avg_raw)
)


## =========================================================
## 8. Validate cluster names after correction
## =========================================================

available_clusters <- cluster_order[
  cluster_order %in% colnames(avg_raw)
]


if (length(available_clusters) != length(cluster_order)) {
  
  missing_after_aggregation <- setdiff(
    cluster_order,
    colnames(avg_raw)
  )
  
  stop(
    "Expected ",
    length(cluster_order),
    " clusters after aggregation but found ",
    length(available_clusters),
    ". Missing: ",
    paste(
      missing_after_aggregation,
      collapse = ", "
    )
  )
}


cat(
  "\nAll ",
  length(available_clusters),
  " clusters recovered after aggregation.\n",
  sep = ""
)


## =========================================================
## 9. Construct final average-expression matrix
## =========================================================

avg <- avg_raw[
  available_markers,
  available_clusters,
  drop = FALSE
]


cat(
  "\nFinal average-expression matrix: ",
  nrow(avg),
  " genes x ",
  ncol(avg),
  " clusters\n",
  sep = ""
)


stopifnot(
  nrow(avg) >= 2L,
  ncol(avg) == 17L
)


## =========================================================
## 10. Save unscaled average-expression matrix
## =========================================================

write.csv(
  avg,
  "Figure6B_average_expression_matrix.csv"
)


## =========================================================
## 11. Gene-wise Z-score
##
## Each marker is standardized ACROSS clusters.
##
## Therefore:
##
## Z > 0:
## expression above that marker's mean across clusters
##
## Z < 0:
## expression below that marker's mean across clusters
##
## Z = 0:
## expression approximately equal to that marker's mean
##
## This permits different genes with very different
## expression ranges to be displayed on the same heatmap.
## =========================================================

z_mat <- t(
  scale(
    t(
      as.matrix(avg)
    )
  )
)


cat(
  "\nInitial Z-score matrix: ",
  nrow(z_mat),
  " genes x ",
  ncol(z_mat),
  " clusters\n",
  sep = ""
)


## =========================================================
## 12. Detect genes with undefined variance
## =========================================================

finite_gene <- apply(
  z_mat,
  1,
  function(x) {
    all(
      is.finite(x)
    )
  }
)


if (any(!finite_gene)) {
  
  cat(
    "\nRemoving markers with zero/undefined variance:\n"
  )
  
  
  print(
    rownames(z_mat)[
      !finite_gene
    ]
  )
  
  
  z_mat <- z_mat[
    finite_gene,
    ,
    drop = FALSE
  ]
  
  
  avg <- avg[
    rownames(z_mat),
    ,
    drop = FALSE
  ]
}


if (
  nrow(z_mat) < 2L ||
  ncol(z_mat) < 2L
) {
  
  stop(
    "Z-score matrix is too small for clustering."
  )
}


cat(
  "\nFinal Z-score matrix: ",
  nrow(z_mat),
  " genes x ",
  ncol(z_mat),
  " clusters\n",
  sep = ""
)


## =========================================================
## 13. Save complete Z-score matrix
## =========================================================

write.csv(
  z_mat,
  "Figure6B_gene_Zscore_matrix.csv"
)


## =========================================================
## 14. Hierarchically cluster GENES
##
## We cluster genes by similarity in their expression
## patterns across the 17 myeloid populations.
##
## Pearson correlation:
##
##  +1 = highly similar expression pattern
##   0 = unrelated expression pattern
##  -1 = opposite expression pattern
##
## Distance = 1 - Pearson correlation
## =========================================================

gene_cor <- cor(
  t(z_mat),
  method = "pearson",
  use = "pairwise.complete.obs"
)


cat(
  "\nGene correlation matrix: ",
  nrow(gene_cor),
  " x ",
  ncol(gene_cor),
  "\n",
  sep = ""
)


gene_cor[
  !is.finite(gene_cor)
] <- 0


diag(
  gene_cor
) <- 1


gene_dist <- as.dist(
  1 - gene_cor
)


gene_hclust <- hclust(
  gene_dist,
  method = "average"
)


gene_order <- rownames(z_mat)[
  gene_hclust$order
]


cat(
  "\nHierarchically clustered marker order:\n"
)


print(
  gene_order
)


## =========================================================
## 15. Save clustered marker order
## =========================================================

write.csv(
  data.frame(
    order = seq_along(gene_order),
    gene = gene_order
  ),
  "Figure6B_clustered_gene_order.csv",
  row.names = FALSE
)


## =========================================================
## 16. Cap extreme Z-scores FOR DISPLAY ONLY
##
## Original values remain available in:
## Figure6B_gene_Zscore_matrix.csv
##
## Capping prevents a single extreme value from dominating
## the colour scale.
## =========================================================

z_limit <- 2.5


z_mat_plot <- pmax(
  pmin(
    z_mat,
    z_limit
  ),
  -z_limit
)


## =========================================================
## 17. Convert to long format
## =========================================================

heatmap_df <- as.data.frame(
  z_mat_plot
)


heatmap_df$gene <- rownames(
  heatmap_df
)


heatmap_df <- heatmap_df |>
  pivot_longer(
    cols = -gene,
    names_to = "cluster",
    values_to = "relative_expression"
  )


## =========================================================
## 18. Establish plotting order
##
## x-axis:
## cluster 0 -> 19
##
## y-axis:
## hierarchical marker order
##
## rev() is required because ggplot draws the first factor
## level at the bottom of a discrete y-axis.
## =========================================================

heatmap_df <- heatmap_df |>
  mutate(
    
    cluster = factor(
      cluster,
      levels = cluster_order
    ),
    
    gene = factor(
      gene,
      levels = rev(gene_order)
    )
  )


## =========================================================
## 19. Marker biological classes
##
## These annotations describe marker genes.
## They DO NOT assign cluster identities.
## =========================================================

marker_class <- c(
  
  "APOE" = "Macrophage",
  "C1QC" = "Macrophage",
  "MRC1" = "Macrophage",
  "CD163" = "Macrophage",
  "MARCO" = "Macrophage",
  
  "S100A9" = "Inflammatory",
  "CXCL8" = "Inflammatory",
  "IL1B" = "Inflammatory",
  "CCL3" = "Inflammatory",
  
  "MKI67" = "Proliferation",
  
  "GZMB" = "pDC-associated",
  "IRF7" = "pDC-associated",
  "JCHAIN" = "pDC-associated",
  "DERL3" = "pDC-associated",
  
  "CLEC9A" = "Dendritic cell",
  "FCER1A" = "Dendritic cell",
  "CD1C" = "Dendritic cell",
  "FLT3" = "Dendritic cell",
  "TMEM176A" = "Dendritic cell",
  "TMEM176B" = "Dendritic cell",
  "IDO1" = "Dendritic cell",
  
  "ISG15" = "IFN response",
  "IFI27" = "IFN response",
  "IFI6" = "IFN response"
)


marker_annotation <- data.frame(
  
  gene = gene_order,
  
  marker_class = unname(
    marker_class[
      gene_order
    ]
  )
)


write.csv(
  marker_annotation,
  "~/Documents/PostDoc/2025/others/Ian/IAN/NHP_project/Myeloid clusters/Figure6BC_local/Figure6B_marker_annotation.csv",
  row.names = FALSE
)


## =========================================================
## 20. Conservative cluster annotations
##
## These are intentionally NOT paper C0-C16 assignments.
##
## They are provisional biological descriptions based on
## our analyses to date.
## =========================================================

cluster_annotation <- data.frame(
  
  cluster = cluster_order,
  
  annotation = c(
    
    "Myeloid",                # 0
    "Myeloid",                # 1
    "Macrophage",             # 2
    "Myeloid",                # 3
    "Inflammatory myeloid",   # 4
    "DC-like",                # 5
    "Myeloid",                # 6
    "Myeloid",                # 7
    "Myeloid",                # 8
    "Myeloid",                # 9
    "Mac-IFN",                # 10
    "DC-like",                # 11
    "DC-like",                # 12
    "Myeloid",                # 13
    "Inflammatory myeloid",   # 14
    "Mast-like",              # 15
    "cDC1"                    # 19
  )
)


write.csv(
  cluster_annotation,
  "Figure6B_cluster_annotation.csv",
  row.names = FALSE
)


## =========================================================
## 21. Main reimagined Figure 6B
## =========================================================

p_heatmap <- ggplot(
  heatmap_df,
  aes(
    x = cluster,
    y = gene,
    fill = relative_expression
  )
) +
  
  geom_tile(
    colour = "white",
    linewidth = 0.4
  ) +
  
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(
      -z_limit,
      z_limit
    ),
    breaks = c(
      -2,
      -1,
      0,
      1,
      2
    ),
    name = "Relative\nexpression\n(Z-score)"
  ) +
  
  scale_x_discrete(
    position = "top",
    drop = FALSE
  ) +
  
  labs(
    
    title =
      "Canonical marker expression across myeloid populations",
    
    subtitle =
      "Canonical markers clustered by similarity of expression across independently derived myeloid clusters",
    
    x =
      "Myeloid cluster",
    
    y =
      NULL,
    
    caption =
      paste0(
        "Red = relatively high expression; ",
        "blue = relatively low expression. ",
        "Values are gene-wise Z-scores."
      )
  ) +
  
  theme_minimal(
    base_size = 11
  ) +
  
  theme(
    
    panel.grid =
      element_blank(),
    
    axis.text.x =
      element_text(
        face = "bold",
        size = 11,
        angle = 0,
        hjust = 0.5
      ),
    
    axis.text.y =
      element_text(
        face = "italic",
        size = 10
      ),
    
    axis.title.x =
      element_text(
        face = "bold",
        margin = margin(
          b = 10
        )
      ),
    
    plot.title =
      element_text(
        face = "bold",
        size = 16
      ),
    
    plot.subtitle =
      element_text(
        size = 11
      ),
    
    plot.caption =
      element_text(
        hjust = 0,
        size = 9
      ),
    
    legend.position =
      "right"
  )


## =========================================================
## 22. Save figure
## =========================================================

ggsave(
  "~/Documents/PostDoc/2025/others/Ian/IAN/NHP_project/Myeloid clusters/Figure6BC_local/Figure6B_reimagined_heatmap.pdf",
  p_heatmap,
  width = 13,
  height = 9,
  useDingbats = FALSE
)


ggsave(
  "~/Documents/PostDoc/2025/others/Ian/IAN/NHP_project/Myeloid clusters/Figure6BC_local/Figure6B_reimagined_heatmap.png",
  p_heatmap,
  width = 13,
  height = 9,
  dpi = 400
)


## =========================================================
## 23. Save complete plotting data
## =========================================================

write.csv(
  heatmap_df,
  "~/Documents/PostDoc/2025/others/Ian/IAN/NHP_project/Myeloid clusters/Figure6BC_local/Figure6B_heatmap_plotting_data.csv",
  row.names = FALSE
)


## =========================================================
## 24. Summary
## =========================================================

cat(
  "\n============================================\n"
)

cat(
  "REIMAGINED FIGURE 6B COMPLETE\n"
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
  length(cluster_order),
  "\n",
  sep = ""
)


cat(
  "Markers plotted: ",
  nrow(z_mat),
  "\n",
  sep = ""
)


cat(
  "\nOutput files:\n"
)


cat(
  "  Figure6B_reimagined_heatmap.pdf\n",
  " Figure6B_reimagined_heatmap.png\n",
  " Figure6B_average_expression_matrix.csv\n",
  " Figure6B_gene_Zscore_matrix.csv\n",
  " Figure6B_clustered_gene_order.csv\n",
  " Figure6B_marker_annotation.csv\n",
  " Figure6B_cluster_annotation.csv\n",
  " Figure6B_heatmap_plotting_data.csv\n"
)


cat(
  "\nIMPORTANT:\n"
)


cat(
  paste0(
    "The red-white-blue scale represents relative expression ",
    "of each gene across clusters, not treatment-induced ",
    "up/down regulation.\n"
  )
)


cat(
  "\n============================================\n"
)

