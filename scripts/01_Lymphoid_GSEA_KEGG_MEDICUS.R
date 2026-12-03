
#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
  library(msigdbr)
  library(fgsea)
})

set.seed(123)



# ==========================================================
# 1. Set working directories and input/output paths
# ==========================================================

# Main directory containing the lymphoid analysis
root <- path.expand(
  "~/Documents/PostDoc/2025/others/Ian/IAN/NHP_project/Lymphoid clusters"
)

# Directory containing lymphoid edgeR results
input_dir <- file.path(
  root,
  "Lymphoid_DE_summary",
  "tables"
)

# Inspect available CSV files
list.files(input_dir, pattern = "\\.csv$", full.names = FALSE)

# Combined edgeR differential expression results
input_file <- file.path(
  input_dir,
  "01_all_edgeR_results_combined.csv"
)

# Directory for saving lymphoid GSEA results
out <- file.path(root, "Lymphoid_GSEA_KEGG_MEDICUS")

# Create output directory
dir.create(
  out,
  recursive = TRUE,
  showWarnings = FALSE
)

# Verify input file exists
if (!file.exists(input_file)) {
  stop(
    "Input file not found. Check the CSV filename in: ",
    input_dir
  )
}

cat("Input file:", input_file, "\n")
cat("Output directory:", out, "\n")



# ==========================================================
# 2. Read all tested genes
# ==========================================================

de <- read_csv(input_file, show_col_types = FALSE)

required <- c(
  "gene", "cluster", "contrast",
  "numerator", "denominator",
  "logFC", "F", "PValue", "FDR"
)

stopifnot(all(required %in% names(de)))

de <- de %>%
  mutate(
    gene = trimws(as.character(gene)),
    cluster = as.character(cluster),
    contrast = as.character(contrast)
  )

tests <- de %>%
  distinct(cluster, contrast, numerator, denominator)

message("Supported tests: ", nrow(tests))
message("Total DE rows: ", nrow(de))

message("Number of lymphoid cluster-contrast tests: ", nrow(tests))
# ==========================================================
# 3. MSigDB reference collections
# ==========================================================


# ==========================================================
# 3. MSigDB C2:CP:KEGG_MEDICUS reference gene sets
# ==========================================================

# Retrieve human KEGG MEDICUS canonical pathways
kegg_medicus_df <- msigdbr(
  species = "Homo sapiens",
  collection = "C2",
  subcollection = "CP:KEGG_MEDICUS"
) %>%
  filter(
    !is.na(gs_name),
    !is.na(gene_symbol),
    gene_symbol != ""
  ) %>%
  distinct(gs_name, gene_symbol)

# Check that gene sets were retrieved
if (nrow(kegg_medicus_df) == 0) {
  stop(
    "No KEGG_MEDICUS gene sets returned. ",
    "Check your msigdbr version and available subcollections."
  )
}

# Construct named gene-set list for fgsea
kegg_medicus_sets <- split(
  kegg_medicus_df$gene_symbol,
  kegg_medicus_df$gs_name
)

# Preserve the existing GSEA loop structure
pathways <- list(
  KEGG_MEDICUS = kegg_medicus_sets
)

message(
  "KEGG MEDICUS pathways retrieved: ",
  length(kegg_medicus_sets)
)

message(
  "Unique reference genes: ",
  length(unique(kegg_medicus_df$gene_symbol))
)

# Export reference pathway membership
write_csv(
  kegg_medicus_df,
  file.path(
    out,
    "00_KEGG_MEDICUS_reference_gene_sets.csv"
  )
)


# ==========================================================
# 4. Construct signed edgeR rankings
# ==========================================================

make_ranks <- function(x) {
  
  x <- x %>%
    filter(
      !is.na(gene), gene != "",
      is.finite(logFC),
      is.finite(F),
      F >= 0
    ) %>%
    mutate(
      rank_stat = sign(logFC) * sqrt(F)
    ) %>%
    arrange(desc(abs(rank_stat)), gene) %>%
    distinct(gene, .keep_all = TRUE)
  
  r <- x$rank_stat
  names(r) <- x$gene
  
  sort(r, decreasing = TRUE)
}

# ==========================================================
# 5. Run GSEA
# ==========================================================

results <- list()
qc <- list()

for (i in seq_len(nrow(tests))) {
  
  cl <- tests$cluster[i]
  ct <- tests$contrast[i]
  
  message(
    "[", i, "/", nrow(tests), "] ",
    "Cluster ", cl, " | ", ct
  )
  
  x <- de %>%
    filter(cluster == cl, contrast == ct)
  
  ranks <- make_ranks(x)
  
  for (db in names(pathways)) {
    
    # Only measured genes contribute to each pathway.
    gene_sets <- lapply(
      pathways[[db]],
      intersect,
      y = names(ranks)
    )
    
    gene_sets <- gene_sets[
      lengths(gene_sets) >= 15 &
        lengths(gene_sets) <= 500
    ]
    
    key <- paste(cl, ct, db, sep = "__")
    
    if (length(ranks) < 100 ||
        length(gene_sets) == 0) {
      
      qc[[key]] <- tibble(
        cluster = cl,
        contrast = ct,
        database = db,
        n_ranked_genes = length(ranks),
        n_pathways_tested = 0L,
        n_FDR05 = 0L,
        status = "Insufficient gene overlap"
      )
      
      next
    }
    
    fg <- fgseaMultilevel(
      pathways = gene_sets,
      stats = ranks,
      minSize = 15,
      maxSize = 500,
      eps = 0,
      scoreType = "std",
      nproc = 1
    )
    
    fg <- as_tibble(fg) %>%
      mutate(
        cluster = cl,
        contrast = ct,
        numerator = tests$numerator[i],
        denominator = tests$denominator[i],
        database = db,
        leadingEdge = vapply(
          leadingEdge,
          paste,
          collapse = ";",
          FUN.VALUE = character(1)
        )
      )
    
    results[[key]] <- fg
    
    qc[[key]] <- tibble(
      cluster = cl,
      contrast = ct,
      database = db,
      n_ranked_genes = length(ranks),
      n_pathways_tested = nrow(fg),
      n_FDR05 = sum(fg$padj < 0.05, na.rm = TRUE),
      status = "Completed"
    )
  }
}

gsea <- bind_rows(results)
qc_table <- bind_rows(qc)

if (nrow(gsea) == 0) {
  stop("No enrichment results: inspect gene-set overlap.")
}

# ==========================================================
# 6. Export results
# ==========================================================

write_csv(
  gsea,
  file.path(out, "01_all_lymphoid_KEGG_MEDICUS_GSEA.csv")
)

write_csv(
  qc_table,
  file.path(out, "02_lymphoid_KEGG_MEDICUS_GSEA_QC.csv")
)

write_csv(
  gsea %>%
    filter(!is.na(padj), padj < 0.05) %>%
    arrange(contrast, cluster, database, padj),
  file.path(out, "03_KEGG_MEDICUS_significant_pathways_FDR05.csv")
)

# ==========================================================
# 7. Comparative NES heatmaps
# ==========================================================

for (ct in unique(gsea$contrast)) {
  
  for (db in unique(gsea$database)) {
    
    d <- gsea %>%
      filter(
        contrast == ct,
        database == db,
        is.finite(NES)
      )
    
    if (nrow(d) == 0) next
    
    selected <- d %>%
      group_by(pathway) %>%
      summarise(
        min_padj = if (all(is.na(padj))) {
          NA_real_
        } else {
          min(padj, na.rm = TRUE)
        },
        .groups = "drop"
      ) %>%
      filter(is.finite(min_padj)) %>%
      arrange(min_padj) %>%
      slice_head(n = 30) %>%
      pull(pathway)
    
    if (length(selected) == 0) next
    
    plot_data <- d %>%
      filter(pathway %in% selected) %>%
      mutate(
        cluster = paste0("Cluster ", cluster),
        pathway = factor(
          pathway,
          levels = rev(selected)
        )
      )
    
    p <- ggplot(
      plot_data,
      aes(
        x = cluster,
        y = pathway,
        fill = NES
      )
    ) +
      geom_tile(
        color = "white",
        linewidth = 0.25
      ) +
      scale_fill_gradient2(
        low = "#2166ac",
        mid = "white",
        high = "#b2182b",
        midpoint = 0,
        name = "NES"
      ) +
      labs(
        title = paste("lymphoid GSEA:", ct),
        subtitle = paste("MSigDB", db),
        x = NULL,
        y = NULL
      ) +
      theme_minimal(base_size = 10) +
      theme(
        panel.grid = element_blank(),
        axis.text.x = element_text(
          angle = 45,
          hjust = 1
        ),
        axis.text.y = element_text(size = 7)
      )
    
    filename <- paste0(
      "04_", ct, "_", db, "_NES_heatmap"
    )
    
    ggsave(
      file.path(out, paste0(filename, ".pdf")),
      p,
      width = 13,
      height = 10,
      useDingbats = FALSE
    )
    
    ggsave(
      file.path(out, paste0(filename, ".png")),
      p,
      width = 13,
      height = 10,
      dpi = 300
    )
  }
}


# ==========================================================
# 8. Directional GSEA bar plots
#    One figure per cluster x contrast x database
# ==========================================================

directional_dir <- file.path(
  out, "directional_GSEA_plots"
)

dir.create(
  directional_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Maximum pathways displayed in each direction
top_n_per_direction <- 20

# Set TRUE to display only pathways with padj < 0.05
# Set FALSE to display top-ranked pathways even when
# no pathways reach FDR significance
significant_only <- FALSE

# Identify unique completed analyses
plot_tests <- gsea %>%
  distinct(cluster, contrast, database)

for (i in seq_len(nrow(plot_tests))) {
  
  cl <- plot_tests$cluster[i]
  ct <- plot_tests$contrast[i]
  db <- plot_tests$database[i]
  
  message(
    "Directional GSEA: Cluster ", cl,
    " | ", ct,
    " | ", db
  )
  
  # Extract results for one analysis
  d <- gsea %>%
    filter(
      cluster == cl,
      contrast == ct,
      database == db,
      is.finite(NES),
      !is.na(padj)
    ) %>%
    mutate(
      significance = if_else(
        padj < 0.05,
        "TRUE",
        "FALSE"
      ),
      direction = if_else(
        NES > 0,
        "Up",
        "Down"
      )
    )
  
  if (significant_only) {
    d <- d %>%
      filter(padj < 0.05)
  }
  
  if (nrow(d) == 0) {
    message("  No pathways to plot.")
    next
  }
  
  # Select strongest pathways in each direction,
  # prioritizing adjusted P-value
  up <- d %>%
    filter(NES > 0) %>%
    arrange(padj, desc(NES)) %>%
    slice_head(n = top_n_per_direction)
  
  down <- d %>%
    filter(NES < 0) %>%
    arrange(padj, NES) %>%
    slice_head(n = top_n_per_direction)
  
  plot_data <- bind_rows(down, up)
  
  if (nrow(plot_data) == 0) next
  
  # Order pathways from negative to positive NES
  plot_data <- plot_data %>%
    arrange(NES) %>%
    mutate(
      pathway_label = gsub("_", " ", pathway),
      pathway_label = factor(
        pathway_label,
        levels = unique(pathway_label)
      )
    )
  
  # Plot
  p <- ggplot(
    plot_data,
    aes(
      x = NES,
      y = pathway_label,
      fill = significance
    )
  ) +
    geom_col(width = 0.85) +
    geom_vline(
      xintercept = 0,
      linewidth = 0.4,
      colour = "grey35"
    ) +
    scale_fill_manual(
      values = c(
        "FALSE" = "#F8766D",
        "TRUE" = "#00BFC4"
      ),
      name = "padj < 0.05",
      drop = FALSE
    ) +
    scale_x_continuous(
      breaks = scales::breaks_pretty(n = 7),
      expand = expansion(mult = 0.05)
    ) +
    labs(
      title = paste0(
        "lymphoid cluster ", cl,
        " — ", db, " GSEA"
      ),
      subtitle = ct,
      x = "Normalized Enrichment Score",
      y = "Pathway"
    ) +
    annotate(
      "text",
      x = 0,
      y = Inf,
      label = "Down <<<<--------->>>> Up",
      vjust = -0.5,
      size = 3.5
    ) +
    coord_cartesian(clip = "off") +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = 8),
      plot.title = element_text(
        face = "bold",
        size = 12
      ),
      plot.subtitle = element_text(size = 9),
      plot.margin = margin(20, 15, 10, 10),
      legend.position = "right"
    )
  
  # Safe filename
  filename <- paste0(
    "cluster_", cl, "__",
    ct, "__",
    db, "_directional_GSEA"
  )
  
  # Adjust height based on number of pathways
  plot_height <- max(
    6,
    1.8 + 0.25 * nrow(plot_data)
  )
  
  ggsave(
    filename = file.path(
      directional_dir,
      paste0(filename, ".pdf")
    ),
    plot = p,
    width = 14,
    height = plot_height,
    limitsize = FALSE,
    useDingbats = FALSE
  )
  
  ggsave(
    filename = file.path(
      directional_dir,
      paste0(filename, ".png")
    ),
    plot = p,
    width = 14,
    height = plot_height,
    dpi = 300,
    limitsize = FALSE
  )
}

message("Directional GSEA plots completed.")


message("Lymphoid GSEA complete.")
print(qc_table)
