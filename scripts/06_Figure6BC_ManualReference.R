############################################################
## 06_Figure6BC_ManualReference.R
##
## Figure 6B/C paper-to-data MANUAL reference
##
## IMPORTANT:
## This is NOT another automated crosswalk.
##
## The marker panel below is transcribed directly from
## Figure 6B of Singh et al., Nature Communications 2025.
##
## We use it to compare the published canonical-marker
## patterns against our independently identified
## discriminating genes.
############################################################


suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})


## =========================================================
## 1. Output directory
## =========================================================

output_dir <- file.path(
  "output",
  "figure6BC_manual_reference"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


## =========================================================
## 2. EXACT marker order shown in paper Figure 6B
## =========================================================

figure6B_markers <- c(
  
  ## Macrophage / monocyte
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
  
  ## pDC
  "GZMB",
  "IRF7",
  "JCHAIN",
  "DERL3",
  
  ## Conventional DC
  "CLEC9A",
  "FCER1A",
  "CD1C",
  "FLT3",
  
  ## DC / cDC3-associated
  "TMEM176A",
  "TMEM176B",
  
  ## Immunoregulatory
  "IDO1",
  
  ## IFN response
  "ISG15",
  "IFI27",
  "IFI6"
)


## =========================================================
## 3. EXACT cluster order shown in Figure 6B
## =========================================================

figure6B_cluster_order <- c(
  "C13",
  "C3",
  "C8",
  "C9",
  "C12",
  "C14",
  "C4",
  "C5",
  "C0",
  "C10",
  "C1",
  "C6",
  "C2",
  "C7",
  "C11",
  "C16",
  "C15"
)


## =========================================================
## 4. Marker functional groups
##
## These groups are OUR organizational labels.
## The genes themselves come from Figure 6B.
## =========================================================

marker_groups <- list(
  
  `Macrophage / monocyte` = c(
    "APOE",
    "C1QC",
    "MRC1",
    "CD163",
    "S100A9",
    "MARCO"
  ),
  
  `Proliferation` = c(
    "MKI67"
  ),
  
  `Inflammatory` = c(
    "CXCL8",
    "IL1B",
    "CCL3"
  ),
  
  `pDC` = c(
    "GZMB",
    "IRF7",
    "JCHAIN",
    "DERL3"
  ),
  
  `DC` = c(
    "CLEC9A",
    "FCER1A",
    "CD1C",
    "FLT3"
  ),
  
  `TMEM176 DC` = c(
    "TMEM176A",
    "TMEM176B"
  ),
  
  `IDO` = c(
    "IDO1"
  ),
  
  `IFN response` = c(
    "ISG15",
    "IFI27",
    "IFI6"
  )
)


## =========================================================
## 5. Create long-format paper reference
## =========================================================

paper_marker_reference <- bind_rows(
  lapply(
    names(marker_groups),
    function(group) {
      
      data.frame(
        marker_group = group,
        gene = marker_groups[[group]],
        stringsAsFactors = FALSE
      )
    }
  )
)


paper_marker_reference$gene <- factor(
  paper_marker_reference$gene,
  levels = figure6B_markers
)


write.csv(
  paper_marker_reference,
  file.path(
    output_dir,
    "01_Figure6B_exact_marker_reference.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 6. Paper identities that are EXPLICITLY supported
##    by article text
##
## Do not populate C0-C8 etc. with guessed names here.
## =========================================================

explicit_paper_identities <- data.frame(
  
  paper_cluster = c(
    "C9",
    "C13",
    "C16"
  ),
  
  paper_identity = c(
    "Mac-IFN",
    "pDC",
    "IDO-high TMEM176A/B DC (cDC3 discussed)"
  ),
  
  explicit_markers = c(
    "IFI27; ISG15; IFI6",
    "GZMB; IRF7; JCHAIN; DERL3",
    "IDO1; TMEM176A; TMEM176B"
  ),
  
  evidence = c(
    "Explicitly named in article text",
    "Explicitly named in article text; canonical markers from Figure 6B",
    "Explicitly described in article text"
  ),
  
  stringsAsFactors = FALSE
)


write.csv(
  explicit_paper_identities,
  file.path(
    output_dir,
    "02_explicit_paper_cluster_identities.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 7. Load OUR ranked discriminating genes
## =========================================================

our_marker_file <- file.path(
  "output",
  "figure6A_discriminating_genes",
  "tables",
  "03_ranked_discriminating_genes.csv"
)


if (!file.exists(our_marker_file)) {
  
  stop(
    "Cannot find: ",
    our_marker_file
  )
}


our_markers <- read.csv(
  our_marker_file,
  stringsAsFactors = FALSE
)


our_markers$cluster <- as.character(
  our_markers$cluster
)


## =========================================================
## 8. Determine which Figure 6B canonical markers occur
##    among OUR discriminating genes
## =========================================================

our_figure6_markers <- our_markers |>
  filter(
    gene %in% figure6B_markers
  ) |>
  mutate(
    paper_marker =
      TRUE
  ) |>
  arrange(
    as.numeric(cluster),
    discrimination_rank
  )


write.csv(
  our_figure6_markers,
  file.path(
    output_dir,
    "03_Figure6B_markers_among_our_discriminating_genes.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 9. Summarise canonical markers by OUR clean cluster
## =========================================================

our_marker_summary <- our_figure6_markers |>
  group_by(
    cluster
  ) |>
  summarise(
    
    figure6B_markers = paste(
      gene,
      collapse = "; "
    ),
    
    n_figure6B_markers =
      n(),
    
    best_marker_rank =
      min(
        discrimination_rank,
        na.rm = TRUE
      ),
    
    .groups = "drop"
  )


## Include clusters with zero Figure 6B discriminating genes.

all_our_clusters <- sort(
  unique(
    our_markers$cluster
  )
)


our_marker_summary <- data.frame(
  cluster = all_our_clusters
) |>
  left_join(
    our_marker_summary,
    by = "cluster"
  ) |>
  mutate(
    
    n_figure6B_markers =
      replace_na(
        n_figure6B_markers,
        0
      ),
    
    figure6B_markers =
      replace_na(
        figure6B_markers,
        ""
      )
  )


write.csv(
  our_marker_summary,
  file.path(
    output_dir,
    "04_our_clusters_Figure6B_marker_summary.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 10. Read top-30 fingerprints from previous analysis
## =========================================================

top30_file <- file.path(
  "output",
  "figure6A_discriminating_genes",
  "tables",
  "06_top30_discriminating_genes_per_cluster.csv"
)


top30 <- read.csv(
  top30_file,
  stringsAsFactors = FALSE
)


top30$cluster <- as.character(
  top30$cluster
)


top30_summary <- top30 |>
  group_by(
    cluster
  ) |>
  arrange(
    discrimination_rank,
    .by_group = TRUE
  ) |>
  summarise(
    
    our_top30 = paste(
      gene,
      collapse = "; "
    ),
    
    .groups = "drop"
  )


## =========================================================
## 11. Manual paper-to-own-data review table
##
## IMPORTANT:
## We do NOT automatically assign a paper C-number.
## =========================================================

manual_review <- our_marker_summary |>
  left_join(
    top30_summary,
    by = "cluster"
  ) |>
  mutate(
    
    proposed_paper_cluster = "",
    
    paper_markers_supporting = "",
    
    our_markers_supporting = "",
    
    contradictory_markers = "",
    
    confidence = "",
    
    notes = ""
  )


write.csv(
  manual_review,
  file.path(
    output_dir,
    "05_MANUAL_paper_to_own_cluster_review.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 12. Preserve only our SECURE anchors
##
## We temporarily remove clean 7 -> C14 from the frozen
## set until Figure 6B/C is manually reconciled.
## =========================================================

secure_anchors <- data.frame(
  
  our_clean_cluster = c(
    "10",
    "19",
    "11",
    "14"
  ),
  
  paper_cluster = c(
    "C9",
    "C3",
    "C11",
    "C12"
  ),
  
  working_identity = c(
    "Mac-IFN",
    "cDC1",
    "DC population",
    "Inflammatory myeloid/monocyte"
  ),
  
  status = c(
    "SECURE",
    "SECURE",
    "SECURE",
    "SECURE"
  ),
  
  stringsAsFactors = FALSE
)


write.csv(
  secure_anchors,
  file.path(
    output_dir,
    "06_secure_anchors.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 13. Special candidate relationships to inspect manually
## =========================================================

priority_candidates <- data.frame(
  
  paper_cluster = c(
    "C13",
    "C15",
    "C16"
  ),
  
  paper_pattern = c(
    "GZMB / IRF7 / JCHAIN / DERL3; pDC",
    "Strong FCER1A in Figure 6B",
    "IDO1 / TMEM176A / TMEM176B"
  ),
  
  candidate_our_cluster = c(
    "",
    "15",
    ""
  ),
  
  rationale = c(
    "No convincing pDC population yet identified",
    "Our clean 15 is FCER1A / CPA3 / MS4A2 / KIT high",
    "Must distinguish from our clean 11 TMEM176 DC population"
  ),
  
  stringsAsFactors = FALSE
)


write.csv(
  priority_candidates,
  file.path(
    output_dir,
    "07_priority_manual_candidates.csv"
  ),
  row.names = FALSE
)


## =========================================================
## 14. Create canonical-marker matrix from OUR marker results
##
## discrimination_score is used here only to display which
## paper markers are discriminating in each of OUR clusters.
##
## It is NOT used to assign C-numbers.
## =========================================================

marker_matrix <- our_figure6_markers |>
  select(
    cluster,
    gene,
    discrimination_score
  ) |>
  complete(
    cluster = all_our_clusters,
    gene = figure6B_markers,
    fill = list(
      discrimination_score = 0
    )
  ) |>
  mutate(
    
    gene = factor(
      gene,
      levels = rev(
        figure6B_markers
      )
    ),
    
    cluster = factor(
      cluster,
      levels = all_our_clusters[
        order(
          as.numeric(
            all_our_clusters
          )
        )
      ]
    )
  )


p <- ggplot(
  marker_matrix,
  aes(
    x = cluster,
    y = gene,
    fill = discrimination_score
  )
) +
  
  geom_tile(
    colour = "white",
    linewidth = 0.3
  ) +
  
  scale_fill_gradient(
    low = "white",
    high = "steelblue"
  ) +
  
  labs(
    
    title =
      "Published Figure 6B canonical markers in our clean clusters",
    
    subtitle =
      "Colour represents cluster-vs-rest discrimination score; not an automated C-number assignment",
    
    x =
      "Our clean cluster",
    
    y =
      "Figure 6B canonical marker",
    
    fill =
      "Discrimination\nscore"
  ) +
  
  theme_classic() +
  
  theme(
    
    axis.text.x =
      element_text(
        angle = 0,
        hjust = 0.5
      ),
    
    axis.text.y =
      element_text(
        size = 9
      )
  )


ggsave(
  file.path(
    output_dir,
    "08_Figure6B_canonical_marker_discrimination_heatmap.pdf"
  ),
  p,
  width = 12,
  height = 10
)


## =========================================================
## 15. Console report
## =========================================================

cat(
  "\n====================================================\n"
)

cat(
  "FIGURE 6B/C MANUAL REFERENCE PREPARATION COMPLETE\n"
)

cat(
  "====================================================\n\n"
)


cat(
  "Published Figure 6B marker panel:\n\n"
)

print(
  figure6B_markers
)


cat(
  "\nPublished Figure 6B cluster order:\n\n"
)

print(
  figure6B_cluster_order
)


cat(
  "\nExplicit identities supported by article text:\n\n"
)

print(
  explicit_paper_identities,
  row.names = FALSE
)


cat(
  "\nSecure paper-to-own-data anchors:\n\n"
)

print(
  secure_anchors,
  row.names = FALSE
)


cat(
  "\nPrimary file for manual review:\n"
)

cat(
  file.path(
    output_dir,
    "05_MANUAL_paper_to_own_cluster_review.csv"
  ),
  "\n"
)


cat(
  "\nDone.\n"
)