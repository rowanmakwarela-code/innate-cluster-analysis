############################################################
## 14_reproduce_Figure4B.R
##
## NHP BAL scRNA-seq
## Figure 4B-style canonical marker plot
##
## Input:
##   NHP_Figure4A_final_annotated.rds
##
## Dot size   = % cells expressing marker
## Dot colour = scaled average expression
##
## The biological annotations generated during Figure 4A
## are retained; no reclustering or label transfer occurs.
############################################################


## =========================================================
## 0. Packages
## =========================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(dplyr)
  library(ggplot2)
})


## =========================================================
## 1. Input / output
## =========================================================

## Project working directory
project_dir <- "/scratch/mskmoe003/Sc-rnaseq/projects/nhp_work"
setwd(project_dir)

cat("Working directory: ", getwd(), "\n")

input_file <- "output/figure4A_final/NHP_Figure4A_final_annotated.rds"

if (!file.exists(input_file)) {
  stop(
    "Input file not found: ",
    input_file
  )
}


output_dir <- file.path(
  "output",
  "Figure4B"
)


dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


cat("\n============================================\n")
cat("FIGURE 4B LYMPHOID CANONICAL MARKER PROFILE\n")
cat("============================================\n")

cat(
  "Input: ",
  input_file,
  "\n",
  sep = ""
)


## =========================================================
## 2. Load final Figure 4A object
## =========================================================

obj <- readRDS(
  input_file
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
  paste(Assays(obj), collapse = ", "),
  "\n",
  sep = ""
)


## =========================================================
## 3. RNA assay
## =========================================================

if (!"RNA" %in% Assays(obj)) {
  
  stop(
    "RNA assay is not present in the final annotated object."
  )
}


DefaultAssay(obj) <- "RNA"


## =========================================================
## 4. Find final annotation column
##
## The script searches likely names rather than assuming one.
## =========================================================

candidate_annotation_columns <- c(
  "cell_type",
  "celltype",
  "lymphoid_celltype",
  "lymphoid_annotation",
  "final_annotation",
  "annotation"
)


annotation_column <- candidate_annotation_columns[
  candidate_annotation_columns %in%
    colnames(obj@meta.data)
][1]


if (is.na(annotation_column)) {
  
  cat(
    "\nAvailable metadata columns:\n"
  )
  
  print(
    colnames(obj@meta.data)
  )
  
  stop(
    paste0(
      "Could not automatically identify the final ",
      "lymphoid annotation column.\n",
      "Inspect the metadata columns printed above and ",
      "set annotation_column manually."
    )
  )
}


cat(
  "\nAnnotation column: ",
  annotation_column,
  "\n",
  sep = ""
)


## =========================================================
## 5. Inspect final annotations
## =========================================================

cat(
  "\nFinal lymphoid populations:\n"
)


print(
  table(
    obj@meta.data[[annotation_column]],
    useNA = "ifany"
  )
)


if (
  anyNA(
    obj@meta.data[[annotation_column]]
  )
) {
  
  stop(
    "NA values detected in final lymphoid annotations."
  )
}


## =========================================================
## 6. Expected Figure 4A biological order
##
## These are the 10 lymphoid populations established during
## the Figure 4A analysis.
## =========================================================

expected_celltypes <- c(
  "CD4+ T cells-1",
  "CD8a+/NK",
  "CD8b+/NK",
  "CD4+ T cells-2",
  "CD8ab+/NK",
  "T cell doublets",
  "Proliferative T cells",
  "B cells",
  "gamma-delta T cells",
  "IFN responsive T cells"
)


observed_celltypes <- unique(
  as.character(
    obj@meta.data[[annotation_column]]
  )
)


## Use expected order when names match.
## Otherwise preserve the factor/object order rather than
## silently dropping populations.

if (
  all(
    expected_celltypes %in%
    observed_celltypes
  )
) {
  
  celltype_order <- expected_celltypes
  
} else {
  
  warning(
    paste0(
      "The annotation names do not exactly match the ",
      "expected Figure 4A names. Preserving the object's ",
      "current annotation order."
    )
  )
  
  
  if (
    is.factor(
      obj@meta.data[[annotation_column]]
    )
  ) {
    
    celltype_order <- levels(
      obj@meta.data[[annotation_column]]
    )
    
    celltype_order <- celltype_order[
      celltype_order %in%
        observed_celltypes
    ]
    
  } else {
    
    celltype_order <- observed_celltypes
  }
}


cat(
  "\nCell-type plotting order:\n"
)

print(
  celltype_order
)


## =========================================================
## 7. Set final annotation as identity
## =========================================================

obj@meta.data[[annotation_column]] <- factor(
  as.character(
    obj@meta.data[[annotation_column]]
  ),
  levels = celltype_order
)


Idents(obj) <- annotation_column


## =========================================================
## 8. Canonical lymphocyte marker panel
##
## Marker groups are designed to distinguish:
##
## - pan-T
## - CD4 T
## - CD8 T
## - NK/cytotoxic
## - B cells
## - gamma-delta T
## - proliferation
## - IFN-responsive cells
##
## Only markers actually present in the NHP feature set will
## be plotted.
## =========================================================

marker_panel <- list(
  
  "Pan-T" = c(
    "CD3D",
    "CD3E",
    "TRAC"
  ),
  
  "CD4 T" = c(
    "CD4",
    "IL7R",
    "LTB",
    "MAL"
  ),
  
  "CD8 T" = c(
    "CD8A",
    "CD8B"
  ),
  
  "NK / cytotoxic" = c(
    "NKG7",
    "GNLY",
    "KLRD1",
    "PRF1",
    "GZMB"
  ),
  
  "B cell" = c(
    "MS4A1",
    "CD79A",
    "CD74",
    "CD37"
  ),
  
  "Gamma-delta T" = c(
    "TRDC",
    "TRGC1",
    "TRGC2"
  ),
  
  "Proliferation" = c(
    "MKI67",
    "TOP2A",
    "STMN1"
  ),
  
  "IFN response" = c(
    "ISG15",
    "IFI27",
    "IFI6",
    "IFIT3",
    "IFIT5",
    "MX1"
  )
)


## =========================================================
## 9. Remove duplicate genes
## =========================================================

all_requested_markers <- unique(
  unlist(
    marker_panel,
    use.names = FALSE
  )
)


available_markers <- all_requested_markers[
  all_requested_markers %in%
    rownames(obj)
]


missing_markers <- setdiff(
  all_requested_markers,
  available_markers
)


cat(
  "\nMarkers requested: ",
  length(all_requested_markers),
  "\n",
  sep = ""
)


cat(
  "Markers available: ",
  length(available_markers),
  "\n",
  sep = ""
)


if (length(missing_markers) > 0L) {
  
  cat(
    "\nMarkers absent from feature set:\n"
  )
  
  print(
    missing_markers
  )
}


if (length(available_markers) < 2L) {
  
  stop(
    "Too few canonical markers are available for Figure 4B."
  )
}


## =========================================================
## 10. Rebuild marker panel using only available genes
## =========================================================

marker_panel_available <- lapply(
  marker_panel,
  function(x) {
    x[
      x %in%
        available_markers
    ]
  }
)


marker_panel_available <- marker_panel_available[
  lengths(marker_panel_available) > 0
]


## Flatten in desired biological order.

markers_to_plot <- unique(
  unlist(
    marker_panel_available,
    use.names = FALSE
  )
)


cat(
  "\nMarkers plotted:\n"
)

print(
  marker_panel_available
)


## =========================================================
## 11. Generate Seurat DotPlot data
##
## Seurat calculates:
##
## avg.exp    = average expression
## pct.exp    = % cells expressing the gene
## avg.exp.scaled = scaled average expression
##
## We extract the data rather than relying exclusively on
## the default DotPlot appearance, allowing us to redesign
## Figure 4B.
## =========================================================

cat(
  "\nCalculating Figure 4B expression statistics...\n"
)


dot_base <- DotPlot(
  obj,
  features = markers_to_plot,
  assay = "RNA",
  group.by = annotation_column,
  scale = TRUE,
  dot.scale = 8
)


dot_data <- dot_base$data


cat(
  "DotPlot rows: ",
  nrow(dot_data),
  "\n",
  sep = ""
)


## =========================================================
## 12. Standardize useful column names
## =========================================================

dot_data <- dot_data |>
  mutate(
    
    gene =
      as.character(features.plot),
    
    cell_type =
      as.character(id),
    
    pct_expressed =
      pct.exp,
    
    average_expression =
      avg.exp,
    
    scaled_average_expression =
      avg.exp.scaled
  )


## =========================================================
## 13. Enforce biological plotting order
## =========================================================

dot_data$cell_type <- factor(
  dot_data$cell_type,
  levels = celltype_order
)


## Reverse marker order because ggplot discrete y axes are
## drawn bottom-to-top.

dot_data$gene <- factor(
  dot_data$gene,
  levels = rev(markers_to_plot)
)


## =========================================================
## 14. Marker-class annotation table
## =========================================================

marker_annotation <- do.call(
  rbind,
  lapply(
    names(marker_panel_available),
    function(marker_class) {
      
      data.frame(
        gene =
          marker_panel_available[[marker_class]],
        
        marker_class =
          marker_class,
        
        stringsAsFactors = FALSE
      )
    }
  )
)


## Ensure one row per gene.

marker_annotation <- marker_annotation[
  !duplicated(marker_annotation$gene),
  ,
  drop = FALSE
]


## =========================================================
## 15. Save underlying Figure 4B data
## =========================================================

write.csv(
  
  dot_data,
  
  file.path(
    output_dir,
    "01_Figure4B_expression_data.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  marker_annotation,
  
  file.path(
    output_dir,
    "02_Figure4B_marker_annotation.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  
  data.frame(
    cell_type = celltype_order,
    stringsAsFactors = FALSE
  ),
  
  file.path(
    output_dir,
    "03_Figure4B_celltype_order.csv"
  ),
  
  row.names = FALSE
)


## =========================================================
## 16. Reimagined Figure 4B
##
## Columns = lymphoid populations
## Rows    = canonical marker genes
##
## Dot size:
## percentage of cells expressing marker
##
## Dot colour:
## scaled average expression
## =========================================================

p_fig4b <- ggplot(
  dot_data,
  aes(
    x = cell_type,
    y = gene
  )
) +
  
  geom_point(
    aes(
      size = pct_expressed,
      colour = scaled_average_expression
    )
  ) +
  
  scale_size_continuous(
    name = "Percent\nexpressed",
    range = c(0.5, 8),
    limits = c(0, 100),
    breaks = c(
      0,
      25,
      50,
      75,
      100
    )
  ) +
  
  scale_colour_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    name = "Average\nexpression\n(scaled)"
  ) +
  
  scale_x_discrete(
    position = "top",
    drop = FALSE
  ) +
  
  labs(
    
    title =
      "Canonical marker expression across lymphoid populations",
    
    subtitle =
      "Final independently derived Figure 4A lymphoid annotations",
    
    x =
      NULL,
    
    y =
      NULL,
    
    caption =
      paste0(
        "Dot size represents the percentage of cells expressing ",
        "each marker; colour represents scaled average expression."
      )
  ) +
  
  theme_classic(
    base_size = 11
  ) +
  
  theme(
    
    axis.line =
      element_blank(),
    
    axis.ticks =
      element_blank(),
    
    axis.text.x =
      element_text(
        angle = 45,
        hjust = 0,
        vjust = 0,
        face = "bold",
        size = 10
      ),
    
    axis.text.y =
      element_text(
        face = "italic",
        size = 10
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
        size = 9,
        hjust = 0
      ),
    
    legend.position =
      "right",
    
    legend.title =
      element_text(
        size = 10
      )
  )


## =========================================================
## 17. Save Figure 4B
## =========================================================

ggsave(
  
  file.path(
    output_dir,
    "04_Figure4B_canonical_marker_dotplot.pdf"
  ),
  
  p_fig4b,
  
  width = 15,
  height = 10,
  
  useDingbats = FALSE
)


ggsave(
  
  file.path(
    output_dir,
    "04_Figure4B_canonical_marker_dotplot.png"
  ),
  
  p_fig4b,
  
  width = 15,
  height = 10,
  
  dpi = 400
)


## =========================================================
## 18. Alternative heatmap-style Figure 4B
##
## Since the reimagined Figure 6B worked well, also create
## the corresponding lymphoid heatmap.
##
## This plot intentionally discards % expressed and displays
## only relative average marker expression.
## =========================================================

heatmap_data <- dot_data |>
  mutate(
    
    cell_type = factor(
      cell_type,
      levels = celltype_order
    ),
    
    gene = factor(
      gene,
      levels = rev(markers_to_plot)
    )
  )


p_heatmap <- ggplot(
  heatmap_data,
  aes(
    x = cell_type,
    y = gene,
    fill = scaled_average_expression
  )
) +
  
  geom_tile(
    colour = "white",
    linewidth = 0.35
  ) +
  
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-2.5, 2.5),
    oob = scales::squish,
    name = "Relative\nexpression\n(Z-score)"
  ) +
  
  scale_x_discrete(
    position = "top",
    drop = FALSE
  ) +
  
  labs(
    
    title =
      "Canonical marker expression across lymphoid populations",
    
    subtitle =
      "Relative expression across final Figure 4A lymphoid annotations",
    
    x = NULL,
    
    y = NULL,
    
    caption =
      paste0(
        "Red = relatively high expression; blue = relatively ",
        "low expression for each marker across populations."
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
        angle = 45,
        hjust = 0,
        vjust = 0,
        face = "bold",
        size = 10
      ),
    
    axis.text.y =
      element_text(
        face = "italic",
        size = 10
      ),
    
    plot.title =
      element_text(
        face = "bold",
        size = 16
      ),
    
    legend.position =
      "right"
  )


ggsave(
  
  file.path(
    output_dir,
    "05_Figure4B_marker_heatmap.pdf"
  ),
  
  p_heatmap,
  
  width = 15,
  height = 10,
  
  useDingbats = FALSE
)


ggsave(
  
  file.path(
    output_dir,
    "05_Figure4B_marker_heatmap.png"
  ),
  
  p_heatmap,
  
  width = 15,
  height = 10,
  
  dpi = 400
)


## =========================================================
## 19. Save cell-type counts
## =========================================================

cell_counts <- as.data.frame(
  table(
    obj@meta.data[[annotation_column]]
  )
)


colnames(
  cell_counts
) <- c(
  "cell_type",
  "n_cells"
)


write.csv(
  
  cell_counts,
  
  file.path(
    output_dir,
    "06_Figure4B_celltype_counts.csv"
  ),
  
  row.names = FALSE
)


## =========================================================
## 20. Session information
## =========================================================

sink(
  file.path(
    output_dir,
    "07_sessionInfo.txt"
  )
)


print(
  sessionInfo()
)


sink()


## =========================================================
## 21. Final report
## =========================================================

cat(
  "\n============================================\n"
)

cat(
  "FIGURE 4B COMPLETE\n"
)

cat(
  "============================================\n"
)


cat(
  "\nCells analysed: ",
  ncol(obj),
  "\n",
  sep = ""
)


cat(
  "Lymphoid populations: ",
  length(celltype_order),
  "\n",
  sep = ""
)


cat(
  "Markers plotted: ",
  length(markers_to_plot),
  "\n",
  sep = ""
)


cat(
  "\nOutputs:\n"
)


cat(
  "  output/Figure4B/01_Figure4B_expression_data.csv\n",
  "  output/Figure4B/02_Figure4B_marker_annotation.csv\n",
  "  output/Figure4B/03_Figure4B_celltype_order.csv\n",
  "  output/Figure4B/04_Figure4B_canonical_marker_dotplot.pdf\n",
  "  output/Figure4B/04_Figure4B_canonical_marker_dotplot.png\n",
  "  output/Figure4B/05_Figure4B_marker_heatmap.pdf\n",
  "  output/Figure4B/05_Figure4B_marker_heatmap.png\n",
  "  output/Figure4B/06_Figure4B_celltype_counts.csv\n",
  "  output/Figure4B/07_sessionInfo.txt\n",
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