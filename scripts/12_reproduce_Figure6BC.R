############################################################
## 12_reproduce_Figure6BC.R
##
## Reproduction/adaptation of Singh et al. Figure 6B/C
## using our independently derived 17 myeloid clusters.
##
## Figure 6B:
## Canonical-marker bubble plot
##
## Figure 6C:
## Canonical-marker violin plots
############################################################


suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})


## =========================================================
## 1. Input
## =========================================================

input_file <- "~/Desktop/Figure6BC_local/Figure6BC_myeloid17_compact.rds"

if (!file.exists(input_file)) {
  stop(
    "Cannot find: ",
    input_file
  )
}

obj <- readRDS(input_file)

DefaultAssay(obj) <- "RNA"

Idents(obj) <- "figure6_cluster"


## =========================================================
## 2. Our cluster order
## =========================================================

cluster_order <- c(
  "0","1","2","3","4","5","6","7","8",
  "9","10","11","12","13","14","15","19"
)

obj$figure6_cluster <- factor(
  obj$figure6_cluster,
  levels = cluster_order
)

Idents(obj) <- "figure6_cluster"


## =========================================================
## 3. Exact Figure 6B canonical marker panel
## =========================================================

paper_markers <- c(
  
  ## macrophage / myeloid
  "APOE",
  "C1QC",
  "MRC1",
  "CD163",
  "S100A9",
  "MARCO",
  
  ## proliferation
  "MKI67",
  
  ## inflammatory
  "CXCL8",
  "IL1B",
  "CCL3",
  
  ## pDC-associated
  "GZMB",
  "IRF7",
  "JCHAIN",
  "DERL3",
  
  ## dendritic-cell-associated
  "CLEC9A",
  "FCER1A",
  "CD1C",
  "FLT3",
  "TMEM176A",
  "TMEM176B",
  "IDO1",
  
  ## IFN-response
  "ISG15",
  "IFI27",
  "IFI6"
)


## =========================================================
## 4. Check which paper markers exist
## =========================================================

available_markers <- paper_markers[
  paper_markers %in% rownames(obj)
]

missing_markers <- setdiff(
  paper_markers,
  available_markers
)


cat(
  "\nPaper markers requested:",
  length(paper_markers),
  "\n"
)

cat(
  "Markers present:",
  length(available_markers),
  "\n"
)


if (length(missing_markers) > 0) {
  
  cat(
    "\nMarkers absent from dataset:\n"
  )
  
  print(missing_markers)
}


write.csv(
  data.frame(
    marker = paper_markers,
    present =
      paper_markers %in%
      rownames(obj)
  ),
  "Figure6BC_marker_availability.csv",
  row.names = FALSE
)


## =========================================================
## 5. FIGURE 6B
## Canonical marker bubble plot
## =========================================================

p6B <- DotPlot(
  obj,
  features = available_markers,
  assay = "RNA",
  group.by = "figure6_cluster",
  dot.scale = 7
) +
  
  RotatedAxis() +
  
  scale_colour_gradient(
    low = "lightgrey",
    high = "#B2182B"
  ) +
  
  labs(
    title = "Figure 6B-style canonical marker profile",
    subtitle =
      "Our independently derived myeloid clusters",
    x = NULL,
    y = "Myeloid cluster",
    colour = "Average\nexpression",
    size = "Percent\nexpressed"
  ) +
  
  theme_classic(
    base_size = 11
  ) +
  
  theme(
    
    axis.text.x =
      element_text(
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
    
    axis.text.y =
      element_text(
        size = 10
      ),
    
    plot.title =
      element_text(
        face = "bold"
      ),
    
    legend.position =
      "right"
  )


ggsave(
  "~/Desktop/Figure6B_marker_dotplot.pdf",
  p6B,
  width = 13,
  height = 7,
  useDingbats = FALSE
)


ggsave(
  "~/Desktop/Figure6B_marker_dotplot.png",
  p6B,
  width = 13,
  height = 7,
  dpi = 300
)


## =========================================================
## 6. Export the actual DotPlot values
##
## This is very useful for objective comparison against
## the paper and for later cluster annotation.
## =========================================================

dot_data <- p6B$data |>
  mutate(
    cluster =
      as.character(id),
    gene =
      as.character(features.plot)
  )


write.csv(
  dot_data,
  "Figure6B_dotplot_values.csv",
  row.names = FALSE
)


## =========================================================
## 7. Figure 6C marker panel
##
## Rather than plotting all 24 markers as violins, use the
## principal canonical markers represented in the paper.
##
## These can easily be expanded later.
## =========================================================

figure6C_markers <- c(
  "CD163",
  "MRC1",
  "MARCO",
  "S100A9",
  "CXCL8",
  "IL1B",
  "GZMB",
  "JCHAIN",
  "CLEC9A",
  "FCER1A",
  "CD1C",
  "TMEM176A",
  "IDO1",
  "ISG15",
  "IFI27",
  "IFI6"
)


figure6C_markers <- figure6C_markers[
  figure6C_markers %in%
    rownames(obj)
]


## =========================================================
## 8. FIGURE 6C
##
## Individual violin plots are generated first, then
## assembled into a multi-panel figure.
## =========================================================

violin_list <- lapply(
  
  figure6C_markers,
  
  function(gene) {
    
    VlnPlot(
      obj,
      features = gene,
      assay = "RNA",
      group.by = "figure6_cluster",
      pt.size = 0
    ) +
      
      labs(
        title = gene,
        x = NULL,
        y = "Expression"
      ) +
      
      theme_classic(
        base_size = 9
      ) +
      
      theme(
        
        plot.title =
          element_text(
            face = "bold",
            hjust = 0.5,
            size = 10
          ),
        
        axis.text.x =
          element_text(
            angle = 45,
            hjust = 1,
            size = 7
          ),
        
        axis.title.x =
          element_blank(),
        
        legend.position =
          "none"
      )
  }
)


p6C <- wrap_plots(
  violin_list,
  ncol = 4
) +
  
  plot_annotation(
    title =
      "Figure 6C-style canonical marker expression",
    subtitle =
      "Our independently derived myeloid clusters"
  )


ggsave(
  "~/Desktop/Figure6C_marker_violin.pdf",
  p6C,
  width = 16,
  height = 15,
  useDingbats = FALSE
)


ggsave(
  "~/Desktop/Figure6C_marker_violin.png",
  p6C,
  width = 16,
  height = 15,
  dpi = 300
)


## =========================================================
## 9. Additional Figure 6C version:
## one PDF page per gene
##
## This is much easier to inspect closely than the composite.
## =========================================================

pdf(
  "~/Desktop/Figure6C_marker_violin_individual_pages.pdf",
  width = 11,
  height = 6,
  useDingbats = FALSE
)


for (gene in figure6C_markers) {
  
  p <- VlnPlot(
    obj,
    features = gene,
    assay = "RNA",
    group.by = "figure6_cluster",
    pt.size = 0
  ) +
    
    labs(
      title = gene,
      x = "Myeloid cluster",
      y = "RNA expression"
    ) +
    
    theme_classic(
      base_size = 11
    ) +
    
    theme(
      plot.title =
        element_text(
          face = "bold"
        ),
      
      axis.text.x =
        element_text(
          angle = 45,
          hjust = 1
        ),
      
      legend.position =
        "none"
    )
  
  
  print(p)
}


dev.off()


## =========================================================
## 10. Save cluster sizes
## =========================================================

cluster_sizes <- data.frame(
  cluster =
    names(
      table(
        obj$figure6_cluster
      )
    ),
  n_cells =
    as.integer(
      table(
        obj$figure6_cluster
      )
    )
)


write.csv(
  cluster_sizes,
  "Figure6BC_cluster_sizes.csv",
  row.names = FALSE
)


## =========================================================
## 11. Save plotting object information
## =========================================================

cat(
  "\n============================================\n"
)

cat(
  "FIGURE 6B/C COMPLETE\n"
)

cat(
  "============================================\n"
)

cat(
  "\nCells:",
  ncol(obj),
  "\n"
)

cat(
  "Clusters:",
  length(
    unique(
      obj$figure6_cluster
    )
  ),
  "\n"
)

cat(
  "Paper markers available:",
  length(available_markers),
  "/",
  length(paper_markers),
  "\n"
)

cat(
  "\nOutputs:\n"
)

cat(
  " Figure6B_marker_dotplot.pdf\n",
  "Figure6B_marker_dotplot.png\n",
  "Figure6B_dotplot_values.csv\n",
  "Figure6C_marker_violin.pdf\n",
  "Figure6C_marker_violin.png\n",
  "Figure6C_marker_violin_individual_pages.pdf\n",
  "Figure6BC_marker_availability.csv\n",
  "Figure6BC_cluster_sizes.csv\n"
)

cat(
  "\n============================================\n"
)

