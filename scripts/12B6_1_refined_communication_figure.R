
#!/usr/bin/env Rscript

# ============================================================
# Stage 12B.6.1
# Refined NicheNet myeloid -> CD4 communication figure
#
# Descriptive expression-supported ligand-receptor links.
# NOT statistically tested differential communication.
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(circlize)
  library(grid)
  library(png)
})

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

root <- Sys.getenv(
  "NHP_PROJECT_DIR",
  unset = getwd()
)

infile <- file.path(
  root,
  "output/NicheNet/Stage12B3_postInf/tables",
  "02_CD4_myeloid_sender_LR_prioritized.csv"
)

out <- file.path(
  root,
  "output/NicheNet/Stage12B6_1_OptionA_refined_postInf"
)

plot_dir <- file.path(out, "plots")
table_dir <- file.path(out, "tables")

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(infile))

# ------------------------------------------------------------
# 2. Load and filter NicheNet results
# ------------------------------------------------------------

x <- read.csv(infile, check.names = FALSE)

required <- c(
  "ligand",
  "condition",
  "sender_population",
  "receiver_population",
  "receptor",
  "rank",
  "aupr_corrected"
)

missing <- setdiff(required, names(x))

if (length(missing) > 0) {
  stop(
    "Missing columns: ",
    paste(missing, collapse = ", ")
  )
}

conds <- c(
  "DeltaSigH_postInf",
  "Unvaccinated_postInf"
)

receiver <- "Lymphoid | CD4+ T cells-1"

focus <- c(
  "TNFSF10",
  "IL15",
  "TGFB1",
  "TNF"
)

x <- x[
  x$condition %in% conds &
    x$receiver_population == receiver &
    grepl("^Myeloid \\|", x$sender_population) &
    x$ligand %in% focus &
    !is.na(x$receptor) &
    nzchar(x$receptor),
  ,
  drop = FALSE
]

if (nrow(x) == 0) {
  stop("No supported ligand-receptor edges found.")
}

# Count unique sender-ligand-receptor combinations
f <- distinct(
  x,
  condition,
  sender_population,
  ligand,
  receptor,
  .keep_all = TRUE
)

lr <- distinct(
  f,
  condition,
  ligand,
  receptor
)

counts <- f %>%
  count(
    condition,
    sender_population,
    name = "supported_LR_pairs"
  )

write.csv(
  f,
  file.path(table_dir, "01_sender_LR_edges.csv"),
  row.names = FALSE
)

write.csv(
  lr,
  file.path(table_dir, "02_unique_LR_by_condition.csv"),
  row.names = FALSE
)

write.csv(
  counts,
  file.path(table_dir, "03_sender_support_counts.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 3. Consistent ligand and receptor colours
# ------------------------------------------------------------

lig_cols <- c(
  TNFSF10 = "#D55E00",
  IL15 = "#0072B2",
  TGFB1 = "#009E73",
  TNF = "#CC79A7"
)

receptors <- sort(
  setdiff(unique(lr$receptor), focus)
)

sector_cols <- c(
  lig_cols,
  setNames(
    rep("#A6A6A6", length(receptors)),
    receptors
  )
)

sector_order <- c(focus, receptors)

# ------------------------------------------------------------
# 4. Ligand-receptor chord diagrams
# ------------------------------------------------------------

draw_lr <- function(condition) {
  
  d <- lr[
    lr$condition == condition,
    ,
    drop = FALSE
  ]
  
  if (nrow(d) == 0) {
    plot.new()
    title(main = paste(condition, "(no supported LR pairs)"))
    return(invisible(NULL))
  }
  
  links <- data.frame(
    from = d$ligand,
    to = d$receptor,
    value = 1
  )
  
  present <- unique(c(links$from, links$to))
  
  circos.clear()
  
  circos.par(
    start.degree = 90,
    gap.degree = 4,
    cell.padding = c(0, 0, 0, 0),
    points.overflow.warning = FALSE
  )
  
  chordDiagram(
    links,
    order = sector_order[
      sector_order %in% present
    ],
    grid.col = sector_cols,
    col = grDevices::adjustcolor(
      lig_cols[links$from],
      alpha.f = 0.65
    ),
    transparency = 0.12,
    annotationTrack = "grid",
    preAllocateTracks = list(track.height = 0.16),
    link.sort = TRUE,
    link.decreasing = FALSE
  )
  
  circos.trackPlotRegion(
    track.index = 1,
    panel.fun = function(x, y) {
      
      si <- get.cell.meta.data("sector.index")
      
      circos.text(
        get.cell.meta.data("xcenter"),
        get.cell.meta.data("ylim")[1] + 0.12,
        si,
        facing = "clockwise",
        niceFacing = TRUE,
        adj = c(0, 0.5),
        cex = 0.65
      )
    },
    bg.border = NA
  )
  
  circos.clear()
  
  title(main = condition, cex.main = 1.05)
}

# Save individual panels as PDF and PNG
render_panel <- function(stem, fun) {
  
  pdf(
    file.path(plot_dir, paste0(stem, ".pdf")),
    width = 8.4,
    height = 7.4,
    useDingbats = FALSE
  )
  
  par(mar = c(1.5, 1.2, 3, 1.2))
  fun()
  dev.off()
  
  png(
    file.path(plot_dir, paste0(stem, ".png")),
    width = 3360,
    height = 2960,
    res = 400,
    bg = "white"
  )
  
  par(mar = c(1.5, 1.2, 3, 1.2))
  fun()
  dev.off()
}

render_panel(
  "A_DeltaSigH_LR",
  function() draw_lr(conds[1])
)

render_panel(
  "B_Unvaccinated_LR",
  function() draw_lr(conds[2])
)

# ------------------------------------------------------------
# 5. Panel C: sender-support matrix
# ------------------------------------------------------------

all_senders <- sort(unique(f$sender_population))

mat <- expand.grid(
  sender_population = all_senders,
  condition = conds,
  stringsAsFactors = FALSE
) %>%
  left_join(
    counts,
    by = c("sender_population", "condition")
  ) %>%
  mutate(
    supported_LR_pairs = coalesce(
      supported_LR_pairs,
      0L
    ),
    sender_label = sub(
      "^Myeloid \\| ",
      "",
      sender_population
    ),
    sender_label = factor(
      sender_label,
      levels = rev(
        sub("^Myeloid \\| ", "", all_senders)
      )
    ),
    condition = factor(
      condition,
      levels = conds
    )
  )

write.csv(
  mat,
  file.path(table_dir, "04_panelC_complete_matrix.csv"),
  row.names = FALSE
)

pC <- ggplot(
  mat,
  aes(
    x = condition,
    y = sender_label,
    fill = supported_LR_pairs
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.75
  ) +
  geom_text(
    aes(label = supported_LR_pairs),
    size = 3.5
  ) +
  scale_fill_gradient(
    low = "#F5F5F5",
    high = "#2C7FB8",
    name = "Unique LR\npairs",
    limits = c(0, max(mat$supported_LR_pairs))
  ) +
  labs(
    title = "C  Myeloid sender support",
    subtitle = paste(
      "Four prioritized ligands;",
      "descriptive expression support"
    ),
    x = NULL,
    y = NULL,
    caption = paste(
      "Zero = no supported edge within",
      "the selected four-ligand network."
    )
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 15,
      hjust = 1
    ),
    plot.title = element_text(face = "bold"),
    plot.caption = element_text(size = 8),
    axis.text.y = element_text(size = 9)
  )

ggsave(
  file.path(plot_dir, "C_sender_matrix.pdf"),
  pC,
  width = 9,
  height = 7.5,
  useDingbats = FALSE
)

ggsave(
  file.path(plot_dir, "C_sender_matrix.png"),
  pC,
  width = 9,
  height = 7.5,
  dpi = 400
)

# ------------------------------------------------------------
# 6. Panel D: sender-to-receiver network
# ------------------------------------------------------------

sender_names <- sort(unique(counts$sender_population))

short <- sub(
  "^Myeloid \\| ",
  "",
  sender_names
)

short <- gsub(
  "Alveolar/resident macrophage",
  "Alv. macrophage",
  short,
  fixed = TRUE
)

short <- gsub(
  "Inflammatory macrophage",
  "Inflam. macrophage",
  short,
  fixed = TRUE
)

short <- gsub(
  "Inflammatory monocyte",
  "Inflam. monocyte",
  short,
  fixed = TRUE
)

short <- gsub(
  "Proliferative inflammatory myeloid",
  "Prolif. inflam. myeloid",
  short,
  fixed = TRUE
)

short <- gsub(
  "Proliferative pDC-like",
  "Prolif. pDC-like",
  short,
  fixed = TRUE
)

short <- gsub(
  "Activated cDC2/DC3",
  "Activated DC2/3",
  short,
  fixed = TRUE
)

if (anyDuplicated(short)) {
  short <- make.unique(short)
}

name_key <- data.frame(
  sender_population = sender_names,
  plot_label = short
)

write.csv(
  name_key,
  file.path(table_dir, "05_sender_label_key.csv"),
  row.names = FALSE
)

sender_col <- setNames(
  grDevices::hcl.colors(length(short), "Dark 3"),
  short
)

receiver_name <- "CD4+ T cells-1"

draw_sender <- function() {
  
  z <- counts %>%
    filter(
      condition == conds[1],
      supported_LR_pairs > 0
    ) %>%
    left_join(
      name_key,
      by = "sender_population"
    )
  
  if (nrow(z) == 0) {
    plot.new()
    return(invisible(NULL))
  }
  
  links <- data.frame(
    from = z$plot_label,
    to = receiver_name,
    value = z$supported_LR_pairs
  )
  
  present <- sort(unique(links$from))
  
  circos.clear()
  
  circos.par(
    start.degree = 90,
    gap.degree = 4,
    cell.padding = c(0, 0, 0, 0),
    points.overflow.warning = FALSE
  )
  
  chordDiagram(
    links,
    order = c(present, receiver_name),
    grid.col = c(
      sender_col,
      setNames("#E69F00", receiver_name)
    ),
    col = grDevices::adjustcolor(
      sender_col[links$from],
      alpha.f = 0.67
    ),
    transparency = 0.12,
    annotationTrack = "grid",
    preAllocateTracks = list(track.height = 0.22),
    link.sort = TRUE
  )
  
  circos.trackPlotRegion(
    track.index = 1,
    panel.fun = function(x, y) {
      
      si <- get.cell.meta.data("sector.index")
      
      circos.text(
        get.cell.meta.data("xcenter"),
        get.cell.meta.data("ylim")[1] + 0.12,
        si,
        facing = "clockwise",
        niceFacing = TRUE,
        adj = c(0, 0.5),
        cex = if (si == receiver_name) {
          0.72
        } else {
          0.49
        }
      )
    },
    bg.border = NA
  )
  
  circos.clear()
  
  title(
    main = "DeltaSigH: myeloid senders to CD4 receiver",
    cex.main = 1.02
  )
}

render_panel(
  "D_sender_CD4",
  draw_sender
)

# ------------------------------------------------------------
# 7. Assemble the four-panel figure
# ------------------------------------------------------------

panel_files <- file.path(
  plot_dir,
  c(
    "A_DeltaSigH_LR.png",
    "B_Unvaccinated_LR.png",
    "C_sender_matrix.png",
    "D_sender_CD4.png"
  )
)

make_composite <- function(format) {
  
  path <- file.path(
    plot_dir,
    paste0(
      "00_OptionA_refined_four_panel.",
      format
    )
  )
  
  if (format == "pdf") {
    pdf(
      path,
      width = 17,
      height = 14,
      useDingbats = FALSE
    )
  } else {
    png(
      path,
      width = 5100,
      height = 4200,
      res = 300,
      bg = "white"
    )
  }
  
  grid.newpage()
  
  pushViewport(
    viewport(
      layout = grid.layout(
        2, 2,
        widths = unit(c(1, 1), "null"),
        heights = unit(c(1, 1), "null")
      )
    )
  )
  
  for (i in seq_along(panel_files)) {
    
    pushViewport(
      viewport(
        layout.pos.row = ceiling(i / 2),
        layout.pos.col = (i - 1) %% 2 + 1
      )
    )
    
    grid.raster(
      png::readPNG(panel_files[i]),
      width = unit(0.98, "npc"),
      height = unit(0.98, "npc"),
      interpolate = TRUE
    )
    
    grid.text(
      LETTERS[i],
      x = unit(0.018, "npc"),
      y = unit(0.98, "npc"),
      just = c("left", "top"),
      gp = gpar(
        fontface = "bold",
        fontsize = 18
      )
    )
    
    popViewport()
  }
  
  popViewport()
  dev.off()
}

make_composite("pdf")
make_composite("png")

# ------------------------------------------------------------
# 8. QC
# ------------------------------------------------------------

qc <- data.frame(
  metric = c(
    "focus_ligands",
    "sender_LR_condition_rows",
    "unique_condition_LR_pairs",
    "myeloid_senders",
    "conditions",
    "panelD_condition"
  ),
  value = c(
    length(focus),
    nrow(f),
    nrow(lr),
    length(all_senders),
    length(unique(f$condition)),
    conds[1]
  )
)

write.csv(
  qc,
  file.path(table_dir, "00_figure_QC.csv"),
  row.names = FALSE
)

message(
  "Refined figure saved to: ",
  file.path(
    plot_dir,
    "00_OptionA_refined_four_panel.pdf"
  )
)

message(
  "NOTE: Expression support does not establish ",
  "statistically differential communication."
)
