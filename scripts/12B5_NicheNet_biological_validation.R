#!/usr/bin/env Rscript

# ============================================================
# Stage 12B.5: NicheNet biological validation
# Receiver: Lymphoid | CD4+ T cells-1
# Focus ligands: TNFSF10, IL15, TGFB1, TNF
# ============================================================

suppressPackageStartupMessages(library(ggplot2))
options(stringsAsFactors = FALSE)

root <- Sys.getenv("NHP_PROJECT_DIR", getwd())
setwd(root)

b3 <- file.path(root, "output/NicheNet/Stage12B3_postInf/tables")
b4 <- file.path(root, "output/NicheNet/Stage12B4_postInf/tables")

b2 <- file.path(
  root,
  "output/NicheNet/Stage12B2_postInf/tables/DE_by_population/population_02_edgeR_DE.csv"
)

out <- file.path(root, "output/NicheNet/Stage12B5_postInf")

for (d in c("tables", "plots")) {
  dir.create(file.path(out, d), recursive = TRUE, showWarnings = FALSE)
}

inputs <- c(
  activity = file.path(b3, "01_CD4_receiver_ligand_activity.csv"),
  links = file.path(b4, "01_top20_ligand_response_target_links.csv"),
  triplets = file.path(b4, "03_sender_ligand_receptor_target_triplets.csv"),
  stability = file.path(b4, "06_ligand_rank_stability_summary.csv"),
  de = b2
)

if (any(!file.exists(inputs))) {
  stop(
    "Missing inputs:\n",
    paste(inputs[!file.exists(inputs)], collapse = "\n")
  )
}

a <- read.csv(inputs["activity"], check.names = FALSE)
l <- read.csv(inputs["links"], check.names = FALSE)
t <- read.csv(inputs["triplets"], check.names = FALSE)
s <- read.csv(inputs["stability"], check.names = FALSE)
de <- read.csv(inputs["de"], check.names = FALSE)

required <- list(
  activity = c("test_ligand", "rank", "aupr_corrected"),
  links = c("ligand", "target", "prior_weight", "logFC", "FDR"),
  triplets = c("ligand", "condition", "sender_population", "receptor", "target"),
  stability = c("ligand", "median_rank", "fraction_top10"),
  de = c("population", "logFC", "FDR", "human_symbol")
)

for (n in names(required)) {
  d <- switch(
    n,
    activity = a,
    links = l,
    triplets = t,
    stability = s,
    de = de
  )
  
  if (!all(required[[n]] %in% names(d))) {
    stop(
      "Missing columns in ", n, ": ",
      paste(setdiff(required[[n]], names(d)), collapse = ", ")
    )
  }
}

receiver <- "Lymphoid | CD4+ T cells-1"
stopifnot(all(de$population == receiver))

focus <- c("TNFSF10", "IL15", "TGFB1", "TNF")

if (!all(focus %in% a$test_ligand)) {
  stop("Missing one or more focus ligands")
}

# ============================================================
# 1. Receptor review
# ============================================================

edge <- unique(
  t[, c("condition", "sender_population", "ligand", "receptor")]
)

edge <- edge[edge$ligand %in% focus, , drop = FALSE]

edge$receptor_review <- ifelse(
  edge$ligand == "IL15" &
    edge$receptor %in% c("IL2RB", "IL2RG"),
  "Assess IL15RA and trans-presentation",
  ifelse(
    edge$ligand == "TGFB1" &
      edge$receptor != "TGFBR2",
    "Assess TGFBR1/TGFBR2 receptor complex",
    ifelse(
      edge$ligand == "TNF" &
        !edge$receptor %in% c("TNFRSF1A", "TNFRSF1B"),
      "Noncanonical association: review independently",
      ifelse(
        edge$ligand == "TNFSF10" &
          !edge$receptor %in%
          c("TNFRSF10A", "TNFRSF10B", "TNFRSF10C", "TNFRSF10D"),
        "Noncanonical association: review independently",
        "Potential receptor association; functional signalling unverified"
      )
    )
  )
)

write.csv(
  edge,
  file.path(out, "tables", "01_focus_sender_receptor_review.csv"),
  row.names = FALSE
)

# ============================================================
# 2. Sender support by condition
# ============================================================

ss <- aggregate(
  sender_population ~ ligand + condition,
  edge,
  function(x) length(unique(x))
)

names(ss)[3] <- "n_supported_sender_populations"

write.csv(
  ss,
  file.path(out, "tables", "02_focus_sender_condition_support.csv"),
  row.names = FALSE
)

# ============================================================
# 3. Predicted ligand-target associations
# ============================================================

fl <- l[l$ligand %in% focus, , drop = FALSE]

fl <- fl[
  order(match(fl$ligand, focus), -fl$prior_weight),
  ,
  drop = FALSE
]

fl$DE_direction <- ifelse(
  fl$logFC > 0,
  "Higher in DeltaSigH",
  ifelse(fl$logFC < 0, "Lower in DeltaSigH", "No change")
)

fl$contrast <- "DeltaSigH_postInf minus Unvaccinated_postInf"

write.csv(
  fl,
  file.path(out, "tables", "03_focus_ligand_target_DE.csv"),
  row.names = FALSE
)

# ============================================================
# 4. Combine ligand activity and stability
# ============================================================

ranking <- merge(
  a,
  s[, c(
    "ligand", "median_rank", "q25_rank",
    "q75_rank", "fraction_top10"
  )],
  by.x = "test_ligand",
  by.y = "ligand",
  all.x = TRUE,
  sort = FALSE
)

ranking <- ranking[order(ranking$rank), , drop = FALSE]

write.csv(
  ranking,
  file.path(out, "tables", "04_activity_and_stability.csv"),
  row.names = FALSE
)

# ============================================================
# 5. Figure 1: Top 20 ligand activity
# ============================================================

p <- head(ranking, 20)

p$test_ligand <- factor(
  p$test_ligand,
  levels = rev(p$test_ligand)
)

p1 <- ggplot(
  p,
  aes(
    x = test_ligand,
    y = aupr_corrected,
    fill = test_ligand %in% focus
  )
) +
  geom_col(width = 0.7) +
  coord_flip() +
  scale_fill_manual(
    values = c("FALSE" = "#a9b7c5", "TRUE" = "#245b88"),
    guide = "none"
  ) +
  labs(
    title = "NicheNet ligand activity | CD4+ T cells-1",
    subtitle = "Corrected AUPR; between-condition receiver response",
    x = NULL,
    y = "Corrected AUPR"
  ) +
  theme_classic(base_size = 11)

ggsave(
  file.path(out, "plots", "01_ligand_activity_top20.pdf"),
  p1, width = 8, height = 7
)

ggsave(
  file.path(out, "plots", "01_ligand_activity_top20.png"),
  p1, width = 8, height = 7, dpi = 300
)

# ============================================================
# 6. Figure 2: Ligand-target heatmap
# ============================================================

heat <- unique(
  fl[, c("ligand", "target", "prior_weight")]
)

heat <- heat[is.finite(heat$prior_weight), ]

heat$ligand <- factor(heat$ligand, levels = focus)

maxima <- tapply(
  heat$prior_weight,
  heat$ligand,
  max
)

heat$relative_weight <- (
  heat$prior_weight /
    maxima[as.character(heat$ligand)]
)

heat$target <- factor(
  heat$target,
  levels = rev(unique(heat$target))
)

p2 <- ggplot(
  heat,
  aes(
    x = ligand,
    y = target,
    fill = relative_weight
  )
) +
  geom_tile(color = "white", linewidth = 0.2) +
  scale_fill_gradient(
    low = "#edf3f8",
    high = "#165a91",
    limits = c(0, 1),
    name = "Within-ligand\nrelative weight"
  ) +
  labs(
    title = "Predicted ligand-target associations",
    subtitle = "Top exported links per ligand",
    x = "Candidate ligand",
    y = "CD4+ T-cell response target"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 35, hjust = 1)
  )

heat_height <- max(
  7,
  0.27 * nlevels(heat$target) + 2
)

ggsave(
  file.path(out, "plots", "02_focus_ligand_target_heatmap.pdf"),
  p2, width = 7, height = heat_height,
  limitsize = FALSE
)

ggsave(
  file.path(out, "plots", "02_focus_ligand_target_heatmap.png"),
  p2, width = 7, height = heat_height,
  dpi = 250, limitsize = FALSE
)

# ============================================================
# 7. Figure 3: Myeloid sender support
# ============================================================

ep <- unique(
  edge[, c("condition", "sender_population", "ligand")]
)

p3 <- ggplot(
  ep,
  aes(
    x = ligand,
    y = sender_population,
    fill = condition
  )
) +
  geom_point(
    shape = 21,
    size = 3,
    position = position_dodge(width = 0.6),
    colour = "#222222"
  ) +
  facet_wrap(~condition, ncol = 2) +
  labs(
    title = "Myeloid sender support for prioritized ligands",
    subtitle = "Expression support; not differential communication",
    x = "Ligand",
    y = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )

ggsave(
  file.path(out, "plots", "03_focus_sender_support.pdf"),
  p3, width = 12, height = 8
)

# ============================================================
# 8. Figure 4: Differential expression of targets
# ============================================================

ff <- unique(
  fl[, c("target", "logFC", "FDR")]
)

ff <- ff[order(ff$logFC), ]

ff$target <- factor(
  ff$target,
  levels = unique(ff$target)
)

p4 <- ggplot(
  ff,
  aes(
    x = target,
    y = logFC,
    fill = logFC > 0
  )
) +
  geom_col(width = 0.7) +
  coord_flip() +
  scale_fill_manual(
    values = c(
      "FALSE" = "#346fa5",
      "TRUE" = "#bd594e"
    ),
    guide = "none"
  ) +
  geom_hline(yintercept = 0, linewidth = 0.25) +
  labs(
    title = "CD4+ T-cell response targets",
    subtitle = "edgeR pseudobulk: DeltaSigH minus Unvaccinated",
    x = NULL,
    y = "log2 fold change"
  ) +
  theme_classic(base_size = 10)

ggsave(
  file.path(out, "plots", "04_response_target_logFC.pdf"),
  p4,
  width = 8,
  height = max(7, 0.25 * nrow(ff) + 2),
  limitsize = FALSE
)

# ============================================================
# 9. QC summary
# ============================================================

qc <- data.frame(
  metric = c(
    "receiver",
    "contrast",
    "focus_ligands",
    "unique_focus_sender_receptor_edges",
    "unique_focus_target_links",
    "n_subsamples_from_12B4",
    "activity_interpretation",
    "sender_interpretation",
    "receptor_validation",
    "contrast_code_provenance"
  ),
  value = c(
    receiver,
    "DeltaSigH_postInf minus Unvaccinated_postInf; verify deployed Stage 12B.2 model",
    paste(focus, collapse = ";"),
    nrow(edge),
    nrow(fl),
    30,
    "Predictive ranking, not statistical significance or causality",
    "Expression support, not differential signalling",
    "Canonical receptor complexes require independent review",
    "Confirm deployed Stage 12B.2 script uses Unvaccinated reference and coef=2"
  )
)

write.csv(
  qc,
  file.path(out, "tables", "00_Stage12B5_QC.csv"),
  row.names = FALSE
)

cat(
  "SUCCESS Stage 12B.5",
  "| Focus edges:", nrow(edge),
  "| Target links:", nrow(fl),
  "| Output:", out, "\n"
)