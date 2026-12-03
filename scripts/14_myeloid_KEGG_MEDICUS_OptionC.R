#!/usr/bin/env Rscript
# Option C: KEGG MEDICUS GSEA curves, contrast-specific and six-condition leading-edge heatmaps
# Run on HPC after copying the GSEA CSV into the project, or on Mac after copying all inputs.
# Rscript scripts/14_lymphoid_KEGG_MEDICUS_OptionC_figures.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(fgsea)
  library(msigdbr)
})

# ---------------------- USER CONFIGURATION ----------------------
ROOT <- Sys.getenv("NHP_ROOT", "/scratch/mskmoe003/Sc-rnaseq/projects/nhp_work")
DE_FILE <- Sys.getenv("NHP_DE_FILE", file.path(ROOT, "output/lymphoid_DE_summary/tables/01_all_edgeR_results_combined.csv"))
METADATA_FILE <- Sys.getenv("NHP_METADATA_FILE", file.path(ROOT, "data/pseudobulk_metadata.csv"))
LOGCPM_DIR <- Sys.getenv("NHP_LOGCPM_DIR", file.path(ROOT, "output/pseudobulk/edgeR_min10"))
GSEA_FILE <- Sys.getenv("NHP_GSEA_FILE", "")
OUT_DIR <- Sys.getenv("NHP_FIG_OUT", file.path(ROOT, "output/Lymphoid_GSEA_KEGG_MEDICUS_OptionC"))
FDR_CUTOFF <- 0.05
TOP_PER_DIRECTION <- 5L
MAX_LEADING_EDGE_GENES_PER_HEATMAP <- Inf # Inf shows all matched genes
WRITE_PNG <- TRUE
# ---------------------------------------------------------------

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
for (sub in c("tables", "curves", "paired_heatmaps", "integrated_heatmaps", "combined_panels"))
  dir.create(file.path(OUT_DIR, sub), recursive = TRUE, showWarnings = FALSE)

fail <- function(...) stop(paste0(...), call. = FALSE)
read_csv <- function(f) {
  if (!file.exists(f)) fail("Missing input: ", f)
  read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
}
write_table <- function(x, name) write.csv(x, file.path(OUT_DIR, "tables", name), row.names = FALSE, na = "")
choose_col <- function(d, choices, label, required = TRUE) {
  x <- intersect(choices, names(d))
  if (!length(x)) {
    if (required) fail("Missing ", label, ". Available columns: ", paste(names(d), collapse = ", "))
    return(NULL)
  }
  x[1]
}
clean <- function(x) gsub("[^A-Za-z0-9._-]+", "_", as.character(x))

# GSEA output discovery: use explicit NHP_GSEA_FILE if set.
if (!nzchar(GSEA_FILE)) {
  candidates <- c(
    file.path(ROOT, "Lymphoid_GSEA_KEGG_MEDICUS", "01_all_lymphoid_KEGG_MEDICUS_GSEA.csv"),
    file.path(ROOT, "output/Lymphoid_GSEA_KEGG_MEDICUS", "01_all_lymphoid_KEGG_MEDICUS_GSEA.csv"),
    file.path(ROOT, "Lymphoid clusters/Lymphoid_GSEA_KEGG_MEDICUS", "01_all_lymphoid_KEGG_MEDICUS_GSEA.csv")
  )
  found <- candidates[file.exists(candidates)]
  if (!length(found)) fail("GSEA CSV not found. Set NHP_GSEA_FILE to the complete path to 01_all_lymphoid_KEGG_MEDICUS_GSEA.csv")
  GSEA_FILE <- found[1]
}
message("GSEA: ", GSEA_FILE)

gsea <- read_csv(GSEA_FILE)
de <- read_csv(DE_FILE)
meta <- read_csv(METADATA_FILE)

# Standardize GSEA fields (stop rather than guessing when essential columns are absent).
g_cluster <- choose_col(gsea, c("cluster", "cell_type", "population"), "GSEA cluster")
g_contrast <- choose_col(gsea, c("contrast", "comparison"), "GSEA contrast")
g_pathway <- choose_col(gsea, c("pathway", "gs_name", "gene_set", "term"), "GSEA pathway")
g_nes <- choose_col(gsea, c("NES", "nes"), "GSEA NES")
g_padj <- choose_col(gsea, c("padj", "FDR", "fdr", "p.adjust"), "GSEA adjusted p-value")
g_le <- choose_col(gsea, c("leadingEdge", "leading_edge", "leading_edge_genes"), "GSEA leadingEdge", FALSE)

# Optional database filter if the combined GSEA table contains other collections.
g_db <- choose_col(gsea, c("database", "collection", "db", "source"), "database", FALSE)
if (!is.null(g_db) && any(grepl("KEGG_MEDICUS", gsea[[g_db]], ignore.case = TRUE)))
  gsea <- gsea[grepl("KEGG_MEDICUS", gsea[[g_db]], ignore.case = TRUE), , drop = FALSE]

g <- data.frame(
  cluster = as.character(gsea[[g_cluster]]), contrast = as.character(gsea[[g_contrast]]),
  pathway = as.character(gsea[[g_pathway]]), NES = as.numeric(gsea[[g_nes]]),
  padj = as.numeric(gsea[[g_padj]]),
  leadingEdge = if (is.null(g_le)) rep("", nrow(gsea)) else as.character(gsea[[g_le]]),
  stringsAsFactors = FALSE
)
g <- g[is.finite(g$NES) & is.finite(g$padj) & g$padj < FDR_CUTOFF, , drop = FALSE]
if (!nrow(g)) fail("No significant pathways (padj < ", FDR_CUTOFF, ") found in GSEA CSV.")
g$direction <- ifelse(g$NES > 0, "Positive_NES", "Negative_NES")
g <- g[g$NES != 0, , drop = FALSE]
sp <- split(g, interaction(g$cluster, g$contrast, g$direction, drop = TRUE))
selected <- do.call(rbind, lapply(sp, function(x) {
  x <- x[order(x$padj, -abs(x$NES)), , drop = FALSE]
  head(x, TOP_PER_DIRECTION)
}))
rownames(selected) <- NULL
write_table(selected, "01_selected_pathways.csv")
message("Selected ", nrow(selected), " pathway tests")

# The same species and KEGG MEDICUS collection used for original GSEA.
msig <- msigdbr::msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_MEDICUS")
msig <- unique(msig[, c("gs_name", "gene_symbol")])
pathways <- split(msig$gene_symbol, msig$gs_name)

# edgeR input fields; F ranking is signed sqrt(F), matching the original GSEA.
d_cluster <- choose_col(de, c("cluster", "cell_type", "population"), "DE cluster")
d_contrast <- choose_col(de, c("contrast", "comparison"), "DE contrast")
d_gene <- choose_col(de, c("gene", "Gene", "gene_symbol", "symbol", "genes", "GeneID", "gene_id"), "DE gene identifier")
d_fc <- choose_col(de, c("logFC", "log2FC", "log2FoldChange"), "DE logFC")
d_f <- choose_col(de, c("F", "F_statistic", "F_stat", "statistic"), "DE F statistic")

# Metadata requires exact pseudobulk column IDs and condition assignments.
for (col in c("pseudobulk_id", "condition", "cell_type", "sample_id"))
  if (!col %in% names(meta)) fail("Metadata missing column: ", col)
meta <- meta[!duplicated(meta$pseudobulk_id), , drop = FALSE]
conditions <- c("Naive", "BCG_postVac", "DeltaSigH_postVac", "Unvaccinated_postInf", "BCG_postInf", "DeltaSigH_postInf")
contrasts <- read_csv(file.path(LOGCPM_DIR, "00_contrast_definitions.csv"))
for (col in c("contrast", "numerator", "denominator"))
  if (!col %in% names(contrasts)) fail("Contrast definitions missing: ", col)

population_map <- c(
  B_cells = "B cells", CD4_T_cells_1 = "CD4+ T cells-1",
  CD8b_NK = "CD8b+/NK", gamma_delta_T_cells = "gamma-delta T cells"
)

# Robust gene matching: exact symbols only; do not infer orthology for ENSMFAG identifiers.
# Gene symbols in original GSEA are already in the same namespace as the gene sets.
read_matrix <- function(pop) {
  f <- file.path(LOGCPM_DIR, pop, "04_logCPM_matrix.csv")
  x <- read_csv(f)
  ids <- as.character(x[[1]])
  vals <- as.matrix(x[, -1, drop = FALSE])
  suppressWarnings(storage.mode(vals) <- "numeric")
  rownames(vals) <- ids
  vals <- vals[!duplicated(rownames(vals)), , drop = FALSE]
  vals
}

rank_genes <- function(cluster, contrast) {
  d <- de[as.character(de[[d_cluster]]) == cluster & as.character(de[[d_contrast]]) == contrast, , drop = FALSE]
  if (!nrow(d)) fail("No DE rows for ", cluster, " / ", contrast)
  gene <- as.character(d[[d_gene]])
  f <- as.numeric(d[[d_f]])
  fc <- as.numeric(d[[d_fc]])
  score <- sign(fc) * sqrt(pmax(f, 0))
  keep <- !is.na(gene) & nzchar(gene) & is.finite(score) & is.finite(fc) & is.finite(f) & f >= 0
  gene <- gene[keep]; score <- score[keep]
  o <- order(-abs(score), gene)
  gene <- gene[o]; score <- score[o]
  unique_idx <- !duplicated(gene)
  score <- score[unique_idx]; names(score) <- gene[unique_idx]
  sort(score, decreasing = TRUE)
}

# Extract leading edge from original GSEA output where available; otherwise
# recalculate with fgsea using the same ranks and pathway membership.
get_leading_edge <- function(record, ranks, genes) {
  raw <- record$leadingEdge[1]
  if (!is.na(raw) && nzchar(trimws(raw))) {
    le <- trimws(unlist(strsplit(raw, ";", fixed = TRUE)))
    le <- le[nzchar(le)]
    if (length(le)) return(unique(le))
  }
  set.seed(1)
  fg <- fgsea::fgseaMultilevel(pathways = list(target = genes), stats = ranks,
                               minSize = 1, maxSize = Inf, eps = 0, nproc = 1)
  if (!nrow(fg)) return(character())
  as.character(fg$leadingEdge[[1]])
}

save_plot <- function(plot, dir, stem, width, height) {
  ggplot2::ggsave(file.path(OUT_DIR, dir, paste0(stem, ".pdf")), plot,
                  width = width, height = height, units = "in", limitsize = FALSE)
  if (WRITE_PNG) ggplot2::ggsave(file.path(OUT_DIR, dir, paste0(stem, ".png")), plot,
                                 width = width, height = height, units = "in", dpi = 300,
                                 limitsize = FALSE)
}

make_heatmap <- function(expr, metadata, genes, title) {
  genes <- unique(intersect(genes, rownames(expr)))
  if (!length(genes)) return(NULL)
  if (is.finite(MAX_LEADING_EDGE_GENES_PER_HEATMAP))
    genes <- head(genes, MAX_LEADING_EDGE_GENES_PER_HEATMAP)
  stopifnot(all(metadata$pseudobulk_id %in% colnames(expr)))
  x <- expr[genes, metadata$pseudobulk_id, drop = FALSE]
  mu <- rowMeans(x, na.rm = TRUE)
  sdv <- apply(x, 1, sd, na.rm = TRUE)
  sdv[!is.finite(sdv) | sdv == 0] <- 1
  z <- sweep(sweep(x, 1, mu, "-"), 1, sdv, "/")
  # Clamp values without dropping matrix dimensions or dimnames.
  z[z < -2.5] <- -2.5
  z[z >  2.5] <-  2.5
  stopifnot(is.matrix(z), nrow(z) > 0, ncol(z) == nrow(metadata))
  df <- data.frame(
    gene = rep(rownames(z), times = ncol(z)),
    pseudobulk_id = rep(colnames(z), each = nrow(z)),
    z = as.vector(z), stringsAsFactors = FALSE
  )
  # Faceting needs a condition column for every heatmap tile.
  idx <- match(df$pseudobulk_id, metadata$pseudobulk_id)
  if (anyNA(idx)) stop("Heatmap sample metadata matching failed")
  df$condition <- metadata$condition[idx]
  df$gene <- factor(df$gene, levels = rev(rownames(z)))
  df$pseudobulk_id <- factor(df$pseudobulk_id, levels = metadata$pseudobulk_id)
  ggplot(df, aes(pseudobulk_id, gene, fill = z)) +
    geom_tile(linewidth = 0.12, color = "grey90") +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                         limits = c(-2.5, 2.5), name = "Row Z-score") +
    facet_grid(~ condition, scales = "free_x", space = "free_x") +
    labs(title = title, x = "Pseudobulk biological samples", y = "Leading-edge genes") +
    theme_minimal(base_size = 9) +
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5),
          axis.text.y = element_text(size = 6), strip.text = element_text(size = 8),
          plot.title = element_text(size = 10, face = "bold"))
}

qc <- list()
selected_le <- list()
all_pop <- unique(selected$cluster)

for (cluster in all_pop) {
  pop <- names(population_map)[population_map == cluster]
  if (!length(pop)) {
    # If GSEA used folder labels rather than display names.
    if (cluster %in% names(population_map)) pop <- cluster else {
      warning("Unknown cluster label: ", cluster, "; skipping")
      next
    }
  }
  pop <- pop[1]
  expr <- read_matrix(pop)
  meta_pop <- meta[meta$cell_type == population_map[[pop]] & meta$pseudobulk_id %in% colnames(expr), , drop = FALSE]
  meta_pop$condition <- factor(meta_pop$condition, levels = conditions)
  meta_pop <- meta_pop[order(meta_pop$condition, meta_pop$sample_id), , drop = FALSE]
  missing_samples <- setdiff(colnames(expr), meta_pop$pseudobulk_id)
  if (length(missing_samples)) fail("Missing metadata for ", pop, ": ", paste(missing_samples, collapse = ", "))
  if (anyNA(meta_pop$condition)) fail("Unknown condition in metadata for ", pop)
  message("Processing ", cluster, ": ", ncol(expr), " samples, ", nrow(expr), " genes")
  
  these <- selected[selected$cluster == cluster, , drop = FALSE]
  rank_cache <- new.env(parent = emptyenv())
  for (i in seq_len(nrow(these))) {
    rec <- these[i, , drop = FALSE]
    contrast <- rec$contrast[1]
    p <- rec$pathway[1]
    if (!p %in% names(pathways)) {
      warning("Pathway not in current msigdbr: ", p, "; check MSigDB version consistency")
      next
    }
    cdef <- contrasts[contrasts$contrast == contrast, , drop = FALSE]
    if (nrow(cdef) != 1) fail("Contrast mapping missing/ambiguous: ", contrast)
    key <- contrast
    if (!exists(key, envir = rank_cache, inherits = FALSE))
      assign(key, rank_genes(cluster, contrast), envir = rank_cache)
    ranks <- get(key, envir = rank_cache)
    gene_set <- intersect(pathways[[p]], names(ranks))
    if (!length(gene_set)) { warning("No ranked genes in pathway: ", p); next }
    le <- get_leading_edge(rec, ranks, gene_set)
    matched <- intersect(le, rownames(expr))
    selected_le[[length(selected_le) + 1L]] <- data.frame(
      cluster = cluster, contrast = contrast, pathway = p,
      direction = rec$direction[1], gene = le, matched_logCPM = le %in% rownames(expr),
      stringsAsFactors = FALSE)
    qc[[length(qc) + 1L]] <- data.frame(
      cluster = cluster, contrast = contrast, pathway = p, direction = rec$direction[1],
      NES = rec$NES[1], padj = rec$padj[1], n_ranked = length(ranks),
      n_pathway_ranked = length(gene_set), n_leading_edge = length(le),
      n_leading_edge_matched = length(matched),
      n_samples_paired = sum(meta_pop$condition %in% c(cdef$numerator[1], cdef$denominator[1])),
      n_samples_integrated = nrow(meta_pop), stringsAsFactors = FALSE)
    stem <- paste(clean(pop), clean(contrast), clean(rec$direction[1]), clean(p), sep = "__")
    # The running enrichment curve is calculated from the same signed-F rankings.
    curve <- fgsea::plotEnrichment(gene_set, ranks) +
      labs(title = gsub("_", " ", p),
           subtitle = sprintf("%s | %s | NES = %.2f | FDR = %.3g", cluster, contrast, rec$NES[1], rec$padj[1])) +
      theme_bw(base_size = 10) + theme(plot.title = element_text(size = 10))
    save_plot(curve, "curves", stem, 8.2, 5.2)
    if (!length(matched)) { warning("No leading-edge genes matched for ", stem); next }
    paired_meta <- meta_pop[as.character(meta_pop$condition) %in% c(cdef$denominator[1], cdef$numerator[1]), , drop = FALSE]
    paired_meta$condition <- factor(as.character(paired_meta$condition), levels = c(cdef$denominator[1], cdef$numerator[1]))
    paired_meta <- paired_meta[order(paired_meta$condition, paired_meta$sample_id), , drop = FALSE]
    if (!nrow(paired_meta)) fail("No paired-condition samples for ", contrast, " / ", pop)
    hp <- make_heatmap(expr, paired_meta, matched, paste("Leading edge:", gsub("_", " ", p)))
    hi <- make_heatmap(expr, meta_pop, matched, paste("All conditions:", gsub("_", " ", p)))
    h <- max(5, min(22, 2.4 + 0.19 * length(matched)))
    save_plot(hp, "paired_heatmaps", stem, 8.5, h)
    save_plot(hi, "integrated_heatmaps", stem, 12.5, h)
    # Combined panels require patchwork; individual figures always work without it.
    if (requireNamespace("patchwork", quietly = TRUE)) {
      combined <- curve + hp + patchwork::plot_layout(widths = c(1, 1.2))
      save_plot(combined, "combined_panels", stem, 15, h)
    }
  }
  # Integrated overview: union of leading-edge genes from selected pathways,
  # with one row per gene and samples spanning all six conditions.
  pop_le <- selected_le[vapply(selected_le, function(x) identical(x$cluster[1], cluster), logical(1))]
  if (length(pop_le)) {
    union_genes <- unique(unlist(lapply(pop_le, function(x) x$gene[x$matched_logCPM])))
    if (length(union_genes)) {
      overview <- make_heatmap(expr, meta_pop, union_genes,
                               paste("Selected KEGG MEDICUS leading-edge genes:", cluster))
      h <- max(7, min(35, 2.5 + 0.11 * length(union_genes)))
      save_plot(overview, "integrated_heatmaps", paste0(clean(pop), "__ALL_SELECTED_PATHWAYS"), 13.5, h)
    }
  }
}

if (length(qc)) write_table(do.call(rbind, qc), "02_leading_edge_matching_QC.csv")
if (length(selected_le)) write_table(do.call(rbind, selected_le), "03_leading_edge_gene_lists.csv")
writeLines(c(paste("GSEA_FILE:", GSEA_FILE), paste("DE_FILE:", DE_FILE),
             paste("METADATA_FILE:", METADATA_FILE), paste("LOGCPM_DIR:", LOGCPM_DIR),
             paste("MSIGDB_VERSION:", if ("db_version" %in% names(msig)) paste(unique(msig$db_version), collapse = ",") else "not recorded"),
             paste("R_VERSION:", R.version.string)),
           file.path(OUT_DIR, "tables", "04_run_manifest.txt"))
message("Completed. Outputs: ", OUT_DIR)
