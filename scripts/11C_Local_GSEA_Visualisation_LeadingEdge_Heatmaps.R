############################################################
## STAGE 11C: LOCAL GSEA VISUALISATION AND LEADING-EDGE HEATMAPS
## CD4+ T cells-1 | DeltaSigH_postInf vs Unvaccinated_postInf
## Run locally in RStudio (no HPC / internet needed after packages installed)
## Outputs: NES plots, heatmaps, composite GSEA panels, QC
############################################################

## 0. Configuration: EDIT ONLY THIS PATH FIRST
project_dir <- "~/Documents/PostDoc/2025/others/Ian/IAN/NHP_project/Lymphoid clusters/NHP_Stage11C"  # folder containing transferred output/ and data/
setwd(path.expand(project_dir))

## Optional: specify pathways by exact MSigDB names; NULL selects top significant
selected_c7 <- NULL  # e.g. c("PATHWAY_NAME_1", "PATHWAY_NAME_2")
selected_c8 <- NULL
n_pathways_per_direction <- 5L  # for detailed figures
n_nes_per_direction <- 15L
max_heatmap_genes <- 50L  # highest absolute ranked-statistic leading-edge genes
fdr_cutoff <- 0.05
min_size <- 15L
max_size <- 500L
set.seed(12345)

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(fgsea)
  library(patchwork)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

## 1. Files
root <- file.path("output", "lymphoid_GSEA", "CD4_T_cells_1",
                  "DeltaSigH_postInf_vs_Unvaccinated_postInf")
tab_dir <- file.path(root, "tables")
edge_dir <- file.path("output", "pseudobulk", "edgeR_min10", "CD4_T_cells_1")
map_dir <- file.path("data", "MSigDB_NHP_mapping")
files <- c(
  ranks = file.path(tab_dir, "01_ranked_NHP_gene_list.csv"),
  c7 = file.path(tab_dir, "04_C7_fgsea_all_results.csv"),
  c8 = file.path(tab_dir, "05_C8_fgsea_all_results.csv"),
  leading = file.path(tab_dir, "08_significant_pathway_leading_edge_genes.csv"),
  logcpm = file.path(edge_dir, "04_logCPM_matrix.csv"),
  sample_numbers = file.path(edge_dir, "01_sample_numbers.csv"),
  c7sets = file.path(map_dir, "06_C7_NHP_gene_sets.rds"),
  c8sets = file.path(map_dir, "07_C8_NHP_gene_sets.rds")
)
required <- setdiff(names(files), c("leading", "sample_numbers"))
missing <- files[required][!file.exists(files[required])]
if (length(missing)) stop("Missing input files:\n", paste(missing, collapse="\n"))

out <- file.path(root, "Stage11C_local")
for (d in c("tables", "NES", "heatmaps", "composites"))
  dir.create(file.path(out, d), recursive=TRUE, showWarnings=FALSE)

## 2. Read Stage 11B outputs
ranks_df <- read.csv(files["ranks"], check.names=FALSE, stringsAsFactors=FALSE)
if (!all(c("gene", "rank_stat") %in% names(ranks_df)))
  stop("Rank file needs gene and rank_stat columns.")
ranks_df <- ranks_df |>
  filter(!is.na(gene), gene != "", is.finite(rank_stat)) |>
  arrange(desc(abs(rank_stat))) |>
  distinct(gene, .keep_all=TRUE)
ranks <- setNames(ranks_df$rank_stat, ranks_df$gene)
ranks <- sort(ranks, decreasing=TRUE)
if (length(ranks) < 100L) stop("Too few ranked genes; inspect input.")

read_fg <- function(path, collection) {
  x <- read.csv(path, check.names=FALSE, stringsAsFactors=FALSE)
  needed <- c("pathway", "NES", "padj")
  if (!all(needed %in% names(x))) stop("Missing columns in ", path)
  x$collection <- collection
  x
}
fg <- bind_rows(read_fg(files["c7"], "C7"), read_fg(files["c8"], "C8"))
# Use collection-specific lists to avoid accidental name collisions
sets_by_collection <- list(C7=readRDS(files["c7sets"]), C8=readRDS(files["c8sets"]))

## =========================================================
## Read pseudobulk logCPM expression matrix
## =========================================================

expr_df <- read.csv(
  files["logcpm"],
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# First column contains gene identifiers
gene_ids <- as.character(expr_df[[1]])

# Remaining columns contain animal-level logCPM values
expr <- as.matrix(expr_df[, -1, drop = FALSE])

# Convert expression values to numeric
storage.mode(expr) <- "numeric"

# Assign gene identifiers
rownames(expr) <- gene_ids

# Remove invalid gene identifiers
expr <- expr[
  !is.na(rownames(expr)) &
    nzchar(rownames(expr)),
  ,
  drop = FALSE
]

# Validate expression matrix
if (nrow(expr) == 0 || ncol(expr) == 0) {
  stop("Empty expression matrix")
}

cat(
  "Expression matrix loaded:",
  nrow(expr), "genes x",
  ncol(expr), "samples\n"
)

cat(
  "First genes:",
  paste(head(rownames(expr)), collapse = ", "),
  "\n"
)

if (anyNA(expr)) warning("Expression matrix contains missing/non-numeric values; affected rows will be excluded.")

## 4. Select only animals in the target contrast.
## Stage 09 sample names can vary; inspect metadata if inference fails.
meta <- data.frame(sample_id=colnames(expr), stringsAsFactors=FALSE)
meta$condition <- NA_character_
if (file.exists(files["sample_numbers"])) {
  sm <- read.csv(files["sample_numbers"], check.names=FALSE, stringsAsFactors=FALSE)
  write.csv(sm, file.path(out,"tables","00_original_sample_numbers.csv"),row.names=FALSE)
  candidate_id <- intersect(c("sample_id","sample","Sample","library","library_id"),names(sm))[1]
  candidate_condition <- intersect(c("condition","Condition","group","Group"),names(sm))[1]
  if (!is.na(candidate_id) && !is.na(candidate_condition)) {
    meta$condition <- as.character(sm[[candidate_condition]][match(meta$sample_id,as.character(sm[[candidate_id]]))])
  }
}
# Optional sample-to-condition lookup, for ambiguous sample identifiers.
# CSV columns: sample_id,condition. Condition must be one of the two target groups.
lookup_file <- file.path(dirname(files["logcpm"]), "11C_sample_condition_lookup.csv")

# Define the experimental groups
sample_groups <- data.frame(
  start = c(6381, 6385, 6389, 6393, 6396, 6400),
  end   = c(6384, 6388, 6392, 6395, 6399, 6403),
  condition = c(
    "Naive",
    "BCG_postVac",
    "DeltaSigH_postVac",
    "Unvaccinated_postInf",
    "BCG_postInf",
    "DeltaSigH_postInf"
  )
)

# Generate individual GSM-to-condition assignments
lookup <- do.call(
  rbind,
  lapply(seq_len(nrow(sample_groups)), function(i) {
    data.frame(
      GSM = paste0(
        "GSM866",
        sample_groups$start[i]:sample_groups$end[i]
      ),
      condition = sample_groups$condition[i]
    )
  })
)

# Match exact sample identifiers from expression matrix
lookup$sample_id <- colnames(expr)[
  match(
    lookup$GSM,
    sub("_.*$", "", colnames(expr))
  )
]

# Retain the required columns
lookup <- lookup[, c("sample_id", "condition")]

# Validate
stopifnot(
  nrow(lookup) == 23,
  !anyNA(lookup$sample_id),
  !anyDuplicated(lookup$sample_id)
)

# Save corrected lookup file
write.csv(
  lookup,
  lookup_file,
  row.names = FALSE
)

print(lookup)

if (file.exists(lookup_file)) {
  lookup <- read.csv(lookup_file, stringsAsFactors=FALSE)
  stopifnot(all(c("sample_id","condition") %in% names(lookup)))
  meta$condition <- lookup$condition[match(meta$sample_id,lookup$sample_id)]
}


# Fallback: infer only from explicit condition labels in sample IDs.
missing_condition <- is.na(meta$condition) | !nzchar(meta$condition)
meta$condition[missing_condition & grepl("DeltaSigH_postInf",meta$sample_id,fixed=TRUE)] <- "DeltaSigH_postInf"
meta$condition[missing_condition & grepl("Unvaccinated_postInf",meta$sample_id,fixed=TRUE)] <- "Unvaccinated_postInf"

wanted <- c("Unvaccinated_postInf","DeltaSigH_postInf")
meta <- meta[meta$condition %in% wanted,,drop=FALSE]
if (nrow(meta)==0) {
  template <- data.frame(sample_id=colnames(expr),condition="FILL_IN_GROUP")
  write.csv(template,file.path(out,"tables","REQUIRED_sample_condition_lookup_TEMPLATE.csv"),row.names=FALSE)
  stop("Could not identify target groups. Fill the template in Stage11C_local/tables, save it as ",lookup_file," and rerun.")
}
meta$condition <- factor(meta$condition,levels=wanted)
meta <- meta[order(meta$condition,meta$sample_id),,drop=FALSE]
if (!all(wanted %in% as.character(meta$condition))) stop("Both groups must be present. Check sample metadata/lookup.")
expr <- expr[,meta$sample_id,drop=FALSE]
write.csv(meta,file.path(out,"tables","01_heatmap_sample_metadata.csv"),row.names=FALSE)
cat("Samples included:",paste(names(table(meta$condition)),table(meta$condition),collapse="; "),"\n")

## 5. Plot helpers
safe_name <- function(x) substr(gsub("[^A-Za-z0-9_-]+","_",x),1,140)
pretty_name <- function(x) gsub("_"," ",x,fixed=TRUE)
fill_scale <- scale_fill_gradientn(colors=c("#2166AC","#F7F7F7","#B2182B"), limits=c(-2,2),oob=scales::squish)

nes_plot <- function(collection) {
  d <- fg |>
    filter(.data$collection==.env$collection, is.finite(NES), !is.na(padj),padj<fdr_cutoff)
  d <- bind_rows(
    d |> filter(NES<0) |> arrange(NES) |> slice_head(n=n_nes_per_direction),
    d |> filter(NES>0) |> arrange(desc(NES)) |> slice_head(n=n_nes_per_direction)
  )
  if (!nrow(d)) return(NULL)
  d$label <- factor(pretty_name(d$pathway),levels=pretty_name(d$pathway[order(d$NES)]))
  p <- ggplot(d,aes(x=NES,y=label,fill=-log10(pmax(padj,.Machine$double.xmin)))) +
    geom_col(width=.8) + geom_vline(xintercept=0,color="grey30",linewidth=.35) +
    scale_fill_viridis_c(name=expression(-log[10](FDR)),option="C",direction=1) +
    labs(title=paste0(collection," significant immunologic/cell-type signatures"),
         subtitle="Positive NES: DeltaSigH post-infection | Negative NES: Unvaccinated post-infection",
         x="Normalised enrichment score (NES)",y=NULL) +
    theme_minimal(base_size=10) + theme(panel.grid.major.y=element_blank(),axis.text.y=element_text(size=7))
  ggsave(file.path(out,"NES",paste0(collection,"_NES_summary.pdf")),p,width=13,height=max(6,min(14,.33*nrow(d)+2)),useDingbats=FALSE)
  p
}
invisible(lapply(c("C7","C8"),nes_plot))

## 6. Pathway selection
choose_pathways <- function(collection, manual) {
  d <- fg |> filter(.data$collection==.env$collection,!is.na(padj),padj<fdr_cutoff,is.finite(NES))
  if (!is.null(manual)) {
    absent <- setdiff(manual,sets_by_collection[[collection]] |> names())
    if (length(absent)) warning("Unknown ",collection," pathways: ",paste(absent,collapse=", "))
    return(intersect(manual,d$pathway))
  }
  c(d |> filter(NES>0) |> arrange(padj,desc(NES)) |> slice_head(n=n_pathways_per_direction) |> pull(pathway),
    d |> filter(NES<0) |> arrange(padj,NES) |> slice_head(n=n_pathways_per_direction) |> pull(pathway)) |> unique()
}
selected <- list(C7=choose_pathways("C7",selected_c7),C8=choose_pathways("C8",selected_c8))
write.csv(bind_rows(lapply(names(selected),function(k) data.frame(collection=k,pathway=selected[[k]]))),
          file.path(out,"tables","02_selected_pathways.csv"),row.names=FALSE)

## 7. Leading-edge extraction (prefer Stage11B saved gene membership)
leading_tbl <- NULL
if (file.exists(files["leading"])) {
  leading_tbl <- read.csv(files["leading"],stringsAsFactors=FALSE,check.names=FALSE)
  if (!all(c("collection","pathway","gene") %in% names(leading_tbl))) leading_tbl <- NULL
}
get_leading <- function(collection,pathway) {
  if (!is.null(leading_tbl)) {
    z <- unique(leading_tbl$gene[leading_tbl$collection==collection & leading_tbl$pathway==pathway])
    z <- z[!is.na(z) & nzchar(z)]
    if (length(z)) return(z)
  }
  # Recalculate only for a pathway if its saved leading-edge genes are absent.
  x <- intersect(sets_by_collection[[collection]][[pathway]],names(ranks))
  if (length(x)<min_size) return(character())
  fg_one <- fgseaMultilevel(pathways=setNames(list(x),pathway),stats=ranks,
                            minSize=min_size,maxSize=max_size,eps=0)
  if (!nrow(fg_one)) return(character())
  fg_one$leadingEdge[[1]]
}

## 8. Detailed figures. ComplexHeatmap renders to PDF directly.
## Composite layout uses patchwork for running ES/ranked metric and
## a matching heatmap on a separate PDF page (two aligned panels in one PDF).
plot_one <- function(collection,pathway) {
  f <- fg |> filter(.data$collection==.env$collection,.data$pathway==.env$pathway) |> slice_head(n=1)
  if (!nrow(f)) return(invisible(NULL))
  leading <- intersect(get_leading(collection,pathway),rownames(expr))
  if (length(leading)<2L) {
    warning("Too few leading-edge genes represented in logCPM for ",pathway)
    return(invisible(NULL))
  }
  leading <- leading[order(abs(ranks[leading]),decreasing=TRUE)]
  leading <- head(leading,max_heatmap_genes)
  mat <- expr[leading,,drop=FALSE]
  ok <- rowSums(is.finite(mat))==ncol(mat)
  mat <- mat[ok,,drop=FALSE]
  if (nrow(mat)<2) return(invisible(NULL))
  row_sd <- apply(mat,1,sd)
  mat <- mat[is.finite(row_sd) & row_sd>0,,drop=FALSE]
  if (nrow(mat)<2) return(invisible(NULL))
  z <- t(scale(t(mat)))
  z <- pmax(-2,pmin(2,z))
  name <- paste0(collection,"__",safe_name(pathway))
  write.csv(data.frame(gene=rownames(z),z,check.names=FALSE),
            file.path(out,"tables",paste0(name,"__row_zscores.csv")),row.names=FALSE)
  annot <- HeatmapAnnotation(
    condition=meta$condition,
    col=list(condition=c(Unvaccinated_postInf="#D55E00",DeltaSigH_postInf="#0072B2")),
    annotation_name_side="left"
  )
  ht <- Heatmap(z,name="Row Z-score",col=circlize::colorRamp2(c(-2,0,2),c("#2166AC","white","#B2182B")),
                top_annotation=annot,cluster_rows=TRUE,cluster_columns=FALSE,
                column_split=meta$condition,cluster_column_slices=FALSE,
                show_column_names=TRUE,column_names_rot=45,
                row_names_gp=grid::gpar(fontsize=8),
                column_names_gp=grid::gpar(fontsize=8),
                column_title=paste0(collection,": ",pretty_name(pathway)),
                heatmap_legend_param=list(title="Row Z"))
  pdf(file.path(out,"heatmaps",paste0(name,"__leading_edge_heatmap.pdf")),
      width=11,height=max(5,min(13,.23*nrow(z)+3)),useDingbats=FALSE)
  draw(ht,heatmap_legend_side="right")
  dev.off()

  # Reconstruct the running enrichment curve from the original 11B ranking.
  pathway_genes <- intersect(sets_by_collection[[collection]][[pathway]],names(ranks))
  if (length(pathway_genes)<min_size || length(pathway_genes)>max_size) return(invisible(NULL))
  gsea_curve <- fgsea::plotEnrichment(pathway_genes,ranks) +
    labs(title=pretty_name(pathway),
         subtitle=paste0(collection," | NES ",round(f$NES,2)," | FDR ",signif(f$padj,3)),
         x="Ranked genes",y="Running enrichment score") +
    theme_classic(base_size=11)
  metric <- data.frame(position=seq_along(ranks),stat=unname(ranks))
  p_metric <- ggplot(metric,aes(position,stat)) +
    geom_line(linewidth=.25,color="grey35") + geom_hline(yintercept=0,linewidth=.25) +
    labs(x="Position in ranked gene list",y="Signed QL statistic") +
    theme_classic(base_size=10)
  composite <- gsea_curve / p_metric + plot_layout(heights=c(3,1))
  ggsave(file.path(out,"composites",paste0(name,"__GSEA_curve_ranked_metric.pdf")),
         composite,width=11,height=7,useDingbats=FALSE)
  # Combined PDF contains both the GSEA/rank panels and heatmap as two pages;
  # for precise side-by-side layout, import the vector PDFs into a layout editor.
  pdf(file.path(out,"composites",paste0(name,"__two_page_GSEA_and_heatmap.pdf")),
      width=11,height=max(7,min(13,.23*nrow(z)+3)),onefile=TRUE,useDingbats=FALSE)
  print(composite)
  draw(ht,heatmap_legend_side="right")
  dev.off()
  data.frame(collection=collection,pathway=pathway,NES=f$NES,padj=f$padj,
             leading_edge_genes_plotted=nrow(z),samples=ncol(z))
}

records <- list()
for (collection in names(selected)) {
  for (pathway in selected[[collection]]) {
    cat("Plotting ",collection," / ",pathway,"\n",sep="")
    rec <- tryCatch(plot_one(collection,pathway),error=function(e) {
      warning("Failed: ",pathway," — ",conditionMessage(e));NULL
    })
    if (!is.null(rec)) records[[length(records)+1L]] <- rec
  }
}
summary <- if(length(records)) bind_rows(records) else data.frame()
write.csv(summary,file.path(out,"tables","03_rendered_pathway_summary.csv"),row.names=FALSE)
writeLines(c(
  "Stage 11C: Local figures from existing Stage 11B fgsea results.",
  "Heatmap: per-gene Z score across individual animal pseudobulk logCPM columns.",
  "Heatmap display values are clipped to [-2,2]; the original logCPM is not changed.",
  "Leading-edge genes are taken from Stage 11B, if available.",
  "Positive NES: DeltaSigH_postInf; negative NES: Unvaccinated_postInf.",
  "Gene sets: human MSigDB projected to Macaca mulatta, compared by gene symbol to Macaca fascicularis expression.",
  "Composite PDFs currently provide curve/rank and heatmap as separate vector pages, not one side-by-side panel."
),file.path(out,"tables","04_methods_notes.txt"))
cat("Stage 11C finished. Rendered pathways:",nrow(summary),"\nOutput:",normalizePath(out),"\n")
