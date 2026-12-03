#!/usr/bin/env Rscript
## Stage 12A: post-infection lymphoid + myeloid NicheNet preparation
## No integration, reclustering, DE testing, or orthology inference is performed.

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
})

project_dir <- Sys.getenv("NHP_PROJECT_DIR", "/scratch/mskmoe003/Sc-rnaseq/projects/nhp_work")
setwd(project_dir)
options(stringsAsFactors = FALSE)

lymph_file <- "output/figure4A_final/NHP_Figure4A_final_annotated.rds"
myeloid_file <- "checkpoints/Figure6A_final_annotation/01_Figure6A_myeloid17_final_annotated.rds"
out <- "output/NicheNet/Stage12A_postInf"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (p in c("tables", "objects", "logs")) dir.create(file.path(out, p), showWarnings = FALSE)

write_table <- function(x, name) write.csv(x, file.path(out, "tables", name), row.names = FALSE, na = "")
logmsg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), ..., "\n")
stopifnot(file.exists(lymph_file), file.exists(myeloid_file))

condition_map <- data.frame(
  GSM = paste0("GSM866", 6381:6403),
  condition = c(rep("Naive", 4), rep("BCG_postVac", 4), rep("DeltaSigH_postVac", 4),
                rep("Unvaccinated_postInf", 3), rep("BCG_postInf", 4), rep("DeltaSigH_postInf", 4))
)
target_conditions <- c("Unvaccinated_postInf", "DeltaSigH_postInf")
target_gsm <- condition_map$GSM[condition_map$condition %in% target_conditions]
write_table(condition_map, "01_experimental_design.csv")

lymph_map <- c(
  "0"="CD4+ T cells-1", "1"="T cell doublets", "3"="CD8a+/NK",
  "5"="CD8b+/NK", "8"="B cells", "9"="CD8ab+/NK",
  "10"="Proliferative T cells", "11"="gamma-delta T cells",
  "13"="IFN responsive T cells", "15"="CD4+ T cells-2"
)
myeloid_map <- c(
  "0"="Proliferative inflammatory myeloid", "1"="Macrophage-1",
  "2"="Alveolar/resident macrophage-1", "3"="Alveolar/resident macrophage-2",
  "4"="Inflammatory macrophage-1", "5"="DC3-like", "6"="Macrophage-2",
  "7"="Proliferative pDC-like", "8"="Alveolar/resident macrophage-3",
  "9"="Inflammatory macrophage-2", "10"="Mac-IFN", "11"="cDC2",
  "12"="Activated cDC2/DC3", "13"="pDC", "14"="Inflammatory monocyte",
  "15"="Mast cell", "19"="cDC1"
)

get_counts <- function(obj) {
  if (!"RNA" %in% Assays(obj)) stop("RNA assay absent; cannot prepare NicheNet inputs")
  x <- tryCatch(LayerData(obj, assay="RNA", layer="counts"), error=function(e) NULL)
  if (is.null(x)) x <- tryCatch(GetAssayData(obj, assay="RNA", slot="counts"), error=function(e) NULL)
  if (is.null(x)) stop("RNA counts missing or split across layers; join layers explicitly before Stage 12A")
  if (!inherits(x, "sparseMatrix")) x <- as(x, "dgCMatrix")
  x
}

extract_gsm <- function(meta, cell_names) {
  candidates <- c("sample_id", "sample", "orig.ident", "GSM", "gsm", "Sample")
  vals <- rep(NA_character_, length(cell_names))
  for (field in candidates[candidates %in% colnames(meta)]) {
    s <- as.character(meta[[field]])
    match_gsm <- regmatches(s, regexpr("GSM[0-9]{7}", s))
    match_gsm[!grepl("^GSM[0-9]{7}$", match_gsm)] <- NA_character_
    vals[is.na(vals)] <- match_gsm[is.na(vals)]
  }
  from_names <- regmatches(cell_names, regexpr("GSM[0-9]{7}", cell_names))
  from_names[!grepl("^GSM[0-9]{7}$", from_names)] <- NA_character_
  vals[is.na(vals)] <- from_names[is.na(vals)]
  vals
}

prepare <- function(file, compartment, annotation_map) {
  logmsg("Reading", compartment, file)
  obj <- readRDS(file)
  if (!inherits(obj, "Seurat")) stop(compartment, ": file is not a Seurat object")
  counts <- get_counts(obj)
  meta <- obj[[]]
  if (!identical(colnames(counts), rownames(meta))) {
    if (!setequal(colnames(counts), rownames(meta))) stop(compartment, ": counts/metadata cells differ")
    meta <- meta[colnames(counts), , drop=FALSE]
  }
  gsm <- extract_gsm(meta, colnames(counts))
  if (anyNA(gsm)) stop(compartment, ": could not assign GSM to ", sum(is.na(gsm)), " cells")
  if (any(!gsm %in% condition_map$GSM)) stop(compartment, ": unrecognised GSM identifiers")
  condition <- condition_map$condition[match(gsm, condition_map$GSM)]
  keep <- condition %in% target_conditions
  if (!any(keep)) stop(compartment, ": no target post-infection cells")
  counts <- counts[, keep, drop=FALSE]
  meta <- meta[keep, , drop=FALSE]
  gsm <- gsm[keep]; condition <- condition[keep]

  ## Prefer the original clustering key, not a pre-existing descriptive annotation.
  candidate_cols <- c("seurat_clusters", "RNA_snn_res.0.5")
  cluster_col <- candidate_cols[candidate_cols %in% colnames(meta)][1]
  if (is.na(cluster_col)) stop(compartment, ": no recognised original cluster column. Inspect metadata and add its name.")
  original_cluster <- as.character(meta[[cluster_col]])
  if (any(!original_cluster %in% names(annotation_map))) {
    stop(compartment, ": unmapped clusters: ", paste(unique(original_cluster[!original_cluster %in% names(annotation_map)]), collapse=", "),
         ". Check whether seurat_clusters was overwritten; use the correct original cluster column.")
  }
  cell_type <- unname(annotation_map[original_cluster])
  new_ids <- paste0(if (compartment == "Lymphoid") "LYM__" else "MYE__", colnames(counts))
  if (anyDuplicated(new_ids)) stop(compartment, ": duplicated cell IDs")
  colnames(counts) <- new_ids
  result_meta <- data.frame(
    cell_id=new_ids, original_cell_id=rownames(meta), sample_id=gsm,
    condition=condition, compartment=compartment, original_cluster=original_cluster,
    cell_type=cell_type, population=paste(compartment, cell_type, sep=" | "),
    stringsAsFactors=FALSE, row.names=new_ids
  )
  logmsg(compartment, ":", nrow(counts), "features;", ncol(counts), "post-infection cells")
  list(counts=counts, meta=result_meta)
}

lym <- prepare(lymph_file, "Lymphoid", lymph_map)
mye <- prepare(myeloid_file, "Myeloid", myeloid_map)

cat("Lymphoid object components:\n")
print(names(lym))

cat("\nMyeloid object components:\n")
print(names(mye))

cat("\nLymphoid metadata dimensions:\n")
print(dim(lym$meta))

cat("\nMyeloid metadata dimensions:\n")
print(dim(mye$meta))

cat("\nLymphoid and myeloid counts:\n")
print(sapply(lym, class))
print(sapply(mye, class))

## Both objects derive from the same experiment; check cell overlaps before prefixing.
original_overlap <- intersect(lym$meta$original_cell_id, mye$meta$original_cell_id)
write_table(data.frame(original_cell_id=original_overlap), "02_cross_compartment_barcode_overlap.csv")

## =========================================================
## Diagnose overlapping lymphoid/myeloid cell IDs
## =========================================================

original_overlap <- intersect(
  lym$meta$original_cell_id,
  mye$meta$original_cell_id
)

cat("Overlapping original cell IDs:",
    length(original_overlap), "\n")

if (length(original_overlap) > 0L) {
  
  overlap_qc <- data.frame(
    cell_id = original_overlap,
    
    lymphoid_sample = lym$meta$sample_id[
      match(original_overlap, lym$meta$original_cell_id)
    ],
    
    myeloid_sample = mye$meta$sample_id[
      match(original_overlap, mye$meta$original_cell_id)
    ],
    
    lymphoid_cell_type = lym$meta$cell_type[
      match(original_overlap, lym$meta$original_cell_id)
    ],
    
    myeloid_cell_type = mye$meta$cell_type[
      match(original_overlap, mye$meta$original_cell_id)
    ]
  )
  
  overlap_qc$same_sample <-
    overlap_qc$lymphoid_sample ==
    overlap_qc$myeloid_sample
  
  print(table(
    overlap_qc$same_sample,
    useNA = "ifany"
  ))
  
  print(head(overlap_qc, 20))
  
  write_table(
    overlap_qc,
    "02_cross_compartment_barcode_overlap.csv"
  )
}

## ============================================================
## Stage 12A: Resolve cross-compartment overlapping cells
## Conservative strategy: exclude from BOTH compartments
## ============================================================

original_overlap <- intersect(
  lym$meta$original_cell_id,
  mye$meta$original_cell_id
)

n_overlap <- length(original_overlap)

message(
  "Overlapping original cell IDs detected: ",
  n_overlap
)

if (n_overlap > 0L) {
  
  # Preserve a record of the excluded cells
  overlap_exclusion <- data.frame(
    original_cell_id = original_overlap,
    reason = "Conflicting lymphoid/myeloid annotation",
    action = "Excluded from both compartments",
    stringsAsFactors = FALSE
  )
  
  write_table(
    overlap_exclusion,
    "02b_excluded_cross_compartment_cells.csv"
  )
  
  # Identify cells to retain in each compartment
  keep_lym <- !lym$meta$original_cell_id %in%
    original_overlap
  
  keep_mye <- !mye$meta$original_cell_id %in%
    original_overlap
  
  # Filter metadata and expression matrices together
  lym$meta <- lym$meta[keep_lym, , drop = FALSE]
  lym$counts <- lym$counts[, keep_lym, drop = FALSE]
  
  mye$meta <- mye$meta[keep_mye, , drop = FALSE]
  mye$counts <- mye$counts[, keep_mye, drop = FALSE]
  
  # Verify that metadata and expression matrices remain aligned
  stopifnot(
    identical(colnames(lym$counts), rownames(lym$meta)),
    identical(colnames(mye$counts), rownames(mye$meta)),
    length(intersect(
      lym$meta$original_cell_id,
      mye$meta$original_cell_id
    )) == 0L
  )
  # Confirm that no overlapping original IDs remain
  remaining_overlap <- intersect(
    lym$meta$original_cell_id,
    mye$meta$original_cell_id
  )
  
  stopifnot(length(remaining_overlap) == 0L)
  
  message(
    "Overlap resolved. Remaining cells: ",
    "Lymphoid = ", ncol(lym$counts),
    "; Myeloid = ", ncol(mye$counts),
    "; Combined = ",
    ncol(lym$counts) + ncol(mye$counts)
  )
}

lym_genes <- rownames(lym$counts); mye_genes <- rownames(mye$counts)
common_genes <- intersect(lym_genes, mye_genes)
write_table(data.frame(metric=c("lymphoid_genes", "myeloid_genes", "shared_genes", "lymphoid_only", "myeloid_only"),
                       value=c(length(lym_genes), length(mye_genes), length(common_genes),
                               length(setdiff(lym_genes,mye_genes)), length(setdiff(mye_genes,lym_genes)))), "03_feature_overlap_QC.csv")
if (length(common_genes) < 1000) stop("Fewer than 1000 shared genes; gene identifiers may differ across objects")
if (anyDuplicated(lym_genes) || anyDuplicated(mye_genes)) stop("Duplicated feature names; resolve before merge")

## Intersect features to preserve exact matching rows and sparse memory representation.
combined_counts <- cbind(lym$counts[common_genes, , drop=FALSE], mye$counts[common_genes, , drop=FALSE])
combined_meta <- rbind(lym$meta, mye$meta)
combined_meta <- combined_meta[colnames(combined_counts), , drop=FALSE]
stopifnot(identical(rownames(combined_meta), colnames(combined_counts)))
if (anyNA(combined_meta$condition) || anyNA(combined_meta$population)) stop("Missing combined annotations")

## Require all seven expected animals in each compartment (warn rather than fabricate cells).
observed <- unique(combined_meta[, c("compartment", "sample_id", "condition")])
write_table(observed[order(observed$compartment, observed$sample_id), ], "04_observed_samples.csv")
missing_by_compartment <- do.call(rbind, lapply(c("Lymphoid", "Myeloid"), function(comp) {
  missing <- setdiff(target_gsm, observed$sample_id[observed$compartment == comp])
  data.frame(compartment=rep(comp,length(missing)), sample_id=missing)
}))
write_table(missing_by_compartment, "05_missing_samples_by_compartment.csv")
if (nrow(missing_by_compartment)) warning("Some target animals have no cells in one compartment; inspect 05_missing_samples_by_compartment.csv")

qc_counts <- as.data.frame(table(combined_meta$compartment, combined_meta$condition, combined_meta$sample_id,
                                  combined_meta$population), stringsAsFactors=FALSE)
colnames(qc_counts) <- c("compartment", "condition", "sample_id", "population", "n_cells")
qc_counts <- qc_counts[qc_counts$n_cells > 0, , drop=FALSE]
write_table(qc_counts, "06_cells_per_population_sample.csv")

pop_summary <- aggregate(n_cells ~ compartment + condition + population, data=qc_counts, FUN=sum)
write_table(pop_summary, "07_cells_per_population_condition.csv")
rep_summary <- aggregate(sample_id ~ compartment + condition + population, data=qc_counts, FUN=function(x) length(unique(x)))
colnames(rep_summary)[colnames(rep_summary)=="sample_id"] <- "n_animals_with_cells"
write_table(rep_summary, "08_animals_per_population_condition.csv")

## NicheNet requires ligand/receptor/target prior compatibility, NOT just matching symbols.
feature_qc <- data.frame(
  feature=common_genes,
  ensembl_like=grepl("^ENS[A-Z]*G[0-9]+", common_genes),
  gene_symbol_like=!grepl("^ENS[A-Z]*G[0-9]+", common_genes),
  stringsAsFactors=FALSE
)
write_table(feature_qc, "09_gene_identifier_audit.csv")
write_table(data.frame(
  check=c("human_orthologue_mapping", "human_nichenet_prior_overlap", "ligand_receptor_target_coverage"),
  status="NOT YET ASSESSED",
  explanation="Requires explicit orthology mapping and a versioned NicheNet prior in Stage 12B"
), "10_cross_species_prior_readiness.csv")

## Raw RNA counts retained for downstream expression and ligand/receptor screening.
combined <- CreateSeuratObject(counts=combined_counts, meta.data=combined_meta, project="NHP_NicheNet_postInf")
DefaultAssay(combined) <- "RNA"
Idents(combined) <- "population"
combined@misc$stage12A <- list(
  comparison="DeltaSigH_postInf_vs_Unvaccinated_postInf",
  feature_policy="intersection of original RNA feature names",
  orthology="not yet mapped", input_lymphoid=lymph_file, input_myeloid=myeloid_file
)
object_path <- file.path(out, "objects", "12A_combined_postInf_lymphoid_myeloid_RNA.rds")
saveRDS(combined, object_path, compress=TRUE)
saveRDS(list(meta=combined_meta, genes=common_genes),
        file.path(out, "objects", "12A_metadata_and_genes.rds"))

logmsg("SUCCESS. Saved", object_path)
logmsg("Genes:", nrow(combined), "Cells:", ncol(combined),
       "Animals:", length(unique(combined$sample_id)),
       "Populations:", length(unique(combined$population)))
logmsg("Review 03_feature_overlap_QC.csv, 05_missing_samples_by_compartment.csv, 08_animals_per_population_condition.csv, and 10_cross_species_prior_readiness.csv")
writeLines(capture.output(sessionInfo()), file.path(out, "logs", "sessionInfo.txt"))
