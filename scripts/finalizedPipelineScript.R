
#Directory layout in bash
# project/
#   ├── data/
#   │   └── GSM8666381/
#   ├── scripts/
#   │   └── 01_scRNA_edgeR_pseudobulk.R
#   ├── checkpoints/
#   ├── output/
#   │   ├── plots/
#   │   └── pseudobulk/
  
############################################################
##  scRNA-seq NHP pipeline with:
##  - SCTransform (glmGamPoi)
##  - Biological annotation (NHP markers)
##  - edgeR pseudobulk DE
############################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(glmGamPoi)
  library(dplyr)
  library(Matrix)
  library(edgeR)
  library(ggplot2)
  library(future)
})

#catch and report errors

options(error = function() {
  traceback(2)
  quit(status = 1)
})

set.seed(1234)

## -------------------- Paths -------------------------------
data_dir <- "data/GSM8666381"
# dir.create("checkpoints", showWarnings = FALSE)
# dir.create("output/plots", recursive = TRUE, showWarnings = FALSE)
# dir.create("output/pseudobulk", recursive = TRUE, showWarnings = FALSE)

## -------------------- Read data ---------------------------
files <- list.files(data_dir, full.names = TRUE)
prefixes <- unique(sub("_barcodes.*|_features.*|_matrix.*", "", basename(files)))

seurat_list <- lapply(prefixes, function(prefix) {
  
  tmpdir <- tempfile()
  dir.create(tmpdir)
  
  sample_files <- list.files(
    data_dir,
    pattern = paste0(prefix, ".*\\.gz$"),
    full.names = TRUE
  )
  
  for (f in sample_files) {
    if (grepl("barcodes", f)) file.copy(f, file.path(tmpdir, "barcodes.tsv.gz"))
    if (grepl("features", f)) file.copy(f, file.path(tmpdir, "features.tsv.gz"))
    if (grepl("matrix", f))   file.copy(f, file.path(tmpdir, "matrix.mtx.gz"))
  }
  
  counts <- Read10X(tmpdir, gene.column = 2)
  obj <- CreateSeuratObject(counts, project = prefix)
  obj$sample_id <- prefix
  
  unlink(tmpdir, recursive = TRUE)
  obj
})

names(seurat_list) <- prefixes

combined <- merge(
  seurat_list[[1]],
  y = seurat_list[-1],
  add.cell.ids = prefixes,
  project = "NHP_scRNA"
)

## -------------------- QC ----------------------------------
combined[["percent.mt"]] <- PercentageFeatureSet(combined, pattern = "^MT-")

combined <- subset(
  combined,
  subset = nFeature_RNA > 200 &
    nFeature_RNA < 2500 &
    percent.mt < 5
)

## -------------------- SCTransform -------------------------
#library(future)

dir.create("checkpoints", showWarnings = FALSE, recursive = TRUE)

options(future.globals.maxSize = 20 * 1024^3)  # 20 GB

n_workers <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", 8))
plan(multicore, workers = n_workers)

if (!file.exists("checkpoints/01_postSCT.rds")) {
  
  combined <- SCTransform(
    combined,
    method = "glmGamPoi",
    vst.flavor = "v2",
    verbose = TRUE,
    conserve.memory = TRUE
  )
  
  saveRDS(combined, "checkpoints/01_postSCT.rds")
  
} else {
  combined <- readRDS("checkpoints/01_postSCT.rds")
}


## -------------------- Dimensionality ----------------------
combined <- RunPCA(combined)
combined <- FindNeighbors(combined, dims = 1:20)
combined <- FindClusters(combined, resolution = 0.5)
combined <- RunUMAP(combined, dims = 1:20)

pdf("output/plots/UMAP_clusters.pdf")
DimPlot(combined, label = TRUE)
dev.off()

## -------------------- NHP marker annotation ----------------
## Markers conserved in macaque / NHP scRNA-seq
nhp_markers <- list(
  "CD4_T"      = c("CD3D", "CD3E", "IL7R"),
  "CD8_T"      = c("CD3D", "CD8A", "NKG7"),
  "NK"         = c("NKG7", "GNLY", "KLRD1"),
  "B_cells"    = c("MS4A1", "CD79A", "CD74"),
  "Monocytes"  = c("LYZ", "CTSS", "LGALS3"),
  "DC"         = c("FCER1A", "CST3"),
  "Platelets"  = c("PPBP", "PF4")
)

pdf("output/plots/NHP_marker_dotplot.pdf")
DotPlot(combined, features = nhp_markers) + RotatedAxis()
dev.off()

## ---- Assign identities manually after inspection ---------
## MODIFY this mapping if needed after viewing dotplot

new.cluster.ids <- c(
  "Monocytes",
  "CD4_T",
  "CD8_T",
  "B_cells",
  "NK",
  "DC",
  "Platelets"
)

names(new.cluster.ids) <- levels(combined)

combined <- RenameIdents(combined, new.cluster.ids)
combined$cell_type <- Idents(combined)

pdf("output/plots/UMAP_celltypes.pdf")
DimPlot(combined, label = TRUE) + NoLegend()
dev.off()

saveRDS(combined, "checkpoints/02_annotated_object.rds")

## ==========================================================
## =============== PSEUDOBULK + edgeR =======================
## ==========================================================

## --------- Aggregate counts (sample × cell type) ----------
pb <- AggregateExpression(
  combined,
  group.by = c("sample_id", "cell_type"),
  assays = "RNA",
  slot = "counts",
  return.seurat = FALSE
)

pb_counts <- pb$RNA
saveRDS(pb_counts, "output/pseudobulk/pseudobulk_counts.rds")

## --------- Build sample metadata --------------------------
meta <- colnames(pb_counts) |>
  strsplit("_") |>
  do.call(rbind, _) |>
  as.data.frame()

colnames(meta) <- c("sample_id", "cell_type")
meta$group <- ifelse(grepl("delta", meta$sample_id), "delta", "control")

rownames(meta) <- colnames(pb_counts)

## --------- edgeR analysis per cell type -------------------
results_list <- list()

for (ct in unique(meta$cell_type)) {
  
  keep <- meta$cell_type == ct
  y <- DGEList(pb_counts[, keep], samples = meta[keep, ])
  
  y <- calcNormFactors(y)
  design <- model.matrix(~ group, y$samples)
  
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  qlf <- glmQLFTest(fit, coef = 2)
  
  res <- topTags(qlf, n = Inf)$table
  res$gene <- rownames(res)
  res$cell_type <- ct
  
  write.csv(
    res,
    file = paste0("output/pseudobulk/edgeR_", ct, ".csv"),
    row.names = FALSE
  )
  
  results_list[[ct]] <- res
}

final_results <- bind_rows(results_list)
saveRDS(final_results, "output/pseudobulk/edgeR_all_celltypes.rds")

############################################################
## END OF PIPELINE
############################################################
























