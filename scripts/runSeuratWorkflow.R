
library(Seurat)
library(patchwork)
library(ggplot2)
library(dplyr)

dir.create("checkpoints", showWarnings = FALSE)
dir.create("plots", showWarnings = FALSE)
dir.create("output", showWarnings = FALSE)

data_dir <- "./GSM8666381"

#1 read and merge
if (!file.exists("checkpoints/01_merged_raw.rds")) {
  
  files <- list.files(data_dir, full.names = TRUE)
  prefixes <- unique(sub("_barcodes.*|_features.*|_matrix.*", "", basename(files)))
  
  seurat_list <- lapply(prefixes, function(prefix) {
    tmpdir <- tempfile()
    dir.create(tmpdir)
    
    sample_files <- list.files(data_dir, pattern = paste0(prefix, ".*\\.gz$"),
                               full.names = TRUE)
    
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
  
  combined <- merge(seurat_list[[1]], y = seurat_list[-1],
                    add.cell.ids = prefixes, project = "GSE283562")
  
  saveRDS(combined, "checkpoints/01_merged_raw.rds")
} else {
  combined <- readRDS("checkpoints/01_merged_raw.rds")
}

#2 QC and filtering
if (!file.exists("checkpoints/02_postQC.rds")) {
  
  combined[["percent.mt"]] <- PercentageFeatureSet(combined, "^MT-")
  
  pdf("plots/QC_scatter.pdf")
  FeatureScatter(combined, "nCount_RNA", "percent.mt") +
    FeatureScatter(combined, "nCount_RNA", "nFeature_RNA")
  dev.off()
  
  combined <- subset(
    combined,
    subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5
  )
  
  saveRDS(combined, "checkpoints/02_postQC.rds")
} else {
  combined <- readRDS("checkpoints/02_postQC.rds")
}

#3 SCTransform
if (!file.exists("checkpoints/03_postSCT.rds")) {
  
  combined <- SCTransform(
    combined,
    method = "glmGamPoi",
    vst.flavor = "v2",
    verbose = TRUE
  )
  
  saveRDS(combined, "checkpoints/03_postSCT.rds")
} else {
  combined <- readRDS("checkpoints/03_postSCT.rds")
}

#4 PCA clustering 
if (!file.exists("checkpoints/04_clustered.rds")) {
  
  combined <- RunPCA(combined)
  combined <- FindNeighbors(combined, dims = 1:10)
  combined <- FindClusters(combined, resolution = 0.5)
  combined <- RunUMAP(combined, dims = 1:10)
  
  pdf("plots/PCA.pdf")
  DimPlot(combined, reduction = "pca")
  dev.off()
  
  pdf("plots/UMAP.pdf")
  DimPlot(combined, reduction = "umap", label = TRUE)
  dev.off()
  
  saveRDS(combined, "checkpoints/04_clustered.rds")
} else {
  combined <- readRDS("checkpoints/04_clustered.rds")
}

#5  Differential gene expression analysis
if (!file.exists("output/markers_all.rds")) {
  
  markers <- FindAllMarkers(combined, only.pos = TRUE)
  saveRDS(markers, "output/markers_all.rds")
  
}

#6 save
saveRDS(combined, "output/NHP_delta_sigH_final.rds")

















