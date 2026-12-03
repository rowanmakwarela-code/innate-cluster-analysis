
#===========================#
# 0. Load libraries
#===========================#
  
  suppressPackageStartupMessages({
    library(Seurat)
    library(glmGamPoi)
    library(edgeR)
    library(dplyr)
    library(ggplot2)
    library(patchwork)
  })

#===========================#
# 1. Input data
#===========================#
#data_dir <- ".data/GSM8666381" # if working on cluster
data_dir <- "~/Documents/PostDoc/2025/others/Ian/IAN/NHP_project/GSM8666381" # if working on local machine

files <- list.files(data_dir, full.names = TRUE)

prefixes <- unique(sub("_barcodes.*|_features.*|_matrix.*", "", basename(files)))

#===========================#
# 2. Read 10X samples safely
#===========================#  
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
    
    obj <- CreateSeuratObject(
      counts = counts,
      project = prefix,
      min.cells = 3,
      min.features = 200
    )
    
    obj$sample_id <- prefix
    
    unlink(tmpdir, recursive = TRUE)
    return(obj)
  })

names(seurat_list) <- prefixes

#===========================#
# 3. Merge samples
#===========================#  
  combined <- merge(
    seurat_list[[1]],
    y = seurat_list[-1],
    add.cell.ids = prefixes,
    project = "GSE283562"
  )

#===========================#
#4. QC metrics & filtering
#===========================# 
combined[["percent.mt"]] <- PercentageFeatureSet(combined, pattern = "^MT-")

pdf("QC_plots.pdf")
FeatureScatter(combined, "nCount_RNA", "percent.mt") +
  FeatureScatter(combined, "nCount_RNA", "nFeature_RNA")
dev.off()

combined <- subset(
  combined,
  subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5
)

#===========================#
#  5. SCTransform (glmGamPoi)
#===========================#  
  combined <- SCTransform(
    combined,
    method = "glmGamPoi",
    verbose = TRUE
  ) # Do NOT run NormalizeData / ScaleData after this
saveRDS(combined, "NHP_Tcell_checkpoints/01_postSCT.rds")
#===========================#
 # 6. PCA + clustering
#===========================#
combined <- RunPCA(combined, npcs = 30)

combined <- FindNeighbors(combined, dims = 1:10)
combined <- FindClusters(combined, resolution = 0.5)

combined <- RunUMAP(combined, dims = 1:10)

#===========================#
#  7. Biological annotation
#===========================# 
  new.cluster.ids <- c(
    "CD4+ T cells-1",          # 0
    "CD8a+/NK",                # 1
    "CD8b+/NK",                # 2
    "CD4+ T cells-2",          # 3
    "CD8ab+/NK",               # 4
    "T cell doublets",         # 5
    "Proliferative T cells",   # 6
    "B cells",                 # 7
    "gamma T cells",           # 8
    "IFN responsive T cells"   # 9
  )

names(new.cluster.ids) <- levels(combined)

combined <- RenameIdents(combined, new.cluster.ids)
combined$cell_type <- Idents(combined)

#===========================#
#  8. Annotated UMAP
#===========================#  
  markers <- list(
    CD4_T     = c("CD3D", "CD4", "IL7R"),
    CD8A_NK  = c("CD8A", "NKG7"),
    CD8B_NK  = c("CD8B", "GZMB"),
    GammaT   = c("TRDC", "TRGC1"),
    IFN      = c("ISG15", "IFIT3", "MX1"),
    Prolif   = c("MKI67", "TOP2A"),
    Bcell    = c("MS4A1", "CD79A")
  )

pdf("Marker_validation.pdf")
DotPlot(combined, features = markers) + RotatedAxis()
dev.off()

#===========================#
#  10. edgeR pseudobulk DE
#===========================#  
# Aggregate counts
    pb <- AggregateExpression(
    combined,
    group.by = c("sample_id", "cell_type"),
    assays = "RNA",
    slot = "counts",
    return.seurat = FALSE
  )$RNA

# Aggregate counts  
meta <- data.frame(
  sample = colnames(pb),
  cell_type = sub(".*_", "", colnames(pb))
)

dge <- DGEList(counts = pb)
dge <- calcNormFactors(dge)

design <- model.matrix(~ cell_type, meta)
dge <- estimateDisp(dge, design)
fit <- glmQLFit(dge, design)

# Example contrast (IFN vs CD4 T cells)  
contrast <- makeContrasts(
  IFN_vs_CD4 = cell_typeIFN.responsive.T.cells - cell_typeCD4..T.cells.1,
  levels = design
)

res <- glmQLFTest(fit, contrast = contrast)

de_results <- topTags(res, n = Inf)$table
write.csv(de_results, "edgeR_IFN_vs_CD4.csv")

#===========================#
#  11. Save final object
#===========================#
  saveRDS(combined, "NHP_Tcell_SCTransform_annotated.rds")

  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  