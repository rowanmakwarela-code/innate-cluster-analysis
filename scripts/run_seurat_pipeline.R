

# Load libraries
library(Seurat)
library(patchwork)
library(ggplot2)
library(dplyr)

# set working directory
# setwd('~/Desktop/Working on/PDOC/Ian/IAN/NHP_project/')
# getwd()

# Check the extracted folder structure
list.dirs(".", recursive = FALSE)

# List files in specified dir
list.files("./GSM8666381")

# Show me the first 6 files in specified dir
list.files("./GSM8666381")[1:6]


# Point me to where the files are
data_dir <- "./GSM8666381"

# temporarily rename files before reading
# Create an object for listing files in specified directory
files <- list.files(data_dir, full.names = TRUE)

# Find unique sample prefixes (names)
# essentially extracts the first string prior to...
prefixes <- unique(sub("_barcodes.*|_features.*|_matrix.*", "", basename(files)))

# Read all samples
# Loop over samples and create a temporary 10X directories
seurat_list <- lapply(prefixes, function(prefix) {
  # Create temporary directory
  tmpdir <- tempfile()
  dir.create(tmpdir)
  
  # Find the matching files for this sample
  sample_files <- list.files(data_dir, pattern = paste0(prefix, ".*\\.gz$"), full.names = TRUE)
  
  # Rename copies into standard 10X names
  for (f in sample_files) {
    if (grepl("barcodes", f)) file.copy(f, file.path(tmpdir, "barcodes.tsv.gz"))
    if (grepl("features", f)) file.copy(f, file.path(tmpdir, "features.tsv.gz"))
    if (grepl("matrix", f))   file.copy(f, file.path(tmpdir, "matrix.mtx.gz"))
  }
  
  # Read 10X matrix as a sparse matrix and uses gene names from column 2
  counts <- Read10X(data.dir = tmpdir, gene.column = 2)
  
  # Create Seurat object for each sample
  obj <- CreateSeuratObject(counts = counts, project = prefix)
  obj$sample_id <- prefix
  
  # clean up temp fies
  unlink(tmpdir, recursive = TRUE)
  return(obj)
})

names(seurat_list) <- prefixes

#Merge into one combined object
combined <- merge(seurat_list[[1]], y = seurat_list[-1],
                  add.cell.ids = prefixes, project = "GSE283562")
combined

# The [[ operator can add columns to object metadata. This is a great place to stash QC stats
combined[["percent.mt"]] <- PercentageFeatureSet(combined, pattern = "^MT-")

# FeatureScatter is typically used to visualize feature-feature relationships, but can be used
# for anything calculated by the object, i.e. columns in object metadata, PC scores etc.

# plot
plot1 <- FeatureScatter(combined, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(combined, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")

# save plots
pdf("QC_plots.pdf")
plot1 + plot2
dev.off()

# take cells with noless than 200 and nomore than 2.5k rna molecules and mitochondrial rna less than 5%
combined <- subset(combined, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)

#-------------------------- **Normalizing the data** ----------#

combined <- SCTransform(combined, verbose = TRUE)

#----- **Perform linear dimensional reduction** -------#
combined <- RunPCA(combined, features = VariableFeatures(object = combined))

# Examine and visualize PCA results a few different ways
#print(combined[["pca"]], dims = 1:5, nfeatures = 5)
# visualize PCA
plot5 <- VizDimLoadings(combined, dims = 1:2, reduction = "pca")

pdf("PCA.pdf")
plot5
dev.off()

# PCA no legend
plot6 <- DimPlot(combined, reduction = "pca") + NoLegend()

# save PCA without legend
pdf("PCA_noLegend.pdf")
plot6
dev.off()

# Plot heatmap
plot7 <- DimHeatmap(combined, dims = 1:10, cells = 500, balanced = TRUE) # changed from 15 (complains about plot margins) to 10 (works)

# save heatmap
pdf("heatmap.pdf")
plot7
dev.off()

#---- **Determine the ‘dimensionality’ of the dataset**----__#
ElbowPlot(combined)

#---------------- **Cluster the cells** ---------------#
combined <- FindNeighbors(combined, dims = 1:10)
combined <- FindClusters(combined, resolution = 0.5)

#--- **Run non-linear dimensional reduction (UMAP/tSNE)** ---#
combined <- RunUMAP(combined, dims = 1:10)

# note that you can set `label = TRUE` or use the LabelClusters function to help label
# individual clusters
# Plot umap
plot8 <- DimPlot(combined, reduction = "umap")

# save heatmap
pdf("umap.pdf")
plot8
dev.off()

# save object
saveRDS(combined, file = "../output/NHP_delta_sigH.rds")

#--**Finding differentially expressed features (cluster biomarkers)** ---#
# find all markers of cluster 2
cluster2.markers <- FindMarkers(combined, ident.1 = 2) # not necessary to run
head(cluster2.markers, n = 5)

# find all markers distinguishing cluster 5 from clusters 0 and 3
cluster5.markers <- FindMarkers(combined, ident.1 = 5, ident.2 = c(0, 3))# not necessary to run
head(cluster5.markers, n = 5)

# find markers for every cluster compared to all remaining cells, report only the positive
# ones
pbmc.markers <- FindAllMarkers(combined, only.pos = TRUE)
pbmc.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1)

cluster0.markers <- FindMarkers(combined, ident.1 = 0, logfc.threshold = 0.25, test.use = "roc", only.pos = TRUE)

# Violins
plot9 <- VlnPlot(combined, features = c("MS4A1", "CD79A")) #can change genes

# save heatmap
pdf("violin.pdf")
plot9
dev.off()

plot10 <- VlnPlot(combined, features = c("NKG7", "PF4"), slot = "counts", log = TRUE)

# save heatmap
pdf("violinPlots.pdf")
plot10
dev.off()


plot11 <- FeaturePlot(combined, features = c("MS4A1", "GNLY", "CD3E", "CD14", "FCER1A", "FCGR3A", "LYZ", "PPBP", "CD8A"))

# save heatmap
pdf("features_Plot.pdf")
plot11
dev.off()

#---- *Assigning cell type identity to clusters* ----#

















































































