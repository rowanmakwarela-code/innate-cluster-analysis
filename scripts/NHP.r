
#---------- Downloading the Expression Matrix ---------
#Do this in terminal not inside script
# Create project directory structure
# mkdir -p ~/Downloads/IAN/NHP
# cd ~/MRA_Analysis
# 
# # Download the gene expression matrix
# curl -O https://ftp.ncbi.nlm.nih.gov/geo/series/GSE283nnn/GSE283562/suppl/GSE283562_RAW.tar
# 
# # Decompress the file
# tar -xvf GSE283562_RAW.tar

# ----load the matrix.mtx.gz, features.tsv.gz, and barcodes.tsv.gz files into a Seurat or SingleCellExperiment object ----#

# Install libraries
install.packages("Seurat")

# Load libraries
library(Seurat)
library(patchwork)
library(ggplot2)
library(dplyr)

# set working directory
setwd('~/Desktop/Working on/PDOC/Ian/IAN/NHP_project/')
getwd()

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

plot1 <- FeatureScatter(combined, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(combined, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

# take cells with noless than 200 and nomore than 2.5k rna molecules and mitochondrial rna less than 5%
combined <- subset(combined, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)

#-------------------------- **Normalizing the data** ---------------------------#
#combined <- NormalizeData(combined) #Gives me memory issues data to large
# library(future)
# plan("multicore", workers = 4)  # if on Linux/Mac
# options(future.globals.maxSize = 20 * 1024^3)  # 20GB limit
# 
# combined <- SCTransform(combined, verbose = TRUE)

# seurat_list <- lapply(seurat_list, function(obj) {
#   obj <- NormalizeData(obj)
#   obj <- FindVariableFeatures(obj)
#   return(obj)
# })
# 
# combined <- merge(seurat_list[[1]], y = seurat_list[-1])

# seurat_list <- lapply(seurat_list, function(obj) {
#   obj <- SCTransform(obj, verbose = FALSE)
# })
# features <- SelectIntegrationFeatures(seurat_list)
# seurat_list <- PrepSCTIntegration(seurat_list, anchor.features = features)
# anchors <- FindIntegrationAnchors(seurat_list, normalization.method = "SCT")
# combined <- IntegrateData(anchors, normalization.method = "SCT")

combined <- SCTransform(combined, verbose = TRUE)













