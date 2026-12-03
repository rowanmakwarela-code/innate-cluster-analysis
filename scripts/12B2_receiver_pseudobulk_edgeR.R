#!/usr/bin/env Rscript
## Stage 12B.2: Animal-level receiver eligibility and pseudobulk edgeR
## DeltaSigH_postInf versus Unvaccinated_postInf. No ligand activity here.
suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
  library(edgeR)
})
project_dir <- Sys.getenv('NHP_PROJECT_DIR', '/scratch/mskmoe003/Sc-rnaseq/projects/nhp_work')
setwd(project_dir)
input <- 'output/NicheNet/Stage12A_postInf/objects/12A_combined_postInf_lymphoid_myeloid_RNA.rds'
map_file <- 'output/NicheNet/Stage12B1_postInf/tables/04_accepted_one_to_one_mapping.csv'
out <- 'output/NicheNet/Stage12B2_postInf'
dir.create(file.path(out,'tables','DE_by_population'), recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,'logs'),recursive=TRUE,showWarnings=FALSE)
logmsg <- function(...) cat(format(Sys.time(),'%F %T'),..., '\n')
write_csv <- function(x, filename) write.csv(x,filename,row.names=FALSE,na='')
stopifnot(file.exists(input),file.exists(map_file))
obj <- readRDS(input)
counts <- SeuratObject::LayerData(obj,assay='RNA',layer='counts')
meta <- obj[[]]
stopifnot(identical(colnames(counts),rownames(meta)))
required <- c('sample_id','condition','compartment','population','cell_type')
stopifnot(all(required %in% colnames(meta)))
if (anyNA(meta[,required])) stop('Missing metadata in required columns')
meta[] <- lapply(meta, function(x) if(is.factor(x)) as.character(x) else x)
conds <- c('Unvaccinated_postInf','DeltaSigH_postInf')
stopifnot(setequal(unique(meta$condition),conds))
# Exclude annotated doublets consistently with Stage 12B.1.
active <- !grepl('doublet',meta$cell_type,ignore.case=TRUE)
meta <- meta[active,,drop=FALSE]
counts <- counts[,active,drop=FALSE]
if (anyDuplicated(rownames(counts))) stop('Duplicate gene feature IDs')
if (length(unique(meta$sample_id)) != 7L) stop('Expected 7 animals')
if (any(tapply(meta$condition,meta$sample_id,function(x) length(unique(x)))!=1L))
  stop('An animal is assigned to more than one condition')
map <- read.csv(map_file,stringsAsFactors=FALSE)
stopifnot(all(c('input_feature','hsapiens_homolog_associated_gene_name') %in% names(map)))
map <- unique(map[,c('input_feature','hsapiens_homolog_associated_gene_name')])
if (anyDuplicated(map$input_feature) || anyDuplicated(map$hsapiens_homolog_associated_gene_name)) stop('Mapping not unique')
name_map <- setNames(map$hsapiens_homolog_associated_gene_name,map$input_feature)
# Animal-level population cell counts, including explicit zero-cell combinations.
animals <- unique(meta[,c('sample_id','condition'),drop=FALSE])
populations <- sort(unique(meta$population))
cell_count <- as.data.frame(table(population=meta$population,sample_id=meta$sample_id),stringsAsFactors=FALSE)
names(cell_count)[3] <- 'n_cells'
cell_count <- merge(cell_count,animals,by='sample_id',all.x=TRUE,sort=FALSE)
comp <- unique(meta[,c('population','compartment'),drop=FALSE])
if(anyDuplicated(comp$population)) stop('Population maps to multiple compartments')
cell_count <- merge(cell_count,comp,by='population',all.x=TRUE,sort=FALSE)
cell_count <- cell_count[,c('population','compartment','sample_id','condition','n_cells')]
cell_count <- cell_count[order(cell_count$compartment,cell_count$population,cell_count$condition,cell_count$sample_id),]
write_csv(cell_count,file.path(out,'tables','01_population_animal_cell_counts.csv'))
min_cells <- as.integer(Sys.getenv('NHP_MIN_CELLS_PER_ANIMAL','20'))
min_animals <- as.integer(Sys.getenv('NHP_MIN_ANIMALS_PER_CONDITION','3'))
if (min_cells<1L || min_animals<2L) stop('Invalid eligibility thresholds')
# Require at least 3 qualifying animals in EACH group; three animals in control is the maximum.
eligibility <- do.call(rbind,lapply(populations,function(p) {
  z <- cell_count[cell_count$population==p,,drop=FALSE]
  q <- vapply(conds,function(cn) sum(z$condition==cn & z$n_cells>=min_cells),integer(1))
  data.frame(population=p,compartment=z$compartment[1],
    n_control_animals=q[1],n_delta_animals=q[2],
    min_cells_per_animal=min_cells,min_animals_per_condition=min_animals,
    eligible=all(q>=min_animals),stringsAsFactors=FALSE)
}))
write_csv(eligibility,file.path(out,'tables','02_receiver_population_eligibility.csv'))
logmsg('Populations:',nrow(eligibility),'eligible:',sum(eligibility$eligible),
       'min cells/animal:',min_cells,'min animals/group:',min_animals)
summary_rows <- list()
for (p in eligibility$population[eligibility$eligible]) {
  ix <- which(meta$population==p)
  mm <- meta[ix,,drop=FALSE]
  cc <- counts[,ix,drop=FALSE]
  # Only qualifying animals contribute to this population's DE model.
  n_per <- table(mm$sample_id)
  keep_samples <- names(n_per)[n_per>=min_cells]
  keep <- mm$sample_id %in% keep_samples
  mm <- mm[keep,,drop=FALSE]
  cc <- cc[,keep,drop=FALSE]
  animal_ids <- unique(mm$sample_id)
  sample_cond <- vapply(animal_ids,function(s) unique(mm$condition[mm$sample_id==s]),character(1))
  group <- factor(sample_cond,levels=conds)
  if (any(table(group)<min_animals)) stop('Eligibility inconsistency for ',p)
  # Sparse cell-to-animal membership, summing RAW counts (not SCT/log values).
  j <- match(mm$sample_id,animal_ids)
  membership <- Matrix::sparseMatrix(i=seq_along(j),j=j,x=1,
                                     dims=c(ncol(cc),length(animal_ids)))
  pb <- cc %*% membership
  colnames(pb) <- animal_ids
  rownames(pb) <- rownames(cc)
  y <- edgeR::DGEList(counts=pb,group=group)
  design <- stats::model.matrix(~group)
  keep_genes <- edgeR::filterByExpr(y,design=design)
  if (sum(keep_genes)<100L) {
    logmsg('SKIP',p,'too few expressed genes:',sum(keep_genes))
    next
  }
  y <- y[keep_genes,,keep.lib.sizes=FALSE]
  y <- edgeR::calcNormFactors(y)
  y <- edgeR::estimateDisp(y,design,robust=TRUE)
  fit <- edgeR::glmQLFit(y,design,robust=TRUE)
  qlf <- edgeR::glmQLFTest(fit,coef=2)
  tt <- edgeR::topTags(qlf,n=Inf,sort.by='none')$table
  tt$macaque_feature <- rownames(tt)
  tt$human_symbol <- unname(name_map[tt$macaque_feature])
  tt$population <- p
  tt$compartment <- unique(mm$compartment)
  tt$n_control_animals <- sum(group==conds[1])
  tt$n_delta_animals <- sum(group==conds[2])
  tt <- tt[,c('population','compartment','macaque_feature','human_symbol',
             'n_control_animals','n_delta_animals','logFC','logCPM','F','PValue','FDR')]
  # File names use numeric index to avoid special characters/slashes in population labels.
  idx <- match(p,populations)
  fn <- sprintf('population_%02d_edgeR_DE.csv',idx)
  write_csv(tt,file.path(out,'tables','DE_by_population',fn))
  summary_rows[[length(summary_rows)+1L]] <- data.frame(
    population=p,compartment=unique(mm$compartment),file=fn,
    n_control_animals=sum(group==conds[1]),n_delta_animals=sum(group==conds[2]),
    n_tested=nrow(tt),n_FDR_005=sum(tt$FDR<0.05,na.rm=TRUE),
    n_FDR_010=sum(tt$FDR<0.10,na.rm=TRUE),
    n_FDR_010_abs_logFC_05=sum(tt$FDR<0.10 & abs(tt$logFC)>=0.5,na.rm=TRUE),
    stringsAsFactors=FALSE)
  logmsg('DE',p,'animals:',paste(as.integer(table(group)),collapse='/'),
         'tested:',nrow(tt),'FDR<0.05:',sum(tt$FDR<0.05,na.rm=TRUE))
}
summary <- if(length(summary_rows)) do.call(rbind,summary_rows) else data.frame(
  population=character(),compartment=character(),file=character(),
  n_control_animals=integer(),n_delta_animals=integer(),n_tested=integer(),
  n_FDR_005=integer(),n_FDR_010=integer(),n_FDR_010_abs_logFC_05=integer())
write_csv(summary,file.path(out,'tables','03_receiver_pseudobulk_DE_summary.csv'))
writeLines(capture.output(sessionInfo()),file.path(out,'logs','sessionInfo.txt'))
logmsg('SUCCESS Stage 12B.2; completed receiver DE:',nrow(summary),'output:',out)
