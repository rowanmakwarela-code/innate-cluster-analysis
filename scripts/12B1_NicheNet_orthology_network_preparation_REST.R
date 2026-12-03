#!/usr/bin/env Rscript
## Stage 12B.1: NicheNet prior preparation using validated Stage 12B0 REST orthologues
## Inputs: Stage 12A combined object and original annotated lymphoid/myeloid objects
## No DE or ligand-activity inference is performed.
suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
  library(nichenetr)
})
project_dir <- Sys.getenv('NHP_PROJECT_DIR', '/scratch/mskmoe003/Sc-rnaseq/projects/nhp_work')
setwd(project_dir)
indir <- 'output/NicheNet/Stage12A_postInf'
out <- 'output/NicheNet/Stage12B1_postInf'
for (p in c(out, file.path(out,'tables'),file.path(out,'objects'),file.path(out,'logs'))) dir.create(p, recursive=TRUE, showWarnings=FALSE)
write_table <- function(x, name) write.csv(x, file.path(out,'tables',name), row.names=FALSE, na='')
logmsg <- function(...) cat(format(Sys.time(),'%F %T'),..., '\n')
combined_path <- file.path(indir,'objects','12A_combined_postInf_lymphoid_myeloid_RNA.rds')
stopifnot(file.exists(combined_path))
obj <- readRDS(combined_path)
counts <- tryCatch(LayerData(obj, assay='RNA', layer='counts'),error=function(e) NULL)
if (is.null(counts)) stop('RNA counts layer not accessible')
meta <- obj[[]]
stopifnot(identical(colnames(counts),rownames(meta)))
required <- c('sample_id','condition','compartment','population','cell_type')
stopifnot(all(required %in% colnames(meta)))
stopifnot(setequal(unique(meta$condition),c('Unvaccinated_postInf','DeltaSigH_postInf')))
stopifnot(length(unique(meta$sample_id))==7L)
logmsg('Loaded',nrow(counts),'genes,',ncol(counts),'cells,',length(unique(meta$population)),'populations')

## Source feature audit: do not silently treat discarded lymphoid-only genes as mapped.
source_files <- c(
  lymphoid='output/figure4A_final/NHP_Figure4A_final_annotated.rds',
  myeloid='checkpoints/Figure6A_final_annotation/01_Figure6A_myeloid17_final_annotated.rds')
get_source_genes <- function(path) {
  stopifnot(file.exists(path))
  s <- readRDS(path)
  if (!'RNA' %in% Assays(s)) stop('Source lacks RNA assay: ',path)
  g <- rownames(s[['RNA']])
  rm(s); gc(verbose=FALSE)
  g
}
lym_genes <- get_source_genes(source_files['lymphoid'])
mye_genes <- get_source_genes(source_files['myeloid'])
all_genes <- union(lym_genes,mye_genes)
feature_audit <- data.frame(macaque_feature=all_genes,
  in_lymphoid=all_genes %in% lym_genes,
  in_myeloid=all_genes %in% mye_genes,
  in_stage12A=all_genes %in% rownames(counts))
write_table(feature_audit,'01_feature_retention_audit.csv')
logmsg('Union features:',length(all_genes),'lymphoid-only:',sum(feature_audit$in_lymphoid & !feature_audit$in_myeloid))

## Stage 12B0 validated mapping: do not re-query REST or overwrite this input.
accepted_file <- file.path(out, 'tables', '04_accepted_one_to_one_mapping.csv')
if (!file.exists(accepted_file)) stop('Validated Stage 12B0 mapping missing: ', accepted_file)
accepted <- read.csv(accepted_file, stringsAsFactors=FALSE, check.names=FALSE)
required_map <- c('input_feature', 'hsapiens_homolog_associated_gene_name',
                  'hsapiens_homolog_orthology_type')
if (!all(required_map %in% names(accepted))) {
  stop('Validated mapping missing columns: ', paste(setdiff(required_map, names(accepted)), collapse=', '))
}
accepted$macaque_feature <- trimws(as.character(accepted$input_feature))
accepted$human_symbol <- trimws(as.character(accepted$hsapiens_homolog_associated_gene_name))
if (anyNA(accepted$macaque_feature) || anyNA(accepted$human_symbol) ||
    any(!nzchar(accepted$macaque_feature)) || any(!nzchar(accepted$human_symbol))) {
  stop('Validated mapping contains missing or blank feature/symbol identifiers')
}
if (any(accepted$hsapiens_homolog_orthology_type != 'ortholog_one2one')) {
  stop('Validated mapping contains non-one-to-one orthologues')
}
if (anyDuplicated(accepted$macaque_feature) || anyDuplicated(accepted$human_symbol)) {
  stop('Validated mapping is not one-to-one at the expression-feature/symbol level')
}
logmsg('Loaded validated Stage 12B0 mapping:', nrow(accepted), 'unique feature-to-human-symbol pairs')

## Use only mapped genes actually present in the combined Stage 12A matrix.
combined_map <- accepted[accepted$macaque_feature %in% rownames(counts),
                         c('macaque_feature','human_symbol'), drop=FALSE]
if (!nrow(combined_map)) stop('No accepted features match Stage 12A RNA counts rownames')
stopifnot(!anyDuplicated(combined_map$macaque_feature),
          !anyDuplicated(combined_map$human_symbol))
feature_audit$human_symbol <- accepted$human_symbol[
  match(feature_audit$macaque_feature, accepted$macaque_feature)]
feature_audit$accepted_for_network <- feature_audit$macaque_feature %in% combined_map$macaque_feature
write_table(feature_audit, '03_feature_orthology_audit.csv')
## Write a distinct output: never overwrite the validated 12B0 mapping.
write_table(combined_map, '04b_stage12A_mapped_features.csv')
if (nrow(combined_map) < 1000L) stop('Fewer than 1000 accepted features overlap the Stage 12A matrix')
logmsg('Accepted orthologues present in combined matrix:', nrow(combined_map))

## Load validated human NicheNet reference priors

refdir <- "data/NicheNet_reference"

lt_file <- file.path(refdir, "ligand_target_matrix.rds")
lr_file <- file.path(refdir, "lr_network.rds")

if (!file.exists(lt_file) || !file.exists(lr_file)) {
  stop("NicheNet reference files are missing.")
}

lt <- readRDS(lt_file)

lr <- as.data.frame(
  readRDS(lr_file),
  stringsAsFactors = FALSE
)

stopifnot(
  is.matrix(lt) || inherits(lt, "Matrix"),
  !is.null(rownames(lt)),
  !is.null(colnames(lt)),
  all(c("from", "to") %in% colnames(lr))
)

logmsg(
  "Loaded NicheNet ligand-target matrix:",
  nrow(lt), "targets x", ncol(lt), "ligands"
)

logmsg(
  "Loaded NicheNet ligand-receptor network:",
  nrow(lr), "rows"
)

## Match validated macaque-human orthologues against the human NicheNet priors.
measured <- unique(combined_map$human_symbol)
lr <- unique(lr[, c('from', 'to'), drop=FALSE])
names(lr) <- c('ligand', 'receptor')
lr$ligand <- as.character(lr$ligand)
lr$receptor <- as.character(lr$receptor)
lr_keep <- lr[lr$ligand %in% measured & lr$receptor %in% measured, , drop=FALSE]
ligands <- intersect(colnames(lt), measured)
targets <- intersect(rownames(lt), measured)
lt_keep <- lt[targets, ligands, drop=FALSE]
coverage <- data.frame(
  component=c('Stage12A measured genes','Mapped human orthologues',
              'Human LR ligands','Measured LR ligands',
              'Human LR receptors','Measured LR receptors',
              'Human ligand-target ligands','Measured ligand-target ligands',
              'Human ligand-target targets','Measured ligand-target targets',
              'Human LR edges','Measured LR edges'),
  n=c(nrow(counts), length(measured),
      length(unique(lr$ligand)), length(intersect(unique(lr$ligand), measured)),
      length(unique(lr$receptor)), length(intersect(unique(lr$receptor), measured)),
      ncol(lt), length(ligands), nrow(lt), length(targets),
      nrow(lr), nrow(lr_keep))
)
write_table(coverage, '05_human_prior_coverage.csv')
write_table(lr_keep, '06_measured_ligand_receptor_edges.csv')
if (!nrow(lr_keep) || !length(ligands) || !length(targets)) {
  stop('Insufficient overlap with NicheNet reference priors')
}
logmsg('Measured LR edges:', nrow(lr_keep),
       '| ligand-target ligands:', length(ligands),
       '| ligand-target targets:', length(targets))

## Per-animal detection support, restricted to measured LR ligands and receptors.
## Animal is the biological replicate; cells are used only to estimate detection fractions.
active <- !is.na(meta$cell_type) &
          !grepl('doublet', as.character(meta$cell_type), ignore.case=TRUE)
meta_active <- meta[active, , drop=FALSE]
counts_active <- counts[, active, drop=FALSE]
min_cells_per_animal <- 10L
min_fraction <- 0.10
min_animals_per_condition <- 2L

lr_genes <- intersect(unique(c(lr$ligand, lr$receptor)), combined_map$human_symbol)
selected_map <- combined_map[combined_map$human_symbol %in% lr_genes, , drop=FALSE]
if (!nrow(selected_map)) stop('No measurable NicheNet ligand/receptor genes')
feature_ix <- match(selected_map$macaque_feature, rownames(counts_active))
stopifnot(!anyNA(feature_ix))
mat <- counts_active[feature_ix, , drop=FALSE]
rownames(mat) <- selected_map$human_symbol
logmsg('Computing per-animal detection for', nrow(mat), 'LR genes across', ncol(mat), 'non-doublet cells')

## Split using a data-frame key to avoid separator collisions in population labels.
key_df <- unique(meta_active[, c('population','compartment','condition','sample_id'), drop=FALSE])
key_df <- key_df[stats::complete.cases(key_df), , drop=FALSE]
records <- vector('list', nrow(key_df))
for (i in seq_len(nrow(key_df))) {
  k <- key_df[i, , drop=FALSE]
  ix <- which(meta_active$population == k$population &
              meta_active$compartment == k$compartment &
              meta_active$condition == k$condition &
              meta_active$sample_id == k$sample_id)
  if (!length(ix)) next
  records[[i]] <- data.frame(
    population=as.character(k$population), compartment=as.character(k$compartment),
    condition=as.character(k$condition), sample_id=as.character(k$sample_id),
    n_cells=length(ix), human_symbol=rownames(mat),
    detection=as.numeric(Matrix::rowMeans(mat[, ix, drop=FALSE] > 0)),
    stringsAsFactors=FALSE)
}
records <- Filter(Negate(is.null), records)
if (!length(records)) stop('No valid animal-population groups found')
detection <- do.call(rbind, records)
detection$eligible <- detection$n_cells >= min_cells_per_animal &
                      detection$detection >= min_fraction
write_table(detection, '07_per_animal_ligand_receptor_detection.csv')
agg <- aggregate(eligible ~ population+compartment+condition+human_symbol,
                 data=detection, FUN=sum)
nanimals <- aggregate(sample_id ~ population+compartment+condition,
                      data=unique(detection[, c('population','compartment','condition','sample_id')]),
                      FUN=function(z) length(unique(z)))
names(nanimals)[4] <- 'n_animals_total'
agg <- merge(agg, nanimals, by=c('population','compartment','condition'), all.x=TRUE)
agg$expressed <- agg$eligible >= min_animals_per_condition
write_table(agg, '08_population_condition_expression_support.csv')
logmsg('Per-animal LR detection rows:', nrow(detection), 'population-condition-gene rows:', nrow(agg))

## Cross-compartment candidate pairs; condition-specific, with independent sender and receiver evidence.
expressed <- agg[agg$expressed,c('population','compartment','condition','human_symbol')]
network_rows <- list(); k <- 0L
for (cond in c('Unvaccinated_postInf','DeltaSigH_postInf')) {
  for (direction in c('Myeloid_to_Lymphoid','Lymphoid_to_Myeloid')) {
    parts <- strsplit(direction,'_to_',fixed=TRUE)[[1]]
    send <- expressed[expressed$condition==cond & expressed$compartment==parts[1],c('population','human_symbol')]
    recv <- expressed[expressed$condition==cond & expressed$compartment==parts[2],c('population','human_symbol')]
    if (!nrow(send) || !nrow(recv)) next
    names(send) <- c('sender_population','ligand')
    names(recv) <- c('receiver_population','receptor')
    a <- merge(lr_keep,send,by='ligand')
    b <- merge(a,recv,by='receptor')
    if (!nrow(b)) next
    b$condition <- cond; b$direction <- direction
    k <- k+1L; network_rows[[k]] <- b[,c('condition','direction','sender_population','receiver_population','ligand','receptor')]
  }
}
if (!length(network_rows)) warning('No supported cross-compartment edges at current expression thresholds')
candidates <- if (length(network_rows)) unique(do.call(rbind,network_rows)) else data.frame(
  condition=character(),direction=character(),sender_population=character(),receiver_population=character(),ligand=character(),receptor=character())
write_table(candidates,'09_condition_specific_candidate_LR_edges.csv')
if (nrow(candidates)) {
  pair_summary <- aggregate(ligand ~ condition+direction+sender_population+receiver_population,data=candidates,FUN=length)
  names(pair_summary)[5] <- 'n_candidate_LR_edges'
  write_table(pair_summary,'10_sender_receiver_network_summary.csv')
}

saveRDS(list(mapping=combined_map,lr_network=lr_keep,ligand_target_matrix=lt_keep,
  population_expression_support=agg, candidate_edges=candidates,
  thresholds=list(min_cells_per_animal=min_cells_per_animal,min_fraction=min_fraction,
    min_animals_per_condition=min_animals_per_condition),
  provenance=list(nichenetr_version=as.character(packageVersion('nichenetr')),
    orthology_source='Ensembl REST cached Stage12B0',
    validated_mapping_file=accepted_file,
    date=as.character(Sys.Date()),species='Macaca fascicularis',reference='Homo sapiens',
    orthology_policy='Ensembl REST ortholog_one2one; unique input features and human symbols; no BioMart confidence assumed')),
  file.path(out,'objects','12B1_NicheNet_mapped_prior_and_expression_support.rds'),compress=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,'logs','sessionInfo.txt'))
logmsg('SUCCESS. Candidate LR edges:',nrow(candidates),'Saved to',out)
