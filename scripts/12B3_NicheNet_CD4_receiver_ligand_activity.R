#!/usr/bin/env Rscript
# Stage 12B.3: CD4+ T cells-1 receiver; myeloid-to-lymphoid NicheNet
# Uses validated Stage 12B.1 human priors, expression support, Stage 12B.2 pseudobulk DE.
suppressPackageStartupMessages({library(nichenetr)})
options(stringsAsFactors = FALSE)
root <- getwd()
ref <- file.path(root, 'data/NicheNet_reference')
b1 <- file.path(root, 'output/NicheNet/Stage12B1_postInf/tables')
b2 <- file.path(root, 'output/NicheNet/Stage12B2_postInf')
out <- file.path(root, 'output/NicheNet/Stage12B3_postInf')
dir.create(file.path(out,'tables'), recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,'objects'),recursive=TRUE,showWarnings=FALSE)
stopifnot(file.exists(file.path(ref,'ligand_target_matrix.rds')),
          file.exists(file.path(b1,'08_population_condition_expression_support.csv')),
          file.exists(file.path(b1,'09_condition_specific_candidate_LR_edges.csv')),
          file.exists(file.path(b2, 'tables/DE_by_population/population_02_edgeR_DE.csv')))
receiver <- 'Lymphoid | CD4+ T cells-1'
conditions <- c('DeltaSigH_postInf','Unvaccinated_postInf')
lt <- readRDS(file.path(ref,'ligand_target_matrix.rds'))
stopifnot(is.matrix(lt), !is.null(rownames(lt)), !is.null(colnames(lt)))
de <- read.csv(file.path(b2,'tables/DE_by_population/population_02_edgeR_DE.csv'), check.names=FALSE)
support <- read.csv(file.path(b1,'08_population_condition_expression_support.csv'), check.names=FALSE)
edges <- read.csv(file.path(b1,'09_condition_specific_candidate_LR_edges.csv'), check.names=FALSE)
stopifnot(all(de$population == receiver),
          all(c('human_symbol','FDR','logFC','n_control_animals','n_delta_animals') %in% names(de)),
          all(de$n_control_animals==3),all(de$n_delta_animals==4),
          all(c('population','condition','human_symbol','expressed') %in% names(support)),
          all(c('condition','direction','sender_population','receiver_population','ligand','receptor') %in% names(edges)))
# IMPORTANT: Positive logFC is assumed DeltaSigH minus Unvaccinated.
# Verify this in Stage 12B.2 design/contrast code before biological interpretation.
cat('WARNING: verify positive logFC = DeltaSigH_postInf minus Unvaccinated_postInf in Stage 12B.2 code.\n')
stopifnot(all(conditions %in% unique(support$condition)))
# ============================================================
# Receiver background and response genes
#
# Background:
#   Genes retained for receiver pseudobulk DE testing,
#   mapped to human symbols, and represented in NicheNet.
#
# Response:
#   FDR-significant receiver DE genes within that background.
#
# IMPORTANT:
#   Do not use the Stage 12B.1 ligand-receptor expression
#   support table to restrict the downstream target universe.
# ============================================================

de$human_symbol <- trimws(as.character(de$human_symbol))

de$human_symbol[
  is.na(de$human_symbol) |
    de$human_symbol == "" |
    de$human_symbol == "NA"
] <- NA_character_

# All successfully mapped genes tested in the receiver DE model
tested_symbols <- unique(
  de$human_symbol[
    !is.na(de$human_symbol) &
      !is.na(de$PValue)
  ]
)

# Background genes represented in the ligand-target matrix
background <- intersect(
  tested_symbols,
  rownames(lt)
)

# Significant receiver genes
significant_symbols <- unique(
  de$human_symbol[
    !is.na(de$FDR) &
      de$FDR < 0.05 &
      !is.na(de$human_symbol)
  ]
)

# Response genes represented in the NicheNet background
response <- intersect(
  significant_symbols,
  background
)

# Receiver receptor expression remains based on Stage 12B.1
receiver_support <- support[
  support$population == receiver &
    support$condition %in% conditions &
    support$expressed %in% TRUE,
]

receiver_expr <- unique(
  receiver_support$human_symbol
)

receiver_expr <- receiver_expr[
  !is.na(receiver_expr) &
    nzchar(receiver_expr)
]

# Diagnostics
cat("\n========== RECEIVER GENE COVERAGE ==========\n")

cat("DE-tested genes:", nrow(de), "\n")

cat(
  "Mapped DE-tested human symbols:",
  length(tested_symbols), "\n"
)

cat(
  "NicheNet background genes:",
  length(background), "\n"
)

cat(
  "FDR-significant human symbols:",
  length(significant_symbols), "\n"
)

cat(
  "NicheNet response genes:",
  length(response), "\n"
)

cat(
  "Receiver LR-expression genes:",
  length(receiver_expr), "\n"
)

cat("============================================\n\n")

if (length(response) < 10) {
  stop(
    "Too few mapped response genes: ",
    length(response)
  )
}

if (length(background) < 100) {
  stop(
    "Unexpectedly small NicheNet background: ",
    length(background)
  )
}

if (length(response) >= length(background)) {
  stop("Response must be a proper subset of background")
}
# Condition-specific candidate edges have already passed Stage 12B.1 animal-level expression support.
myeloid <- edges[edges$receiver_population==receiver & edges$direction=='Myeloid_to_Lymphoid' &
                 edges$condition %in% conditions & grepl('^Myeloid \\|',edges$sender_population),]
myeloid <- unique(myeloid[,c('condition','sender_population','receiver_population','ligand','receptor')])
myeloid <- myeloid[myeloid$ligand %in% colnames(lt) & myeloid$receptor %in% receiver_expr,]
ligands <- intersect(unique(myeloid$ligand),colnames(lt))
if(length(ligands)<5) stop('Too few candidate ligands: ',length(ligands))
cat('Receiver:',receiver,'\nBackground:',length(background),'Response:',length(response),
    'Candidate ligands:',length(ligands),'Supported LR edges:',nrow(myeloid),'\n')
# Predict ligand activities using official nichenetr function and precomputed ligand-target matrix.
activity <- nichenetr::predict_ligand_activities(
  geneset=response,
  background_expressed_genes=background,
  ligand_target_matrix=lt,
  potential_ligands=ligands
)
activity <- as.data.frame(activity)
if(!'test_ligand' %in% names(activity)) stop('Unexpected NicheNet activity columns: ',paste(names(activity),collapse=', '))
if(!'aupr_corrected' %in% names(activity)) stop('Missing aupr_corrected in NicheNet output')
activity <- activity[order(-activity$aupr_corrected),]
activity$rank <- seq_len(nrow(activity))
write.csv(activity,file.path(out,'tables','01_CD4_receiver_ligand_activity.csv'),row.names=FALSE)
# Report condition-specific sender support; ligand activities are from a single between-condition response set.
key <- merge(myeloid,activity[,c('test_ligand','aupr_corrected','rank')],by.x='ligand',by.y='test_ligand',all.x=FALSE)
key <- key[order(key$rank,key$condition,key$sender_population,key$receptor),]
write.csv(key,file.path(out,'tables','02_CD4_myeloid_sender_LR_prioritized.csv'),row.names=FALSE)
# Summarize ligand support per sender and condition without inflating number of unique ligands.
senders <- aggregate(ligand ~ condition+sender_population,key,function(x) length(unique(x)))
names(senders)[3] <- 'n_distinct_ranked_ligands'
senders <- senders[order(senders$condition,-senders$n_distinct_ranked_ligands),]
write.csv(senders,file.path(out,'tables','03_CD4_myeloid_sender_summary.csv'),row.names=FALSE)
# Explicit QC including direction caveat.
qc <- data.frame(metric=c('receiver','n_control_animals','n_delta_animals','DE_tested',
  'DE_FDR_005','DE_FDR_005_with_human_symbol','response_in_measured_LT_background',
  'measured_LT_background','candidate_ligands','candidate_LR_edges',
  'contrast_direction_verified_from_model_code'),
  value=c(receiver,3,4,nrow(de),sum(de$FDR<0.05,na.rm=TRUE),
    length(unique(na.omit(de$human_symbol[de$FDR<0.05 & !is.na(de$FDR)]))),
    length(response),length(background),length(ligands),nrow(myeloid),'NO - CHECK Stage 12B.2 script'))
write.csv(qc,file.path(out,'tables','00_CD4_receiver_NicheNet_QC.csv'),row.names=FALSE)
write.csv(data.frame(human_symbol=response),file.path(out,'tables','04_CD4_response_genes.csv'),row.names=FALSE)
write.csv(data.frame(human_symbol=background),file.path(out,'tables','05_CD4_background_genes.csv'),row.names=FALSE)
saveRDS(list(receiver=receiver,conditions=conditions,activity=activity,sender_LR=key,
  response=response,background=background,ligands=ligands,qc=qc),
  file.path(out,'objects','12B3_CD4_myeloid_to_lymphoid_NicheNet.rds'))
cat('SUCCESS Stage 12B.3. Output:',out,'\n')
