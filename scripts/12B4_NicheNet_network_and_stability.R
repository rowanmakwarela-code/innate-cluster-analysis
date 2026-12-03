#!/usr/bin/env Rscript
# Stage 12B.4: CD4 receiver NicheNet ligand-target links, sender networks, stability
suppressPackageStartupMessages({library(nichenetr); library(ggplot2)})
options(stringsAsFactors=FALSE)
root <- getwd()
b3 <- file.path(root,'output/NicheNet/Stage12B3_postInf')
b2 <- file.path(root,'output/NicheNet/Stage12B2_postInf/tables/DE_by_population/population_02_edgeR_DE.csv')
ref <- file.path(root,'data/NicheNet_reference/ligand_target_matrix.rds')
out <- file.path(root,'output/NicheNet/Stage12B4_postInf')
for (d in c('tables','plots','objects')) dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
paths <- c(file.path(b3,'tables/01_CD4_receiver_ligand_activity.csv'),file.path(b3,'tables/02_CD4_myeloid_sender_LR_prioritized.csv'),file.path(b3,'tables/04_CD4_response_genes.csv'),file.path(b3,'tables/05_CD4_background_genes.csv'),b2,ref)
if (!all(file.exists(paths))) stop('Missing inputs:\n',paste(paths[!file.exists(paths)],collapse='\n'))
activity <- read.csv(paths[1],check.names=FALSE)
lr <- read.csv(paths[2],check.names=FALSE)
response <- unique(read.csv(paths[3])$human_symbol)
background <- unique(read.csv(paths[4])$human_symbol)
de <- read.csv(paths[5],check.names=FALSE)
lt <- readRDS(paths[6]); stopifnot(is.matrix(lt))
stopifnot(all(c('test_ligand','aupr_corrected','rank') %in% names(activity)),all(c('ligand','receptor','condition','sender_population') %in% names(lr)))
response <- intersect(response,intersect(background,rownames(lt)))
background <- intersect(background,rownames(lt))
stopifnot(length(background)>1000,length(response)>20)
# Always derive top candidates from the corrected run, rather than hard-coding ligand names.
activity <- activity[order(activity$rank),]
top_n <- min(20,nrow(activity))
top <- head(activity$test_ligand,top_n)
top <- intersect(top,colnames(lt))
# Ligand-target matrix weights are prior predictions, not effect sizes or causal evidence.
mat <- lt[response,top,drop=FALSE]
links <- as.data.frame(as.table(mat),stringsAsFactors=FALSE)
names(links) <- c('target','ligand','prior_weight')
links <- links[is.finite(links$prior_weight) & links$prior_weight>0,]
links <- links[order(links$ligand,-links$prior_weight),]
# Limit to strongest 10 response targets per ligand for interpretable networks.
links <- do.call(rbind,lapply(split(links,links$ligand),function(x) head(x,10)))
rownames(links) <- NULL
if (!nrow(links)) stop('No positive ligand-target weights for selected ligands')
# Annotate receiver DE direction; confirm contrast before interpreting logFC.
de$human_symbol <- trimws(as.character(de$human_symbol))
de <- de[!is.na(de$human_symbol) & nzchar(de$human_symbol),]
de <- de[order(de$FDR,de$PValue),]
de <- de[!duplicated(de$human_symbol),c('human_symbol','logFC','FDR')]
links <- merge(links,de,by.x='target',by.y='human_symbol',all.x=TRUE,sort=FALSE)
links <- merge(links,activity[,c('test_ligand','rank','aupr_corrected')],by.x='ligand',by.y='test_ligand',all.x=TRUE,sort=FALSE)
links <- links[order(links$rank,-links$prior_weight),]
write.csv(links,file.path(out,'tables/01_top20_ligand_response_target_links.csv'),row.names=FALSE)
# Preserve all supported LR links for top-ranked ligands and both conditions.
lr_top <- lr[lr$ligand %in% top,]
write.csv(lr_top,file.path(out,'tables/02_top20_sender_receptor_links.csv'),row.names=FALSE)
# A triplet joins supported LR edges to predicted target links; NOT a validated signalling pathway.
triplets <- merge(lr_top,links[,c('ligand','target','prior_weight','logFC','FDR')],by='ligand',all=FALSE)
write.csv(triplets,file.path(out,'tables/03_sender_ligand_receptor_target_triplets.csv'),row.names=FALSE)
# Summary is not a differential communication test.
summary <- aggregate(ligand ~ condition+sender_population,lr_top,function(x) length(unique(x)))
names(summary)[3] <- 'n_top20_supported_ligands'
summary <- summary[order(summary$condition,-summary$n_top20_supported_ligands),]
write.csv(summary,file.path(out,'tables/04_top20_sender_condition_summary.csv'),row.names=FALSE)
# Top-ligand prior target heatmap, scaled per ligand to aid visualization.
plot_links <- links
plot_links$ligand <- factor(plot_links$ligand,levels=rev(top))
plot_links$target <- factor(plot_links$target,levels=unique(plot_links$target[order(-plot_links$prior_weight)]))
p <- ggplot(plot_links,aes(target,ligand,fill=prior_weight))+geom_tile(color='white',linewidth=.15)+scale_fill_gradient(low='#f0f5fa',high='#184f82')+labs(x='Differentially expressed receiver target',y='Candidate ligand',fill='Prior weight',title='NicheNet ligand–target predictions: CD4+ T cells-1',subtitle='Top 20 ligands; up to 10 highest-weight significant targets per ligand')+theme_minimal(base_size=10)+theme(axis.text.x=element_text(angle=60,hjust=1),panel.grid=element_blank())
ggsave(file.path(out,'plots/01_ligand_target_heatmap.pdf'),p,width=16,height=7,limitsize=FALSE)
ggsave(file.path(out,'plots/01_ligand_target_heatmap.png'),p,width=16,height=7,dpi=250,limitsize=FALSE)
# Stability: repeated 80% subsamples of receiver response genes, fixed background and candidate set.
# Rankings reflect response-gene sensitivity, not biological replicate uncertainty.
set.seed(1204)
B <- as.integer(Sys.getenv('NICHE_BOOTSTRAPS','30'))
if (B<2) stop('NICHE_BOOTSTRAPS must be >= 2')
all_ligands <- intersect(activity$test_ligand,colnames(lt))
boot <- vector('list',B)
for (i in seq_len(B)) {
  genes <- sample(response,max(10,floor(.8*length(response))),replace=FALSE)
  a <- as.data.frame(nichenetr::predict_ligand_activities(geneset=genes,background_expressed_genes=background,ligand_target_matrix=lt,potential_ligands=all_ligands))
  a <- a[order(-a$aupr_corrected),]
  a$subsample <- i
  a$subsample_rank <- seq_len(nrow(a))
  boot[[i]] <- a[,c('test_ligand','subsample','subsample_rank','aupr_corrected')]
  if (i %% 5 == 0) cat('Completed response subsample',i,'of',B,'\n')
}
boot <- do.call(rbind,boot)
write.csv(boot,file.path(out,'tables/05_response_subsample_ligand_rankings.csv'),row.names=FALSE)
stability <- aggregate(subsample_rank ~ test_ligand,boot,function(x) c(median=median(x),q25=unname(quantile(x,.25)),q75=unname(quantile(x,.75)),top10=mean(x<=10)))
stability <- data.frame(ligand=stability$test_ligand,median_rank=stability$subsample_rank[,'median'],q25_rank=stability$subsample_rank[,'q25'],q75_rank=stability$subsample_rank[,'q75'],fraction_top10=stability$subsample_rank[,'top10'])
stability <- merge(stability,activity[,c('test_ligand','rank','aupr_corrected')],by.x='ligand',by.y='test_ligand')
stability <- stability[order(stability$rank),]
write.csv(stability,file.path(out,'tables/06_ligand_rank_stability_summary.csv'),row.names=FALSE)
ps <- ggplot(head(stability,20),aes(x=reorder(ligand,-rank),y=median_rank,ymin=q25_rank,ymax=q75_rank))+geom_pointrange()+coord_flip()+labs(x='Ligand (original top 20)',y='Rank across 80% response-gene subsamples',title='Sensitivity of ligand rankings to response-gene selection')+theme_minimal(base_size=11)
ggsave(file.path(out,'plots/02_ligand_rank_stability.pdf'),ps,width=8,height=7)
qc <- data.frame(metric=c('background_genes','response_genes','candidate_ligands','top_ligands','ligand_target_links','top_LR_edges','triplet_rows','response_subsamples','contrast_direction_verified'),value=c(length(background),length(response),length(all_ligands),length(top),nrow(links),nrow(lr_top),nrow(triplets),B,'NO - verify Stage 12B.2 model'))
write.csv(qc,file.path(out,'tables/00_Stage12B4_QC.csv'),row.names=FALSE)
saveRDS(list(qc=qc,links=links,lr_top=lr_top,triplets=triplets,stability=stability),file.path(out,'objects/12B4_network_and_stability.rds'))
cat('SUCCESS Stage 12B.4; output:',out,'\n')
