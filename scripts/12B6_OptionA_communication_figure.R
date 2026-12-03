#!/usr/bin/env Rscript
# Option A: four-panel, expression-supported myeloid -> CD4+ T cells-1 figure
# Input: Stage12B3 prioritized LR table (no animal-level differential signalling test).
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(circlize)
  library(grid); library(png)
})
options(stringsAsFactors=FALSE)
root <- Sys.getenv('NHP_PROJECT_DIR', unset=getwd())
infile <- file.path(root,'output/NicheNet/Stage12B3_postInf/tables/02_CD4_myeloid_sender_LR_prioritized.csv')
out <- file.path(root,'output/NicheNet/Stage12B6_OptionA_postInf')
dir.create(file.path(out,'plots'),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,'tables'),recursive=TRUE,showWarnings=FALSE)
stopifnot(file.exists(infile))
x <- read.csv(infile,check.names=FALSE)
req <- c('ligand','condition','sender_population','receiver_population','receptor','rank','aupr_corrected')
stopifnot(all(req %in% names(x)))
conds <- c('DeltaSigH_postInf','Unvaccinated_postInf')
receiver <- 'Lymphoid | CD4+ T cells-1'
x <- x[x$condition %in% conds & x$receiver_population==receiver & grepl('^Myeloid \\|',x$sender_population),,drop=FALSE]
x <- unique(x[,req])
if(!nrow(x)) stop('No myeloid-to-CD4 interactions in prioritized table')
# Focused networks: top four prioritized ligands; same selection in both conditions.
focus <- c('TNFSF10','IL15','TGFB1','TNF')
f <- x[x$ligand %in% focus,,drop=FALSE]
if(!nrow(f)) stop('No prioritized ligands found')
# Critical: unique ligand/receptor pairs, not one ribbon per sender population.
lr <- unique(f[,c('condition','ligand','receptor')])
write.csv(lr,file.path(out,'tables','01_focus_unique_LR_by_condition.csv'),row.names=FALSE)
counts <- f %>% distinct(condition,sender_population,ligand,receptor) %>%
  count(condition,sender_population,name='supported_LR_pairs')
write.csv(counts,file.path(out,'tables','02_sender_supported_LR_counts.csv'),row.names=FALSE)
write.csv(f,file.path(out,'tables','03_focus_sender_LR_edges.csv'),row.names=FALSE)

# Shared gene sector colours, identical in panels A and B.
lig_cols <- c(TNFSF10='#D55E00',IL15='#0072B2',TGFB1='#009E73',TNF='#CC79A7')
all_receptors <- sort(unique(lr$receptor))
rec_cols <- setNames(rep('#B5B5B5',length(all_receptors)),all_receptors)
sector_cols <- c(lig_cols,rec_cols[setdiff(names(rec_cols),names(lig_cols))])

# Chord diagram: ligand-to-receptor associations; NOT differential communication.
plot_lr_chord <- function(condition,file) {
  d <- lr[lr$condition==condition,,drop=FALSE]
  png(file,width=2100,height=1800,res=250,bg='white')
  par(mar=c(1,1,3,1))
  if(nrow(d)) {
    links <- data.frame(from=d$ligand,to=d$receptor,value=1)
    circos.clear()
    circos.par(start.degree=90,gap.degree=5,cell.padding=c(0,0,0,0),
               points.overflow.warning=FALSE)
    chordDiagram(links,grid.col=sector_cols,order=c(intersect(focus,unique(links$from)),sort(setdiff(unique(links$to),focus))),
                 col=adjustcolor(lig_cols[links$from],alpha.f=.65),
                 transparency=.2,annotationTrack='grid',preAllocateTracks=1,
                 link.sort=TRUE,link.decreasing=FALSE)
    circos.trackPlotRegion(track.index=1,panel.fun=function(x,y) {
      si <- get.cell.meta.data('sector.index')
      circos.text(get.cell.meta.data('xcenter'),get.cell.meta.data('ylim')[1]+.1,
                  si,facing='clockwise',niceFacing=TRUE,adj=c(0,.5),cex=.55)
    },bg.border=NA)
    circos.clear()
  } else plot.new()
  title(main=condition,cex.main=1.2)
  dev.off()
}

plot_lr_chord(conds[1],file.path(out,'plots','A_DeltaSigH_LR_chord.png'))
plot_lr_chord(conds[2],file.path(out,'plots','B_Unvaccinated_LR_chord.png'))

# C: sender support matrix. Zero = no edge supported in the PRIORITIZED set.
all_senders <- sort(unique(f$sender_population))
mat <- expand.grid(sender_population=all_senders,condition=conds,stringsAsFactors=FALSE) %>%
  left_join(counts,by=c('sender_population','condition')) %>%
  mutate(supported_LR_pairs=ifelse(is.na(supported_LR_pairs),0L,supported_LR_pairs),
         sender_label=sub('^Myeloid \\| ','',sender_population),
         sender_label=factor(sender_label,levels=rev(sub('^Myeloid \\| ','',all_senders))),
         condition=factor(condition,levels=conds))
pC <- ggplot(mat,aes(condition,sender_label,fill=supported_LR_pairs))+
  geom_tile(color='white',linewidth=.65)+
  geom_text(aes(label=supported_LR_pairs),size=3)+
  scale_fill_gradient(low='#F5F5F5',high='#2C7FB8',name='Supported\nLR pairs')+
  labs(title='C  Myeloid sender support',subtitle='Unique prioritized ligand–receptor pairs',x=NULL,y=NULL)+
  theme_minimal(base_size=11)+theme(panel.grid=element_blank(),axis.text.x=element_text(angle=20,hjust=1),
                                   plot.title=element_text(face='bold'))
ggsave(file.path(out,'plots','C_sender_support_matrix.png'),pC,width=9,height=7,dpi=250)
ggsave(file.path(out,'plots','C_sender_support_matrix.pdf'),pC,width=9,height=7)

# D: chord from myeloid sender populations to single CD4 receiver.
# Ribbon width = count of unique prioritized ligand-receptor pairs; descriptive only.
plot_sender_chord <- function(file) {
  z <- counts %>% filter(condition==conds[1],supported_LR_pairs>0)
  png(file,width=2100,height=1800,res=250,bg='white')
  par(mar=c(1,1,3,1))
  if(nrow(z)) {
    z$from <- sub('^Myeloid \\| ','',z$sender_population)
    z$to <- 'CD4+ T cells-1'
    links <- z[,c('from','to','supported_LR_pairs')]
    col_s <- setNames(grDevices::hcl.colors(length(unique(z$from)),'Dark 3'),sort(unique(z$from)))
    circos.clear()
    circos.par(start.degree=90,gap.degree=6,cell.padding=c(0,0,0,0),points.overflow.warning=FALSE)
    chordDiagram(links,grid.col=c(col_s,'CD4+ T cells-1'='#E69F00'),
                 col=adjustcolor(col_s[links$from],alpha.f=.65),
                 annotationTrack='grid',preAllocateTracks=1)
    circos.trackPlotRegion(track.index=1,panel.fun=function(x,y) {
      si <- get.cell.meta.data('sector.index')
      circos.text(get.cell.meta.data('xcenter'),get.cell.meta.data('ylim')[1]+.1,
                  si,facing='clockwise',niceFacing=TRUE,adj=c(0,.5),cex=.43)
    },bg.border=NA)
    circos.clear()
  } else plot.new()
  title(main='DeltaSigH: myeloid sender → CD4 receiver',cex.main=1.05)
  dev.off()
}
plot_sender_chord(file.path(out,'plots','D_sender_to_CD4_chord.png'))

# Assemble 2x2 figure with vector text and rasterized high-resolution chord panels.
files <- file.path(out,'plots',c('A_DeltaSigH_LR_chord.png','B_Unvaccinated_LR_chord.png',
                                'C_sender_support_matrix.png','D_sender_to_CD4_chord.png'))
make_figure <- function(device=c('pdf','png')) {
  device <- match.arg(device)
  path <- file.path(out,'plots',paste0('00_OptionA_four_panel_communication.',device))
  if(device=='pdf') pdf(path,width=16,height=13,useDingbats=FALSE)
  else png(path,width=4800,height=3900,res=300,bg='white')
  grid.newpage()
  pushViewport(viewport(layout=grid.layout(2,2,widths=unit(c(.5,.5),'null'),heights=unit(c(.5,.5),'null'))))
  for(i in seq_along(files)) {
    pushViewport(viewport(layout.pos.row=ceiling(i/2),layout.pos.col=(i-1)%%2+1))
    grid.raster(png::readPNG(files[i]),width=unit(.97,'npc'),height=unit(.97,'npc'),interpolate=TRUE)
    grid.text(LETTERS[i],x=unit(.02,'npc'),y=unit(.97,'npc'),just=c('left','top'),
              gp=gpar(fontface='bold',fontsize=17))
    popViewport()
  }
  popViewport()
  dev.off()
}
make_figure('pdf'); make_figure('png')
write.csv(data.frame(metric=c('prioritized_LR_rows','unique_LR_pairs','myeloid_senders','conditions'),
                     value=c(nrow(f),nrow(lr),length(all_senders),length(unique(f$condition)))),
          file.path(out,'tables','00_figure_QC.csv'),row.names=FALSE)
message('Option A figure complete: ',file.path(out,'plots','00_OptionA_four_panel_communication.pdf'))
message('CAUTION: edges denote condition-specific expression support, not significant differential communication.')
