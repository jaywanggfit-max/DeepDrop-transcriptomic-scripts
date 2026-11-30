# Figure 6d: cross-strain orthogroup PCA.
# Input gene counts are summed within the supplied 634-orthogroup feature set.
# TMM normalization; log2 CPM with prior.count=1; centered, unscaled PCA.
required <- c('edgeR','ggplot2','svglite','ragg')
missing <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop('Install required packages: ',paste(missing,collapse=', '))
suppressPackageStartupMessages(library(ggplot2))
figure_directory <- function() {
  for (frame in rev(sys.frames())) {
    if (!is.null(frame$ofile)) return(dirname(normalizePath(frame$ofile)))
  }
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(arg)) return(dirname(normalizePath(sub("^--file=", "", arg[1]))))
  getwd()
}
root <- figure_directory()
input <- file.path(root,'data'); output <- file.path(root,'output')
dir.create(output,showWarnings=FALSE)
si <- read.csv(file.path(input,'sample_metadata.csv'),stringsAsFactors=FALSE,check.names=FALSE)
og <- read.csv(file.path(input,'orthogroup_gene_members.csv'),stringsAsFactors=FALSE,check.names=FALSE)
ref <- read.csv(file.path(input,'reference_pca_scores.csv'),stringsAsFactors=FALSE,check.names=FALSE)
strains <- c('Halomonas','Psychrobacter','Aequorivita','Sphingopyxis')
stopifnot(!anyNA(og$orthogroup), !anyDuplicated(og$orthogroup),
          !anyNA(si$sample), !anyDuplicated(si$sample), !anyDuplicated(ref$sample),
          setequal(si$sample, ref$sample), setequal(si$strain, strains),
          all(paste0(strains, '_genes') %in% names(og)))
matrices <- list(); excluded <- list()
for(st in strains) {
  raw <- read.delim(file.path(input,paste0(st,'_gene_counts.tsv')),check.names=FALSE,quote='',comment.char='')
  samples <- si$sample[si$strain==st]
  stopifnot(!anyDuplicated(raw$Gene),all(samples %in% names(raw)))
  members <- strsplit(og[[paste0(st,'_genes')]],';\\s*')
  # Genes absent from the supplied measured-count table contribute no count.
  # They are explicitly listed in output/excluded_gene_members.csv.
  for(i in seq_along(members)) {
    absent <- setdiff(members[[i]],raw$Gene)
    if(length(absent)) excluded[[length(excluded)+1L]] <- data.frame(strain=st,orthogroup=og$orthogroup[i],gene=absent,reason='Not present in supplied gene-count table')
  }
  count <- t(vapply(members,function(gs) colSums(as.matrix(raw[match(intersect(gs,raw$Gene),raw$Gene),samples,drop=FALSE])),numeric(length(samples))))
  rownames(count) <- og$orthogroup; colnames(count) <- samples
  matrices[[st]] <- count
}
counts <- do.call(cbind,matrices); counts <- round(counts[,si$sample,drop=FALSE])
stopifnot(all(is.finite(counts)),all(counts>=0),all(colSums(counts)>0))
y <- edgeR::calcNormFactors(edgeR::DGEList(counts),method='TMM')
logcpm <- edgeR::cpm(y,log=TRUE,prior.count=1)
pca <- prcomp(t(logcpm),center=TRUE,scale.=FALSE)
percent <- 100*pca$sdev^2/sum(pca$sdev^2)
scores <- data.frame(sample=rownames(pca$x),PC1=pca$x[,1],PC2=pca$x[,2])
scores <- merge(si,scores,by='sample',sort=FALSE); scores <- scores[match(si$sample,scores$sample),]
# PCA axis signs are arbitrary. Fix signs to the supplied reference orientation.
comparison <- ref[match(scores$sample,ref$sample),]
orientation <- vapply(1:2,function(i) sign(cor(scores[[paste0('PC',i)]],comparison[[paste0('PC',i)]])),numeric(1))
stopifnot(all(is.finite(orientation)),all(orientation!=0))
for(i in 1:2) scores[[paste0('PC',i)]] <- orientation[i]*scores[[paste0('PC',i)]]
concordance <- data.frame(component=paste0('PC',1:2),variance_percent=percent[1:2],sign_multiplier=orientation,
  correlation=vapply(1:2,function(i)cor(scores[[paste0('PC',i)]],comparison[[paste0('PC',i)]]),numeric(1)),
  max_absolute_score_difference=vapply(1:2,function(i)max(abs(scores[[paste0('PC',i)]]-comparison[[paste0('PC',i)]])),numeric(1)))
stopifnot(all(concordance$max_absolute_score_difference<1e-8))
write.csv(concordance,file.path(output,'pca_reference_concordance.csv'),row.names=FALSE)
write.csv(data.frame(component=seq_along(percent),variance_percent=percent),file.path(output,'pca_variance_explained.csv'),row.names=FALSE)
write.csv(scores,file.path(output,'pca_scores.csv'),row.names=FALSE)
write.csv(data.frame(orthogroup=rownames(pca$rotation),PC1=orientation[1]*pca$rotation[,1],PC2=orientation[2]*pca$rotation[,2]),file.path(output,'pca_loadings.csv'),row.names=FALSE)
write.table(data.frame(orthogroup=rownames(counts),counts,check.names=FALSE),file.path(output,'orthogroup_counts.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
ex <- if(length(excluded)) do.call(rbind,excluded) else data.frame(strain=character(),orthogroup=character(),gene=character(),reason=character())
write.csv(ex,file.path(output,'excluded_gene_members.csv'),row.names=FALSE)
write.csv(data.frame(sample=colnames(counts),library_size=y$samples$lib.size,TMM_factor=y$samples$norm.factors),file.path(output,'normalization_factors.csv'),row.names=FALSE)

centroid <- aggregate(cbind(PC1,PC2)~strain+condition,scores,mean)
from <- centroid[centroid$condition=='55B',]; to <- centroid[centroid$condition=='55D',]
arrow <- merge(from,to,by='strain',suffixes=c('_from','_to'))
arrow$delta_PC1 <- arrow$PC1_to-arrow$PC1_from; arrow$delta_PC2 <- arrow$PC2_to-arrow$PC2_from
write.csv(arrow,file.path(output,'condition_centroid_shifts.csv'),row.names=FALSE)
# Confidence ellipses require at least four samples; all 61 points are retained.
ngroup <- table(interaction(scores$strain,scores$condition))
ellipse_data <- scores[ngroup[as.character(interaction(scores$strain,scores$condition))]>=4,]
condition_labels <- c('55B'='Bulk 55 MPa','55D'='DeepDrop 55 MPa','0B'='Bulk 0.1 MPa','0D'='Droplet 0.1 MPa')
scores$condition <- factor(scores$condition,levels=c('55B','55D','0B','0D'))
ellipse_data$condition <- factor(ellipse_data$condition,levels=levels(scores$condition))
p <- ggplot(scores,aes(PC1,PC2,colour=condition,shape=strain))+
 geom_hline(yintercept=0,colour='grey75',linetype=2,linewidth=.25)+geom_vline(xintercept=0,colour='grey75',linetype=2,linewidth=.25)+
 stat_ellipse(data=ellipse_data,aes(group=interaction(strain,condition)),level=.95,linewidth=.3,alpha=.65)+
 geom_point(size=2,stroke=.45)+
 geom_segment(data=arrow,aes(x=PC1_from,y=PC2_from,xend=PC1_to,yend=PC2_to),inherit.aes=FALSE,colour='#CE7540',linewidth=.6,arrow=grid::arrow(length=grid::unit(2,'mm')))+
 scale_colour_manual(values=c('55B'='#E5AB66','55D'='#CA6267','0B'='#65AC99','0D'='#83BCD5'),labels=condition_labels)+
 scale_shape_manual(values=c(Halomonas=16,Psychrobacter=15,Aequorivita=8,Sphingopyxis=17),breaks=strains)+
 coord_cartesian(xlim=c(-30,40),ylim=c(-30,30))+
 labs(x=sprintf('PC1 (%.1f%%)',percent[1]),y=sprintf('PC2 (%.1f%%)',percent[2]),colour=NULL,shape=NULL)+
 theme_classic(base_size=8,base_family='Arial')+theme(panel.border=element_rect(fill=NA,linewidth=.35),axis.line=element_blank(),axis.title=element_text(face='bold'),legend.position='bottom',legend.box='vertical',legend.text=element_text(size=7),legend.key.width=grid::unit(4,'mm'),plot.margin=margin(3,3,3,3,'mm'))+
 guides(shape=guide_legend(nrow=2,order=1,override.aes=list(size=2)),colour=guide_legend(nrow=2,order=2,override.aes=list(size=2)))
for(ext in c('pdf','svg','png','tiff')) {
  dev <- switch(ext,pdf=cairo_pdf,svg=svglite::svglite,png=ragg::agg_png,tiff=function(filename,width,height,bg) ragg::agg_tiff(filename,width=width,height=height,units='in',res=600,background=bg,compression='lzw'))
  ggsave(file.path(output,paste0('Figure_6d.',ext)),p,width=105,height=120,units='mm',device=dev,dpi=600,bg='white')
}
capture.output(sessionInfo(),file=file.path(output,'sessionInfo.txt'))
print(concordance); cat('Figure 6d complete.\n')
