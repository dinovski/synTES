## PCA of site depth per individual

inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_MARCH_2020/joint_calling/tables_and_variants/QC/with_hapmap/'

## depth per sample per site: all QC filtered variants
varCounts <- read.table(paste0(inPath, "joint.gdepth"), header=T, check.names=F, sep='\t')
rownames(varCounts) <- paste(varCounts$CHROM, varCounts$POS, sep=":")
varCounts[,c("CHROM", "POS", "GENE")] <- NULL

df <- data.frame(ID=colnames(varCounts))
#vars <- rownames(varCounts)
varCounts <- sapply(varCounts, as.numeric)
varCounts <- as.matrix(varCounts)

varCounts <- log2(varCounts+1)

## regularized log or vsd norm
# dds <- DESeq2::DESeqDataSetFromMatrix(countData=varCounts, colData=df, design=~ID)
# dds <- estimateSizeFactors(dds)
# rld <- rlog(dds)
# vsd <- varianceStabilizingTransformation(dds)

varCounts <- t(varCounts)

## sample info
kg_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/1kg_pops.csv" #3500 samples
pd_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/pdseq_pops.csv" ## 598 samples

kg_pops <- read.csv(kg_pops_file, header=TRUE)
pd_pops <- read.csv(pd_pops_file, header=TRUE)

all_pops <- rbind(kg_pops, pd_pops)

## sample info
mgrb_ids <- rownames(varCounts)[!rownames(varCounts) %in% all_pops[,2]]
mgrb_pops <- data.frame(POP=rep("MGRB", length(mgrb_ids)), ID=mgrb_ids)
all_pops <- rbind(pd_pops, mgrb_pops)

## PCA
resPCA <- FactoMineR::PCA(varCounts, scale.unit=T, ncp=3, graph=T)

pca.df <- as.data.frame(resPCA$ind$coord[,1:3])
pca.df$ID <- rownames(pca.df)

## add case/control status
pca.df <- merge(pca.df, all_pops, by="ID", all.x=TRUE)

ggplot(pca.df, aes(Dim.1, Dim.2)) +
    geom_point(aes(fill=factor(POP)), shape=21, size=4, alpha=0.8) +
    scale_colour_manual(values=rep("black", length(nrow(pca.df)))) +
    xlab(paste("PC1 ", round(resPCA$eig[1,2]),"% of variance", sep="")) +
    ylab(paste("PC2 ",round(resPCA$eig[2,2]),"% of variance",sep="")) +
    theme(legend.position="top", legend.title=element_blank(),
          panel.grid.minor=element_line(colour="gray"), panel.grid.major=element_blank(),
          panel.background=element_blank(), 
          axis.line=element_line(colour="white"),
          axis.text=element_text(size=10), 
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(face="bold", size=10, angle=0), 
          axis.title.y=element_text(size=10),  
          panel.border=element_rect(colour="black", fill=NA, size=1))

##------------------------
## SD from mean for each PC
outliers <- apply(pca.df[,2:4], 2, function(x) which( abs(x - mean(x)) > (6 * sd(x))) ) ## sd form mean

## mean absolute deviation: calculated similarly to standard deviation
## uses absolute values instead of squares to circumvent issue of negative differences between 
## data points and their means abs deviation around median: more robust estimator of outliers
outliers <- apply(pca.df[,2:4], 2, function(x) which( (abs(x - median(x)) / mad(x)) > 6 )) 

pca.df[outliers[[1]],"ID"] #PC1
pca.df[outliers[[2]],"ID"] #PC2
pca.df[outliers[[3]],"ID"] #PC3

