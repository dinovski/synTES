library(GenomicRanges)
library(ggplot2)
library(ggthemes)
library(ggpubr)

# compare gene constraint score: 
#genes with clinvar variant versus those without
#gene with common v. w/o (missense depletion)

## hypothesis: edgotyping genes without QVs have highly constrained CCRs
## due to extreme purifying selection

## TODO:
# add constraint score to all clinvar pathogenic and all gnomad MAF >5% 
# to compare constraint in QV versus all at variant level

inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/VIDAL_COLLABORATION/variants_for_functional_validation/control/'

all_genes <- read.table(paste0(inPath, "edgotyping_genes.txt"), stringsAsFactors=FALSE)

## https://github.com/quinlan-lab/ccrhtml
## constrained coding regions: >=90%
## 0 represents ExAC variants and is total non-constraint. 
## 100 represents complete constraint=highest constrained region in the model
## https://s3.us-east-2.amazonaws.com/ccrs/ccr.html
ccrs_bed <- read.table(paste0(inPath, "ccrs.autosomes.90orhigher.v2.20180420.bed"), 
                       comment.char="", skip=0, sep='\t', header=TRUE)
colnames(ccrs_bed)[colnames(ccrs_bed)=="X.chrom"]<-"chrom"

ccrs_bed <- with(ccrs_bed, GRanges(chrom, IRanges(start+1, end), 
                              score=ccr_pct, gene=gene))

## missense control variants: clinvar pathogenic missenes
#dat <- read.table(paste0(inPath, "clinvar_pathogenic_controls.txt"), header=TRUE, sep='\t', stringsAsFactors = F, strip.white = T, na.strings=c("","NA"))

dat <- dat[dat$SNPEFF_ANN=="missense_variant",]
dat <- dat[dat$CLNSIG=="Pathogenic",]
dat<-dat[,c("CHROM", "POS", "GENE")]
colnames(dat) <- c("chrom", "end", "gene")

## qualifying control variants per gene
vars_genes <- data.frame(table(dat$gene))

## qualifying control variants in constraint regions
var_bed <- with(dat, GRanges(chrom, IRanges(end-1, end), gene=gene))
intersect(var_bed, ccrs_bed)
var_ccrs_bed <- subsetByOverlaps(var_bed, ccrs_bed)

vars_genes_ccrs <- data.frame(table(var_ccrs_bed$gene))

#var_cols=c("CHROM", "POS",  "REF", "ALT")
#dat$VAR <- apply(dat[var_cols], 1, function(x) paste(x, collapse = ":"))
#dat$VAR <- gsub(" ", "", dat$VAR)

length(all_genes[,1])
## genes with a qualifying missense variant
length(!vars_genes$Var1 %in% all_genes[,1])
#31/150
## genes with a qualifying missense variant in constraint regions
length(!vars_genes_ccrs$Var1 %in% all_genes[,1])
#8/150

## plot freq per gene
df <- vars_genes
df <- vars_genes_ccrs

df$Freq <- df$Freq/sum(df$Freq)*100
df$Var1 <- factor(df$Var1)

ggplot(data=remove_missing(df, na.rm=TRUE), aes(x=reorder(Var1, Freq), y=Freq, na.rm=TRUE)) + 
    #ggtitle("qualifying variants") + xlab("n variants") +
    ggtitle("constraint regions") + xlab("n variants") +
    geom_bar(stat = "identity", color="whitesmoke", fill="steelblue4") + coord_flip() + 
    theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="black"),
          panel.border=element_rect(colour="black", fill=NA, size=1),
          plot.title = element_text(size=12, face = "bold"),
          axis.text.y=element_text(size=10, family="sans", colour="black"), 
          axis.title.x=element_text(size=12, family="sans", colour="black"), 
          axis.title.y=element_blank())

## butterfly plot: constraint v. QV variant freq
dat1 <- vars_genes
colnames(dat1) <- c("gene", "freq")
dat2 <- vars_genes_ccrs
colnames(dat2) <- c("gene", "freq_ccrs")

dat <- merge(dat1, dat2, by="gene", all=TRUE)
#dat$freq_ccrs[is.na(dat$freq_ccrs)]<-0
dat$freq_ccrs<--dat$freq_ccrs

dat <- dat[order(dat$freq, decreasing=TRUE),]
dat.m <- data.table::melt(dat, measure.vars=c("freq", "freq_ccrs"))

#LDLR: chr19:11,200,225-11,241,992 Size: 41,768 Coding Exon Count: 18 
#GBA: chr1:155,204,786-155,210,903 Size: 6,118 Coding Exon Count: 11
#LRRK2: chr12:40,618,934-40,761,567 Size: 142,634 Coding Exon Count: 51

#brks <- seq(-max(abs(dat.m$value)), max(abs(dat.m$value)), 10)
#lbls = paste0(as.character(c(seq(15, 0, -5), seq(5, 15, 5))), "m")

ggplot(dat.m, aes(x = gene, y = value, fill = variable)) +   # Fill column
    geom_bar(stat = "identity", width = .6) +   # draw the bars
    #scale_y_continuous(breaks = brks, labels = lbls) + # Labels
    #scale_y_continuous(breaks = brks) +
    coord_flip() +  # Flip axes
    labs(title="") +
    theme_tufte() +  # Tufte theme from ggfortify
    theme(plot.title = element_text(hjust = .5), 
          axis.ticks = element_blank()) +   # Centre plot title
    scale_fill_brewer(palette = "Dark2")  # Color palette

## all constraint scores: edgotyping genes with no QV v. edgotyping genes with
ccrs_bed <- read.table(paste0(inPath, "ccrs.autosomes.v2.20180420.edgotyping_genes.bed"), 
                       comment.char="", skip=0, sep='\t', header=F, stringsAsFactors=FALSE)

#ccrs_bed <- with(ccrs_bed, GRanges(chrom, IRanges(start+1, end), score=ccr_pct, gene=gene))
ccrs_bed <- ccrs_bed[,c(4:5)]
colnames(ccrs_bed) <- c("ccr_pct", "gene")

## edgotpying genes with no CCRS info
exclude <- all_genes[,1][!all_genes[,1] %in% ccrs_bed$gene]

qv_df <- vars_genes
colnames(qv_df) <- c("gene", "n_vars")
qv_df <- qv_df[!qv_df$gene %in% exclude,]

ccrs_bed <- ccrs_bed[ccrs_bed$ccr_pct>0,]

## genes with QV
ccrs_qv <- ccrs_bed[ccrs_bed$gene %in% qv_df$gene,]
ccrs_qv_mean <- aggregate(ccr_pct ~ gene, ccrs_qv , FUN=mean, na.action=na.omit)
ccrs_qv_max <- aggregate(ccr_pct ~ gene, ccrs_qv , FUN=max, na.action=na.omit)

## genes without QV
ccrs_no_qv <- ccrs_bed[!ccrs_bed$gene %in% qv_df$gene,]
ccrs_no_qv_mean <- aggregate(ccr_pct ~ gene, ccrs_no_qv , FUN=mean, na.action=na.omit)
ccrs_no_qv_max <- aggregate(ccr_pct ~ gene, ccrs_no_qv , FUN=max, na.action=na.omit)

hist(ccrs_qv$ccr_pct)
hist(ccrs_no_qv$ccr_pct)

ggdensity(ccrs_qv$ccr_pct)
ggdensity(ccrs_no_qv$ccr_pct)

boxplot(ccrs_no_qv$ccr_pct, ccrs_qv$ccr_pct)
boxplot(ccrs_no_qv_mean$ccr_pct, ccrs_qv_mean$ccr_pct)
boxplot(ccrs_no_qv_max$ccr_pct, ccrs_qv_max$ccr_pct)

##---------------------------
## common missense (MAF>5%)
dat <- read.table(paste0(inPath, "gnomad_common_controls.txt"), header=TRUE, sep='\t', stringsAsFactors = F, strip.white = T)
dat <- dat[grep("missense", dat$VEP),]

## constraint in edgotyping genes with at least 1 QV versus genes without
## genes without should have > constraint

