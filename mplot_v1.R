#library(devtools)
#install_github("stephenturner/qqman")

library(qqman)
#library(pwr)

mPlot_v1 <- function(tophits_file, p_threshold) {
  
  f.tab <- read.table(tophits_file, header=TRUE)
  #f.tab<-f.tab[-max(f.tab$fe.p),]
  
  my.cols <- c("darkblue", "dodgerblue")
  
  ## pval hist
  hist(f.tab$fe.p, main="Fisher p-values", col="steelblue", xlab="pval")
  
  ## manhattan plot
  
  f <- subset(f.tab, select=c("CHROM","POS","fe.bonf","GENE"))
  names(f)<-c('CHR','BP','P','SNP')
  if (nrow(f[f$P<p_threshold,])>0) {
  			manhattan(f, cex.axis = 0.9, annotatePval=p_threshold, suggestiveline=-log10(p_threshold), 
            genomewideline=FALSE, col=my.cols, main="Bonferroni")
            } else {
            print("no p < bonferroni threshold")
            }
            
  f <- subset(f.tab, select=c("CHROM","POS","fe.by","GENE"))
  names(f)<-c('CHR','BP','P','SNP')
  manhattan(f, cex.axis = 0.9, annotatePval=p_threshold, suggestiveline=-log10(p_threshold), 
            genomewideline=FALSE, col=my.cols, main="BY")
  
  f <- subset(f.tab, select=c("CHROM","POS","fe.bh","GENE"))
  names(f)<-c('CHR','BP','P','SNP')
  manhattan(f, cex.axis = 0.9, annotatePval=p_threshold, suggestiveline=-log10(p_threshold), 
            genomewideline=FALSE, col=my.cols, main="BH")
  
  ## RRPAT
  # f<-subset(f.tab, select=c("CHROM","POS","rrpat.bonf","GL"))
  # names(f)<-c('CHR','BP','P','GENE')
  # f<-f[!is.na(f$P),]
  # manhattan(f, cex = 0.8, cex.axis = .9, suggestiveline=-log10(0.05/nrow(f)), 
  #           genomewideline=F, col=c("navy", "slategray"), main="RRPAT bonferroni")
  # 
  # f<-subset(f.tab, select=c("CHROM","POS","rrpat.bh","GL"))
  # names(f)<-c('CHR','BP','P','GENE')
  # f<-f[!is.na(f$P),]
  # manhattan(f, cex = 0.8, cex.axis = .9, suggestiveline=-log10(bh_threshold), 
  #           genomewideline=F, col=c("navy", "slategray"), main="RRPAT BH")
  
## add gene label if test p val below threshold: 5x10^-8 for gwas
#   annotatesnps <- pdseq_pvals[ pdseq_pvals$P <= 0.0001, ]
# 
#   ##x coord is sum of ($chr-1) + pos
#   #chr_lengths <- read.csv("~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/annotation_files/chr_lengths.csv", header=F)
#   #names(chr_lengths) <- c('chr','length')
# 
# #for single snp
# tosum <- chr_lengths[ chr_lengths$chr < annotatesnps$CHR[1], ]
# x<-sum(tosum$length) + annotatesnps$BP[1]
# logp <- -log10(annotatesnps$P[1])
# y<-logp-1
# gene<-annotatesnps$GENE[1]
# text(x,y,gene, cex=0.7)
# 
# for (i in 1:length(annotatesnps$P)) {
#      tosum <- chr_lengths[ chr_lengths$chr < annotatesnps$CHR[i], ]
#      x<-sum(tosum$length) + annotatesnps$BP[i]
#      logp <- -log10(annotatesnps$P[i])
#      y<-logp-.8
#      gene<-annotatesnps$GENE[i]
#      text(x,y,gene, cex=0.7)
#      }
}
