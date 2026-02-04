#!/usr/bin/Rscript
##################
## Fisher's Exact Test: cases v. gnomad > tophits cases v. internal controls
###################
library(fmsb)
library(plyr)
library(InPosition)
library(lattice)
library(QQperm)
library(limma)
library(EnvStats)
library(ggplot2)
library(DescTools)

top_variants <- function(in_path, in_test, in_top, out_file, controls) {
  
  fe.pvals<-NULL
  fe.or<-NULL
  
  ## filtered variants
  tab<-read.table(file=paste0(in_path, in_test), header=TRUE)
  
  ## significant SNPs for replication or testing in smaller control cohort
  sig.vars<-read.table(file=in_top, header=TRUE)
  ## mult test correction
  #sig.vars<-sig.vars[which(sig.vars$fe.bonf<0.05/nrow(tab)),] ##bonferroni
  sig.vars<-sig.vars[which(sig.vars$fe.bh<0.05),] ##FDR

  tab <- merge(tab, sig.vars[,c("CHROM","POS","REF","ALT")], by=c("CHROM","POS","REF","ALT"))
  
  for (i in 1:length(tab$POS)) {
    
    if (controls=="mgrb") {
      my.counts<-matrix(c(tab$AC_cases[i], tab$AN_cases[i]-tab$AC_cases[i], tab$AC_mgrb[i], tab$AN_mgrb[i]-tab$AC_mgrb[i]), ncol=2, byrow=TRUE)
    } else if (controls=="controls") {  
      my.counts<-matrix(c(tab$AC_cases[i], tab$AN_cases[i]-tab$AC_cases[i], tab$AC_controls[i], tab$AN_controls[i]-tab$AC_controls[i]), ncol=2, byrow=TRUE)
    } else {
      print("invalid control cohort")
    }
    
    ## fisher's exact
    fe.p<-fisher.test(my.counts, alternative="greater", conf.int=T, or)$p.value
    fe.pvals<-append(fe.pvals, fe.p)
    or<-fisher.test(my.counts, alternative="greater", conf.int=T, or)$estimate
    fe.or<-append(fe.or, or)
  
  }
  
  ## append pvals
  tab.out<-tab
  tab.out$odds_ratio<-c(fe.or)
  tab.out$fe.p<-c(fe.pvals)
  tab.out$fe.bonf<-c(p.adjust(tab.out$fe.p, method="bonferroni"))
  tab.out$fe.by<-c(p.adjust(tab.out$fe.p, method="BY")) ## doesn't assume independence of variants
  tab.out$fe.bh<-c(p.adjust(tab.out$fe.p, method="BH"))
  tab.out=arrange(tab.out, fe.p)
  
  #print(tab.out[tab.out$fe.p<0.05,])
  if (nrow(tab.out)>10) {
    print(tab.out[1:10,])
  } else {
    print(tab.out)
  }
  write.table(tab.out, file=paste0(in_path, out_file), quote=F, row.names=F, sep="\t")
  
  e.pvals=(rank(fe.pvals, ties.method="first")+.5)/(length(fe.pvals)+1)
  qqPlot(-log10(e.pvals), -log10(fe.pvals), add.line=TRUE, qq.line.type="0-1", points.col=4, main="")
  
}



