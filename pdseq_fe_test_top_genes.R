#!/usr/bin/Rscript
##--------------------------------------------------------
## gene based burden test
##--------------------------------------------------------
## header: gene, cases_count, cases_tot, controls_count, controls_tot
library(fmsb)
library(plyr)
library(InPosition)
library(EnvStats)
library(QQperm)
library(lattice)
library(ggplot2)

top_genes <- function(in_path, in_test, in_top, out_file, controls) {
  
  fe.pvals<-NULL
  fe.or<-NULL
  
  ## filtered, collapsed variants
  tab <- read.table(file=paste0(in_path, in_test), header=TRUE)
  
  ## top genes to test based on significant variants or genes from variant level or gene-based burden test for replication
  sig.genes<-read.table(in_top, header=TRUE)
  sig.genes<-sig.genes[sig.genes$fe.bh<0.05,"GENE"]
  
  tab <- tab[tab$GENE %in% sig.genes,]
  
  for (i in 1:length(tab$GENE)) {
    
    if (controls=="mgrb") {
      my.counts<-matrix(c(tab$c_cases[i], tab$n_cases[i]-tab$c_cases[i], tab$c_mgrb[i], tab$n_mgrb[i]-tab$c_mgrb[i]), ncol=2, byrow=TRUE)
    } else if (controls=="controls") {
      my.counts<-matrix(c(tab$c_cases[i], tab$n_cases[i]-tab$c_cases[i], tab$c_controls[i], tab$n_controls[i]-tab$c_controls[i]), ncol=2, byrow=TRUE)
    } else {
      print("invalid control cohort")
    }
    
    ## Use FE when theoretical frequencies include frequencies that are < 5 or when the dataset’s marginal sums are very uneven
    fe.p <- fisher.test(my.counts, alternative="greater", conf.int=T, or)$p.value
    fe.pvals <- c(fe.pvals, fe.p)
    or <- fisher.test(my.counts, alternative="greater", conf.int=T, or)$estimate
    fe.or <- append(fe.or, or)

  }
  
  ## append pvals
  tab.out<-tab
  tab.out$odds_ratio<-c(fe.or)
  tab.out$fe.p<-c(fe.pvals)
  tab.out$fe.bonf<-c(p.adjust(tab.out$fe.p, method="bonferroni"))
  tab.out$fe.by<-c(p.adjust(tab.out$fe.p, method="BY"))
  tab.out$fe.bh<-c(p.adjust(tab.out$fe.p, method="BH"))
  tab.out=arrange(tab.out, fe.p)
  
  print(na.omit(tab.out[1:10,]))
  write.table(tab.out, file=paste0(in_path, out_file), quote=F, row.names=F, sep="\t")
  
  ## pval dist
  hist(fe.pvals, main="Fisher", col="slategray", ylab="pval")
  
  ## QQ plot
  ## estimate inflation factor: observed v. expected
  e.pvals=ppoints(length(fe.pvals))
  ## does not assume null pval distribution to be uniform
  ## more representative of true null distribution of Fiser's Exact p-values
  estlambda <- round(QQperm::estlambda2(fe.pvals, e.pvals,plot=FALSE)$estimate, 4)
  estlambda_se <- QQperm::estlambda2(fe.pvals, e.pvals, plot=FALSE)$se
  
  ## "robust" = line is fit through the first and third quartiles; default = standard norm (u=0,sd=1)
  EnvStats::qqPlot(-log10(e.pvals), -log10(fe.pvals), add.line=TRUE, qq.line.type="0-1", 
                   equal.axes=FALSE, points.col="black", line.col="red", 
                   xlab="Expected -log10(p)", ylab="Observed -log10(p)", main="")
  text(max(-log10(e.pvals))-1, 1, expression(paste(lambda,"=")), col="blue")
  text(max(-log10(e.pvals))-0.8, 1, estlambda, col="blue")

  
  lambda<-estlambda2(fe.pvals, e.pvals, plot=TRUE)$estimate
  lambda_se<-estlambda2(fe.pvals, e.pvals, plot=FALSE)$se
  print(paste("lambda:", lambda))
  print(paste("lambda se:", lambda_se))
  
}



