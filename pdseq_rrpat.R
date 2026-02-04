#!/usr/bin/Rscript

## Robust Reference Powered Association Test (10.3389/fgene.2019.00319)
## performs Fisher's Exact test for [cases v. internal controls + gnomAD] and [internal controls v. gnomAD]
library(fmsb)
library(plyr)
library(InPosition)
library(lattice)
library(QQperm)
library(limma)
library(EnvStats)
library(ggplot2)
library(DescTools)

rrpat_test <- function(in_path, in_file, out_file) {
  
  cases.pvals<-NULL
  controls.pvals<-NULL
  rrpat.pvals<-NULL

  tab <- read.table(file=paste0(in_path, in_file), header=T)
  ## variants present in case, control, ref cohorts
  tab <- tab[tab$AN_cases>0 & tab$AN_mgrb>0 & tab$AN_nfe_non_neuro>0,]
  
  for (i in 1:length(tab$POS)) {
    ## cases v. controls + reference
    case.counts <- matrix(c(tab$AC_cases[i], tab$AN_cases[i]-tab$AC_cases[i], tab$AC_nfe_non_neuro[i]+tab$AC_mgrb[i], (tab$AN_nfe_non_neuro[i]+tab$AN_mgrb[i])-(tab$AC_nfe_non_neuro[i]+tab$AC_mgrb[i])), ncol=2, byrow=TRUE)
    ## controls v. reference
    control.counts <- matrix(c(tab$AC_mgrb[i], tab$AN_mgrb[i]-tab$AC_mgrb[i], tab$AC_nfe_non_neuro[i], tab$AN_nfe_non_neuro[i]-tab$AC_nfe_non_neuro[i]), ncol=2, byrow=TRUE)
      
    ## fisher's exact
    ## cases v. control + ref
    fe.case.p <- fisher.test(case.counts, alternative="greater", conf.int=T, or)$p.value
    cases.pvals <- append(cases.pvals, fe.case.p)
    
    ## control v. ref
    fe.control.p <- fisher.test(control.counts, alternative="greater", conf.int=T, or)$p.value
    controls.pvals <- append(controls.pvals, fe.control.p)
    
    ## Robust Reference Powered Association Test
    ## T=ln(P(ca - (co+ref)) - ln(P(co-re))

    if (fe.case.p <= fe.control.p){
      p.t <- fe.case.p/(2*fe.control.p)
      rrpat.pvals <- append(rrpat.pvals, p.t)
    } else if (fe.case.p > fe.control.p) {
      p.t <- 1-fe.control.p/(2*fe.case.p)
      rrpat.pvals <- append(rrpat.pvals, p.t)
    } else {
      p.t <- "NA"
      rrpat.pvals <- append(rrpat.pvals, p.t)
    }
      
  }
  
  ## append pvals
  tab.out<-tab
  tab.out$rrpat.p<-c(rrpat.pvals)
  tab.out=arrange(tab.out, rrpat.p)
  tab.out$rrpat.bonf<-c(p.adjust(tab.out$rrpat.p, method="bonferroni"))
  tab.out=arrange(tab.out, rrpat.p)
  
  print(tab.out[1:10,])
  write.table(tab.out, file=paste0(in_path, out_file), quote=F, row.names=F, sep="\t")
  print(paste("bonf threshold:", 0.05/length(rrpat.pvals)))
  
  ## estimate inflation factor: observed v. expected
  e.pvals=ppoints(length(rrpat.pvals))
  lambda<-QQperm::estlambda2(rrpat.pvals, e.pvals, plot=TRUE)$estimate
  lambda_se<-QQperm::estlambda2(rrpat.pvals, e.pvals, plot=FALSE)$se
  print(paste("lambda:", lambda))
  print(paste("lambda se:", lambda_se))
  
  hist(tab.out$rrpat.p, main="RRPAT", col="slategray", ylab="pval")
  
  ## QQ plot
  ##rank observed p-values from lowest to highest and divide by the total number of tests
  e.pvals=(rank(rrpat.pvals, ties.method="first")+.5)/(length(rrpat.pvals)+1)
  o.pvals = -log10(sort(rrpat.pvals, decreasing = FALSE))
  plot(-log10(e.pvals), -log10(rrpat.pvals), main="Observed v. Rank observed pvals")
  abline(0, 1, col = "red")
  
  #qq(fe.pvals, main="Fisher's Exact: observed")
  ## "robust" = line is fit through the first and third quartiles; default = standard norm (u=0,sd=1)
  estlambda <- round(QQperm::estlambda2(rrpat.pvals, e.pvals, plot=FALSE)$estimate, 4)
  estlambda_se <- QQperm::estlambda2(rrpat.pvals, e.pvals, plot=FALSE)$se
  
  EnvStats::qqPlot(-log10(e.pvals), -log10(rrpat.pvals), add.line=TRUE, qq.line.type="0-1", 
                   equal.axes=FALSE, points.col="black", line.col="red", 
                   xlab="Expected -log10(p)", ylab="Observed -log10(p)", main="")
  text(max(-log10(e.pvals))-1, 1, bquote(~lambda==.(estlambda)), col="blue")
  
}



