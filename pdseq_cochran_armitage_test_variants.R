#!/usr/bin/Rscript
##------------------------------------
## uncomment ExAC filter to exclude variants with AN<0.8*67710 (call rate < 80%), which reflects quality of call
##------------------------------------
library(fmsb)
library(plyr)
library(InPosition)
library(lattice)
library(QQperm)
library(limma)
library(EnvStats)
library(ggplot2)
library(DescTools)

analyze_variants_cochran <- function(in_path, in_vars, out_file, controls) {
  
  ca.pvals<-NULL
  ca.or<-NULL

  tab <- read.table(file=paste0(in_path, in_vars), header=TRUE)

  ## filter exac variants with AN < 80% total (recommended)
  #num_exac<-tab[which.max(tab$AN_nfe_non_neuro),][,9]
  #cutoff<-0.8*num_exac
  #tab<-tab[tab$AN_nfe_non_neuro > cutoff,]
  
  ##------------
  ## yeast toxicity info
  ## test for enrichment in suppressor mutations in cases
  #yeast.mod <- read.table("~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/association/yeast.homologs.info")
  #colnames(yeast.mod) <- c("gene", "mod", "strength")
  #yeast.mod <- yeast.mod[c("gene", "mod")]
  #yeast.genes <- yeast.mod[yeast.mod$mod=="suppressor","gene"]
  #yeast.genes <- yeast.mod[yeast.mod$mod=="enhancer","gene"]
  #tab <- tab[tab$GENE %in% yeast.genes,] ##uncomment to select
  ##------------
  
  for (i in 1:length(tab$POS)) {
    
    ##--------------
    if (controls=="gnomad") {
      my.counts<-matrix(c(tab$AC_cases[i], tab$AN_cases[i]-tab$AC_cases[i], tab$AC_nfe_non_neuro[i], tab$AN_nfe_non_neuro[i]-tab$AC_nfe_non_neuro[i]), ncol=2, byrow=TRUE)
    } else if (controls=="mgrb") {
      my.counts<-matrix(c(tab$AC_cases[i], tab$AN_cases[i]-tab$AC_cases[i], tab$AC_mgrb[i], tab$AN_mgrb[i]-tab$AC_mgrb[i]), ncol=2, byrow=TRUE)
    } else if (controls=="controls") {
      my.counts<-matrix(c(tab$AC_cases[i], tab$AN_cases[i]-tab$AC_cases[i], tab$AC_controls[i], tab$AN_controls[i]-tab$AC_controls[i]), ncol=2, byrow=TRUE)
    } else if (controls=="hex") {
      my.counts<-matrix(c(tab$AC_cases[i], tab$AN_cases[i]-tab$AC_cases[i], tab$AC_hex[i], tab$AN_hex[i]-tab$AC_hex[i]), ncol=2, byrow=TRUE)
    } else {
      print("invalid control cohort")
    }

    ## cochran-armitage trend test
    ca <- CochranArmitageTest(my.counts, alternative=c("increasing"))
    ca.p <- ca$p.value
    ca.pvals <- append(ca.pvals, ca.p)
    ca.or <- (my.counts[1,1]/my.counts[2,1])/(my.counts[1,2]/my.counts[2,2])
    
  } ## end var loop
  
  ## append pvals
  tab.out <- tab
  tab.out$odds_ratio <- c(ca.or)
  tab.out$pval <- c(ca.pvals)
  tab.out$bonf <- c(p.adjust(tab.out$pval, method="bonferroni"))
  tab.out$by <- c(p.adjust(tab.out$pval, method="BY")) ## doesn't assume independence of variants
  tab.out$bh <- c(p.adjust(tab.out$pval, method="BH"))
  
  ## order by p-val
  tab.out <- arrange(tab.out, pval)
  
  print(tab.out[1:10,])
  write.table(tab.out, file=paste0(in_path, out_file), quote=F, row.names=F, sep="\t")
  
  #par(mfrow=c(1,2))
  
  ## p-value distribution
  hist(tab.out$pval, main="cochran-armitage", col="slategray", ylab="pval")
  
  ## QQ plot
  ## estimate inflation factor: observed v. expected
  e.pvals=ppoints(length(ca.pvals))
  ## does not assume null pval distribution to be uniform
  ## more representative of true null distribution of Fisher's Exact p-values
  estlambda <- round(QQperm::estlambda2(ca.pvals, e.pvals, plot=FALSE)$estimate, 4)
  estlambda_se <- QQperm::estlambda2(ca.pvals, e.pvals, plot=FALSE)$se
  
  ## qq.line.type="robust" line is fit through the first and third quartiles; default = standard norm (u=0,sd=1)
  EnvStats::qqPlot(-log10(e.pvals), -log10(ca.pvals), add.line=TRUE, qq.line.type="0-1", 
                   equal.axes=FALSE, points.col="black", line.col="red", 
                   xlab="Expected -log10(p)", ylab="Observed -log10(p)", main="")
  text(max(-log10(e.pvals))-1, 1, bquote(~lambda==.(estlambda)), col="blue")

  print(paste("lambda:", round(estlambda, 4)))
  print(paste("lambda se:", estlambda_se))
  
}



