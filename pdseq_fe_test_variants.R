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

analyze_variants <- function(in_path, in_vars, in_rrpat, out_file, controls) {
  
  fe.pvals<-NULL
  fe.or<-NULL
  #pvals.perm<-NULL #permuted pvals (per variant median of n.perm pvals)
  
  tab <- read.table(file=paste0(in_path, in_vars), header=TRUE)
  
  ## add rrpat p values for cases/gnomad/MGRB
  rrpat_file=paste0(in_path, in_rrpat)
  
  if (is.na(file.info(rrpat_file)$size)) {
    return
  } else {
    rrpat.pvals <- read.table(file=rrpat_file, header=TRUE)
    rrpat.pvals <- rrpat.pvals[,c("CHROM", "POS", "REF", "ALT", "rrpat.p")]
  }
  
  ## filter exac variants with AN < 80% total (recommended)
  #num_exac<-tab[which.max(tab$AN_nfe_non_neuro),][,9]
  #cutoff<-0.8*num_exac
  #tab<-tab[tab$AN_nfe_non_neuro > cutoff,]
  
  ##------------
  ## yeast toxicity info
  ## test for enrichment in suppressor mutations in cases
  yeast.mod <- read.table("~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/association/yeast.homologs.info")
  colnames(yeast.mod) <- c("gene", "mod", "strength")
  yeast.mod <- yeast.mod[c("gene", "mod")]
  yeast.genes <- yeast.mod[yeast.mod$mod=="suppressor","gene"]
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

    ## hapmap controls
    #my.counts<-matrix(c(tab$AC_controls[i], tab$AN_controls[i]-tab$AC_controls[i], tab$AC_nfe_non_neuro[i], tab$AN_nfe_non_neuro[i]-tab$AC_nfe_non_neuro[i]), ncol=2, byrow=TRUE)
    #my.counts<-matrix(c(tab$AC_controls[i], tab$AN_controls[i]-tab$AC_controls[i], tab$AC_mgrb[i], tab$AN_mgrb[i]-tab$AC_mgrb[i]), ncol=2, byrow=TRUE)
    ##--------------
    
    ## fisher's exact
    ## Use FE when theoretical frequencies include frequencies that are < 5 or when the dataset’s marginal sums are very uneven
    ft <- fisher.test(my.counts, alternative="greater", conf.int=TRUE, or)
    fe.p <- ft$p.value
    fe.pvals <- append(fe.pvals, fe.p)
    or <- ft$estimate
    fe.or <- append(fe.or, or)
    
    ###----------
    ## empirical p-value distribution: permute expected p-values for sparse data
    ## permute cases/controls
    #  n.perm=1000
    #  p.perm<-NULL
    #  n=1
    #  repeat {
    #    new.counts <- contingency.data.break(my.counts, boot=FALSE)
    #    p.p <- fisher.test(new.counts, alternative="greater")$p.value
    #    p.perm <- append(p.perm, p.p)
    #    n=n+1
    #    if (n > n.perm) { break }
    # }
    # print(paste0("progress/total variants:", i, "/", length(tab$POS)))
    ## median rank sum of pval
    # pval.post.perm=(rank(p.perm, ties.method="first")+.5)/(length(p.perm)+1)
    # pval.post.perm=median(pval.post.perm)
    # pvals.perm<-append(pvals.perm, pval.post.perm)
    ##----------
    
  } ## end var loop
  
  ## append pvals
  tab.out <- tab
  tab.out$odds_ratio <- c(fe.or)
  tab.out$pval <- c(fe.pvals)
  tab.out$bonf <- c(p.adjust(tab.out$pval, method="bonferroni"))
  tab.out$by <- c(p.adjust(tab.out$pval, method="BY")) ## doesn't assume independence of variants
  tab.out$bh <- c(p.adjust(tab.out$pval, method="BH"))
  
  ## RRPAT pvals
  if (is.na(file.info(rrpat_file)$size)) {
    return
  } else {
    tab.out <- merge(tab.out, rrpat.pvals, by=c("CHROM", "POS", "REF", "ALT"), all.x=TRUE) 
    tab.out$rrpat.bonf <- c(p.adjust(tab.out$rrpat.p, method="bonferroni"))
    tab.out$rrpat.bh <- c(p.adjust(tab.out$rrpat.p, method="BH"))
  }
  
  ## order by p-val
  tab.out <- arrange(tab.out, pval)
  
  print(tab.out[1:10,])
  write.table(tab.out, file=paste0(in_path, out_file), quote=F, row.names=F, sep="\t")
  
  #par(mfrow=c(1,2))
  
  ## p-value distribution
  hist(tab.out$pval, main="fisher", col="slategray", ylab="pval")
  
  ## QQ plot
  ## estimate inflation factor: observed v. expected
  e.pvals=ppoints(length(fe.pvals))
  ## does not assume null pval distribution to be uniform
  ## more representative of true null distribution of Fisher's Exact p-values
  estlambda <- round(QQperm::estlambda2(fe.pvals, e.pvals, plot=FALSE)$estimate, 4)
  estlambda_se <- QQperm::estlambda2(fe.pvals, e.pvals, plot=FALSE)$se
  
  ## qq.line.type="robust" line is fit through the first and third quartiles; default = standard norm (u=0,sd=1)
  EnvStats::qqPlot(-log10(e.pvals), -log10(fe.pvals), add.line=TRUE, qq.line.type="0-1", 
         equal.axes=FALSE, points.col="black", line.col="red", 
         xlab="Expected -log10(p)", ylab="Observed -log10(p)", main="")
  text(max(-log10(e.pvals))-1, 1, bquote(~lambda==.(estlambda)), col="blue")
  
  #plot(-log10(sort(e.pvals, decreasing=F)), -log10(sort(fe.pvals, decreasing=F)), xlab="Expected -log10(p)", ylab="Observed -log10(p)")
  #abline(0, 1, col = "red")
  
  #ggplot() + geom_point(aes(x = -log10(e.pvals), y = -log10(fe.pvals)))
  ##rank observed p-values from lowest to highest and divide by the total number of tests
  #e.pvals=(rank(fe.pvals, ties.method="first")+.5)/(length(fe.pvals)+1)
  #o.pvals = -log10(sort(fe.pvals, decreasing = FALSE))
  #lambda2 <- round(QQperm::estlambda2(fe.pvals, e.pvals, plot=FALSE)$estimate, 4)
  #plot(-log10(e.pvals), -log10(fe.pvals), main=paste0("lambda:", lambda2))
  #abline(0, 1, col = "red")
  
  ##-------
  ## permuted qq
  # estlambda <- round(QQperm::estlambda2(fe.pvals, pvals.perm, plot=FALSE)$estimate, 4)
  # estlambda_se <- QQperm::estlambda2(fe.pvals, pvals.perm, plot=FALSE)$se
  # EnvStats::qqPlot(-log10(pvals.perm), -log10(fe.pvals), add.line=TRUE, qq.line.type="0-1", 
  #                  equal.axes=FALSE, points.col="black", line.col="red", 
  #                  xlab="Empirical -log10(p)", ylab="Observed -log10(p)", main="")
  # text(max(-log10(pvals.perm))-1, 1, bquote(~lambda==.(estlambda)), col="blue")
  ##-------
  
  print(paste("lambda:", round(estlambda, 4)))
  print(paste("lambda se:", estlambda_se))
  
  ## observed v. permuted
  ## estimate inflation factor: observed v. expected
  #lambda<-estlambda2(chi.pvals, pvals.perm, plot=TRUE)$estimate
  #lambda_se<-estlambda2(fe.pvals, e.pvals, plot=FALSE)$se
  #print(paste("permuted lambda:", lambda))
  #print(paste("permuted lambda se:", lambda_se))
  
  #p.df<-data.frame(e=pvals.perm, o=chi.pvals)
  #pvector<-lapply(p.df, function(x) x[!is.na(x) & !is.nan(x) & !is.null(x) & is.finite(x)])
  #o = -log10(sort(pvector$o, decreasing = FALSE))
  #e = -log10(pvector$e)
  #plot(e, o, pch = 20, xlim = c(0, max(e)), ylim = c(0, max(o)), 
  #      xlab = expression(Expected ~ ~-log[10](italic(p))), 
  #      ylab = expression(Observed ~ ~-log[10](italic(p))),
  #      main="Observed v. permuted")
  #abline(0, 1, col = "red")
}



