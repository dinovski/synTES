#!/usr/bin/Rscript
##################
## gene based burden test
###################
## header: gene, cases_count, cases_tot, controls_count, controls_tot
library(fmsb)
library(plyr)
library(InPosition)
library(EnvStats)
library(QQperm)
library(lattice)
library(ggplot2)

analyze_genes <- function(in_path, in_file, out_file, controls) {
  fe.pvals<-NULL
  fe.or<-NULL #odds ratios
  pvals.perm<-NULL #permuted pvals
  
  tab <- read.table(file=paste0(in_path, in_file), header=TRUE)
  
  ##-------------
  ## yeast toxicity info
  yeast.mod<-read.table("~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/association/yeast.homologs.info")
  colnames(yeast.mod)<-c("gene", "mod", "strength")
  yeast.mod<-yeast.mod[c("gene", "mod")]
  yeast.s<-yeast.mod[yeast.mod$mod=="suppressor",]
  ##yeast.e<-yeast.mod[yeast.mod$mod=="enhancer",]
  #tab<-tab[tab$gene %in% yeast.s$gene,]
  ##-------------
  
  ## minimum AC per gene
  if (controls=="gnomad") {
    tab <- tab[tab$c_cases + tab$c_gnomad>=2,]
  } else if (controls=="mgrb") {
    tab <- tab[tab$c_cases + tab$c_mgrb>=2,]
  } else if (controls=="controls") {
    tab <- tab[tab$c_cases + tab$c_controls>=2,]
  } else if (controls=="hex") {
    tab <- tab[tab$c_cases + tab$c_hex>=2,]
  } else {
    print("invalid control cohort")
  }
  
  for (i in 1:nrow(tab)) {
    
    if (controls=="gnomad") {
      my.counts <- matrix(c(tab$c_cases[i], tab$n_cases[i]-tab$c_cases[i], tab$c_gnomad[i], tab$n_gnomad[i]-tab$c_gnomad[i]), ncol=2, byrow=TRUE)
    } else if (controls=="mgrb") {
      my.counts <- matrix(c(tab$c_cases[i], tab$n_cases[i]-tab$c_cases[i], tab$c_mgrb[i], tab$n_mgrb[i]-tab$c_mgrb[i]), ncol=2, byrow=TRUE)
    } else if (controls=="controls") {
      my.counts <- matrix(c(tab$c_cases[i], tab$n_cases[i]-tab$c_cases[i], tab$c_controls[i], tab$n_controls[i]-tab$c_controls[i]), ncol=2, byrow=TRUE)
    } else if (controls=="hex") {
      my.counts <- matrix(c(tab$c_cases[i], tab$n_cases[i]-tab$c_cases[i], tab$c_hex[i], tab$n_hex[i]-tab$c_hex[i]), ncol=2, byrow=TRUE)
    } else {
      print("invalid control cohort")
    }

    #my.counts<-matrix(c(tab$c_hapmap[i], tab$n_hapmap[i]-tab$c_hapmap[i], tab$c_gnomad[i], tab$n_gnomad[i]-tab$c_gnomad[i]), ncol=2, byrow=TRUE)
    #my.counts<-matrix(c(tab$c_hapmap[i], tab$n_hapmap[i]-tab$c_hapmaps[i], tab$c_mgrb[i], tab$n_mgrb[i]-tab$c_mgrb[i]), ncol=2, byrow=TRUE)
    
    ## Use FE when theoretical frequencies include frequencies that are < 5 or when the dataset’s marginal sums are very uneven
    fe.p <- fisher.test(my.counts, alternative="greater", conf.int=TRUE, or)$p.value
    fe.pvals <- c(fe.pvals, fe.p)
    or <- fisher.test(my.counts, alternative="greater", conf.int=TRUE, or)$estimate
    fe.or <- append(fe.or, or)
    
    ## OR = measure of association
    #model=glm(formula = my.counts ~ as.factor(c(1, 0)), family = binomial())
    #summary(model)
    #anova(model)
    
    ##--------
    ## empirical p-value distribution: permute expected p-values for sparse data
    ## permute cases/controls
    #  n.perm=1000
    #  p.perm<-NULL
    #  n=1
    #  repeat {
    #    new.counts<-contingency.data.break(my.counts, boot=FALSE)
    #    p.p<-fisher.test(new.counts, alternative="greater")$p.value
    #    p.perm<-append(p.perm, p.p)
    #    n=n+1
    #    if (n > n.perm) { break }
    # }
    ## end permute

    #print(paste0("progress:", i, "/", length(tab$GL)))

    ## median rank sum of pval
    #pval.post.perm=(rank(p.perm, ties.method="first")+.5)/(length(p.perm)+1)
    #pval.post.perm=median(pval.post.perm)
    #pvals.perm<-append(pvals.perm, pval.post.perm)
    ##--------
  }
  
  ## append pvals
  tab.out <- tab
  tab.out$odds_ratio <- c(fe.or)
  tab.out$fe.p <- c(fe.pvals)
  tab.out$fe.bonf <- c(p.adjust(tab.out$fe.p, method="bonferroni"))
  tab.out$fe.by <- c(p.adjust(tab.out$fe.p, method="BY"))
  tab.out$fe.bh <- c(p.adjust(tab.out$fe.p, method="BH"))
  tab.out=arrange(tab.out, fe.p)
  
  print(tab.out[1:10,])
  write.table(tab.out, file=paste0(in_path, out_file), quote=F, row.names=F, sep="\t")
  
  ## plots
  #hist(chi.pvals, main="chi-square", col="slategray", ylab="pval")
  #qq(chi.pvals, main="Proportions test")
  
  hist(fe.pvals, main="Fisher", col="slategray", ylab="pval")
  
  ##rank observed p-values from lowest to highest and divide by the total number of tests
  e.pvals=(rank(fe.pvals, ties.method="first")+.5)/(length(fe.pvals)+1)
  o.pvals = -log10(sort(fe.pvals, decreasing = FALSE))
  plot(-log10(e.pvals), -log10(fe.pvals), main="Observed v. Rank observed pvals")
  abline(0, 1, col = "red")
  
  ## QQ
  qqPlot(-log10(e.pvals), o.pvals, add.line=TRUE, qq.line.type="0-1", points.col=4)
  
  #ggplot() + geom_point(aes(x = -log10(e.pvals), y = -log10(fe.pvals)))
  
  lambda<-estlambda2(fe.pvals, e.pvals, plot=TRUE)$estimate
  lambda_se<-estlambda2(fe.pvals, e.pvals, plot=FALSE)$se
  print(paste("lambda:", lambda))
  print(paste("lambda se:", lambda_se))
  
  ## estimate inflation factor: observed v. expected
  #lambda<-estlambda2(fe.pvals, pvals.perm, plot=TRUE)$estimate
  #lambda_se<-estlambda2(fe.pvals, e.pvals, plot=FALSE)$se
  #print(paste("permuted lambda:", lambda))
  #print(paste("permuted lambda se:", lambda_se))
  
  ## qq plots
  #qq(fe.pvals, main="Fisher's Exact: observed v. null")
  #qqplot(e.pvals, fe.pvals, adjust.xy = TRUE)
  
  ## uniform dist
  #qqmath(~-log10(fe.pvals), distribution=function(x){-log10(qunif(1-x))})
  #qqunif.plot(fe.pvals)
  
  ## observed v. permuted
  # p.df<-data.frame(e=pvals.perm, o=fe.pvals)
  # pvector<-lapply(p.df, function(x) x[!is.na(x) & !is.nan(x) & !is.null(x) & is.finite(x)])
  # o = -log10(pvector$o)
  # e = -log10(pvector$e)
  # plot(e, o, pch = 20, xlim = c(0, max(e)), ylim = c(0, max(o)),
  #      xlab = expression(Expected ~ ~-log[10](italic(p))),
  #      ylab = expression(Observed ~ ~-log[10](italic(p))),
  #      main="Observed v. permuted")
  # abline(0, 1, col = "red")
  
}



