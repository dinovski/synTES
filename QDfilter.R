## variant qual filtering by QD

## calculate QD cutoffs separately for gnomAD and cases: synonymous variants
## test pairwise combination to find the best cutoffs for gnomAD and cases to reduce inflation

## check using synonymous variants only
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/association/all_reads/'
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/association/downsampling_2/'
maxMAF=0.02
minMAF=0.002

## cases (pass all filters, GQ>30 and DP > 15)
cases.dat<-read.table(paste0(inPath, "case.synon.txt"), header=TRUE, stringsAsFactors=FALSE)

cases.dat$BaseQRankSum<-as.numeric(cases.dat$BaseQRankSum)

cases.filt<-cases.dat[(cases.dat$AC/cases.dat$AN) < maxMAF,]
cases.filt<-cases.filt[(cases.filt$AC/cases.filt$AN) > minMAF,]

## NFE controls (pass all filters, GQ>20 and DP>10)
gnomad.dat<-read.table(paste0(inPath, "gnomad.synon.txt"), header=TRUE, stringsAsFactors=FALSE)

gnomad.dat$BaseQRankSum<-as.numeric(gnomad.dat$BaseQRankSum)

gnomad.filt<-gnomad.dat[(gnomad.dat$controls_AC_nfe/gnomad.dat$controls_AN_nfe) < maxMAF,]
gnomad.filt<-gnomad.filt[(gnomad.filt$controls_AC_nfe/gnomad.filt$controls_AN_nfe) > minMAF,]

## merge cases and controls
merged.dat<-merge(cases.filt, gnomad.filt, by=c("CHROM", "POS"), all.x=F, all.y=F)

## variants found in both
merged.dat<-merged.dat[merged.dat$AC>0 & merged.dat$controls_AC_nfe>0,]

merged.dat$gene.x<-NULL
merged.dat$gene.y<-NULL
colnames(merged.dat)<-c("CHROM", "POS", "cases_AC", "cases_AN", "QD_cases", "MQ_cases", "BaseQRankSum_cases", 
                        "controls_AC_nfe", "controls_AN_nfe", "QD_gnomad", "MQ_gnomad", "BaseQRankSum_gnomad")

#####################
## QD (Variant Confidence/Quality by Depth)
cor(merged.dat$QD_cases, merged.dat$QD_gnomad)
plot(merged.dat$QD_gnomad, merged.dat$QD_cases)

## 1-Xth percentile of QD scores:
quantile(merged.dat$QD_cases)
quantile(merged.dat$QD_gnomad)

## keep top 95% of sites based on QD
qd_cases = quantile(merged.dat$QD_cases, 1-0.85, na.rm=T)[[1]]
qd_gnomad = quantile(merged.dat$QD_gnomad, 1-0.9, na.rm=T)[[1]]

tab <- merged.dat[merged.dat$QD_cases>qd_cases & merged.dat$QD_gnomad>qd_gnomad,]

cor(tab$QD_gnomad, tab$QD_cases)
plot(tab$QD_gnomad, tab$QD_cases)

###########################
## MQ (RMS mapping quality)
cor(merged.dat$MQ_cases, merged.dat$MQ_gnomad)
plot(merged.dat$MQ_gnomad, merged.dat$MQ_cases)

quantile(merged.dat$MQ_cases)
quantile(merged.dat$MQ_gnomad)
mq_cases = quantile(merged.dat$MQ_cases, 1-0.9, na.rm=T)[[1]]
mq_gnomad = quantile(merged.dat$MQ_gnomad, 1-0.95, na.rm=T)[[1]]

tab<-merged.dat[merged.dat$MQ_cases>mq_cases & merged.dat$MQ_gnomad>mq_gnomad,]

cor(tab$MQ_cases, tab$MQ_gnomad)
plot(tab$MQ_cases, tab$MQ_gnomad)

################
## BaseQRankSum (Z-score from Wilcoxon rank sum test of Alt Vs. Ref base qualities)
plot(merged.dat$BaseQRankSum_gnomad, merged.dat$BaseQRankSum_cases)
abline(lm(as.numeric(merged.dat$BaseQRankSum_cases) ~ as.numeric(merged.dat$BaseQRankSum_gnomad)), col="red")

####################
## association test: synonymous variants
fe.pvals<-NULL

for (i in 1:length(tab$POS)) {
  my.counts<-matrix(c(tab$cases_AC[i], tab$cases_AN[i]-tab$cases_AC[i], tab$controls_AC_nfe[i], tab$controls_AN_nfe[i]-tab$controls_AC_nfe[i]), ncol=2, byrow=TRUE)

  fe.p<-fisher.test(my.counts, alternative="two.sided", conf.int=T, or)$p.value
  fe.pvals<-c(fe.pvals, fe.p)
}

tab$pvals<-fe.pvals
tab<-arrange(tab, fe.pvals)

hist(fe.pvals, main="Fisher: variants", col="slategray", ylab="pval")
lambda<-estlambda2(fe.pvals, ppoints(length(fe.pvals)), plot=TRUE)$estimate
qq(fe.pvals)
qqmath(~-log10(fe.pvals), distribution=function(x){-log10(qunif(1-x))})
#qqunif.plot(fe.pvals)
e.pvals=(rank(fe.pvals, ties.method="first")+.5)/(length(fe.pvals)+1)
o.pvals = -log10(sort(fe.pvals, decreasing = FALSE))
qqPlot(-log10(e.pvals), o.pvals, add.line=TRUE, qq.line.type="0-1", points.col=4)

## GENES
## burden test: synonymous

tab$GENE_cases<-NULL
colnames(tab)[colnames(tab) == 'GENE_controls'] <- 'GENE'

case.genes<-aggregate(cases_AC ~ GENE, data=tab[,c("GENE", "cases_AC", "cases_AN")], FUN=sum, na.rm=TRUE)
case.genes$n_cases<-max(tab$cases_AN)
  
gnomad.genes<-aggregate(controls_AC_nfe ~ GENE, data=tab[,c("GENE", "controls_AC_nfe", "controls_AN_nfe")], FUN=sum, na.rm=TRUE)
gnomad.genes$n_controls<-max(tab$controls_AN_nfe)

## merge cases and control gene counts
tab.gene<-merge(case.genes, gnomad.genes, all.X=T, all.y=T)

fe.pvals<-NULL

for (i in 1:length(tab.gene$GENE)) {
  my.counts<-matrix(c(tab.gene$cases_AC[i], tab.gene$n_cases[i]-tab.gene$cases_AC[i], tab.gene$controls_AC_nfe[i], tab.gene$n_controls[i]-tab.gene$controls_AC_nfe[i]), ncol=2, byrow=TRUE)
  
  fe.p<-fisher.test(my.counts, alternative="two.sided", conf.int=T, or)$p.value
  fe.pvals<-c(fe.pvals, fe.p)
}

hist(fe.pvals, main="Fisher: genes", col="slategray", ylab="pval")
lambda<-estlambda2(fe.pvals, ppoints(length(fe.pvals)), plot=TRUE)$estimate
qq(fe.pvals)

e.pvals=(rank(fe.pvals, ties.method="first")+.5)/(length(fe.pvals)+1)
o.pvals = -log10(sort(fe.pvals, decreasing = FALSE))
qqPlot(-log10(e.pvals), o.pvals, add.line=TRUE, qq.line.type="0-1", points.col=4)

##rank observed p-values from lowest to highest and divide by the total number of tests
e.pvals=(rank(fe.pvals, ties.method="first")+.5)/(length(fe.pvals)+1)
o.pvals = -log10(sort(fe.pvals, decreasing = FALSE))
plot(-log10(e.pvals), -log10(fe.pvals), main="Observed v. Rank observed pvals")
abline(0, 1, col = "red")

lambda<-estlambda2(fe.pvals, e.pvals, plot=TRUE)$estimate
