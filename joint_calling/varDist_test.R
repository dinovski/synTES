## test distribution of single/double/tripletons in cases v. controls
library(ggplot2)
library(ggpubr)
library(tidyr)

#alt="greater" for singletons with p=0.5
#p=cases/cases+controls for empirical 
#p=0.5 for permutation

## doubletons and tripletons
## less shared in cases v. controls when no pop structure
## shared v. individual
##doubleton p = 2*(#cases/#total)*(#controls/#total) (ie. prob het case * prob het control)
##tripleton p = 1-(#cases/#total)^3-(#controls/#total)^3

## compare allele distribution between cases and MGRB
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_MARCH_2020/joint_calling/tables_and_variants/QC/'
outPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_MARCH_2020/joint_calling/figures/'

##-----------------------------------------------------
## QC filtered autosomal SNPs
## synonymous (VEP) singletons/doubletons/tripletons
cases <- read.table(paste0(inPath, "cases.synon.singleton.counts"), header=FALSE, stringsAsFactors = FALSE)
mgrb <- read.table(paste0(inPath, "mgrb.synon.singleton.counts"), header=FALSE, stringsAsFactors = FALSE)
##------
cases <- read.table(paste0(inPath, "cases.synon.doubleton.counts"), header=FALSE, stringsAsFactors = FALSE)
mgrb <- read.table(paste0(inPath, "mgrb.synon.doubleton.counts"), header=FALSE, stringsAsFactors = FALSE)
##------
cases <- read.table(paste0(inPath, "cases.synon.tripleton.counts"), header=FALSE, stringsAsFactors = FALSE)
mgrb <- read.table(paste0(inPath, "mgrb.synon.tripleton.counts"), header=FALSE, stringsAsFactors = FALSE)

## missense (VEP) singletons/doubletons/tripletons
##----
cases <- read.table(paste0(inPath, "cases.nonsynon.singleton.counts"), header=FALSE, stringsAsFactors = FALSE)
mgrb <- read.table(paste0(inPath, "mgrb.nonsynon.singleton.counts"), header=FALSE, stringsAsFactors = FALSE)
##----
cases <- read.table(paste0(inPath, "cases.nonsynon.doubleton.counts"), header=FALSE, stringsAsFactors = FALSE)
mgrb <- read.table(paste0(inPath, "mgrb.nonsynon.doubleton.counts"), header=FALSE, stringsAsFactors = FALSE)
##----
cases <- read.table(paste0(inPath, "cases.nonsynon.tripleton.counts"), header=FALSE, stringsAsFactors = FALSE)
mgrb <- read.table(paste0(inPath, "mgrb.nonsynon.tripleton.counts"), header=FALSE, stringsAsFactors = FALSE)
##-----------------------------------------------------
## sum allele count per site

## cases
cases <- unite(cases, chrom_pos, c(1:2), remove=TRUE)
rownames(cases) <- cases$chrom_pos
cases$chrom_pos <- NULL

num_cases=ncol(cases)

cases[is.na(cases)] <- 0
cases.sums <- rowSums(cases) ## AC per site
cases.sums <- data.frame(sums=cases.sums)
cases.sums$cohort <- rep("cases", nrow(cases.sums))

## MGRB
mgrb <- unite(mgrb, chrom_pos, c(1:2), remove=TRUE)
rownames(mgrb) <- mgrb$chrom_pos
mgrb$chrom_pos <- NULL

mgrb[is.na(mgrb)] <- 0
mgrb.sums <- rowSums(mgrb)
mgrb.sums <- data.frame(sums=mgrb.sums)
mgrb.sums$cohort <- rep("mgrb", nrow(mgrb.sums))

## total variants/samples
dim(cases)
dim(mgrb)

##-----------------
## binomial test
##-----------------
## for variants seen twice (doubletons) in a balanced sample of cases and controls 
## (p=0.5), we expect y to be 0, 1 and 2 with probability ¼, ½ and ¼, respectively
## under null pi=p0 (eg. ½ if cases and controls are equal in number)
## test single|double|triple

##-----------------
var='singletons'
x=sum(cases.sums$sums)
sum(mgrb.sums$sums) # total singletons in controls
n=nrow(cases.sums) # total individuals
prob=x/n #hypothesized probability of success

bt.all <- binom.test(x, n, p=prob, alternative="greater")
bt.all$estimate ## estimated probability
bt.all$p.value

##-----------------
## alternative hypothesis: less or greater shared in cases v. controls
## doubletons shared v. all
var='doubletons'
case.sums=nrow(cases.sums[cases.sums$sums=="2",]) #AC=2 in cases
ctrl.sums=nrow(mgrb.sums[mgrb.sums$sums=="2",]) #AC=2 in controls
n=nrow(cases.sums) ## total doubletons

## shared doubletons: ac_case=1 and ac_control=1
x=sum(as.numeric(rownames(cases.sums[cases.sums$sums=="1",]) %in% rownames(mgrb.sums[mgrb.sums$sums=="1",])))

prob=2*(case.sums/n)*(ctrl.sums/n) #hypothesized probability
    
#binom.test(x, n, p=prob, alternative="greater")
bt.all <- binom.test(x, n, p=prob, alternative="less")
bt.all$estimate ## estimated prob
bt.all$p.value

##------
## tripletons shared v. all
var='tripletons'
case.sums=nrow(cases.sums[cases.sums$sums=="3",]) #AC=3 in cases
ctrl.sums=nrow(mgrb.sums[mgrb.sums$sums=="3",]) #AC=3 in controls
n=nrow(cases.sums)

## shared tripleton sites: (ac_case = 2 and ac_control = 1) or (ac_case = 1 and ac_control = 2)
x=sum(as.numeric(rownames(cases.sums[cases.sums$sums=="2" | cases.sums$sums=="1",]) %in% rownames(mgrb.sums[mgrb.sums$sums=="2" | cases.sums$sums=="1",])))

prob=1-(case.sums/n)^3-(ctrl.sums/n)^3 #hypothesized probability

#binom.test(x, n, p=prob, alternative="greater")
bt.all <- binom.test(x, n, p=prob, alternative="less")
bt.all$estimate
bt.all$p.value

##-----------------
## resampling
set.seed(18)

N=10000
bt.pvals<-NULL
bt.stats<-NULL #estimated probability of success
bt.sums<-NULL

for (i in 1:N) {
    
    ## sample same number of controls as cases
    ctrl_sample <- sample(colnames(mgrb), size=num_cases, replace=FALSE)
    subset <- mgrb[,ctrl_sample]
    
    subset.sums <- rowSums(subset)
    subset.sums <- data.frame(sums=subset.sums)
    subset.sums$cohort <- rep("mgrb", nrow(subset.sums))
    
    ## total number of variants in controls
    bt.sums <- append(bt.sums, sum(subset.sums$sums))
    
    ## binomial test
    ## adjust estimated probability based on variant type
    if (var=="singletons") {
        x=sum(cases.sums$sums)
        n=sum(cases.sums$sums)+sum(subset.sums$sums)
        prob=x/n
        bt <- binom.test(x, n, p=prob, alternative="greater")
        
    } else if (var=="doubletons") {
        case.sums=sum(cases.sums$sums)
        ctrl.sums=sum(subset.sums$sums)
        n=case.sums+ctrl.sums
        x=sum(as.numeric(rownames(cases.sums[cases.sums$sums>0,]) %in% rownames(subset.sums[subset.sums$sums>0,])))
        prob=2*(case.sums/n)*(ctrl.sums/n)
        bt <- binom.test(x, n, p=prob, alternative="less")
        
    } else if (var=="tripletons") {
        case.sums=sum(cases.sums$sums)
        ctrl.sums=sum(subset.sums$sums)
        n=case.sums+ctrl.sums
        x=sum(as.numeric(rownames(cases.sums[cases.sums$sums>0,]) %in% rownames(subset.sums[subset.sums$sums>0,])))
        prob=1-(case.sums/n)^3-(ctrl.sums/n)^3
        bt <- binom.test(x, n, p=prob, alternative="less")
    }
    
    bt.p <- bt$p.value
    bt.stat <- bt$estimate[[1]] ## empirical probability of success
    bt.pvals <- append(bt.pvals, bt.p)
    bt.stats <- append(bt.stats, bt.stat)
}

## p(T>=Tobs)
## subsample differences that exceed empirical difference
mean(bt.sums) ##mean control counts
mean(bt.stats) ## mean est prob
hist(bt.pvals) ## not uniform

## permutation p value
#include original probability to avoid p-value 0
empirical<-bt.all$estimate[[1]]
(length(bt.stats[bt.stats >= empirical]) + 1) / (length(bt.stats) + 1)

##-----------------
## plots

dat <- rbind(cases.sums, subset.sums) ##subsample of mgrb
dat <- rbind(cases.sums, mgrb.sums)

ggplot(dat, aes(x=cohort, y=sums, fill=cohort)) +
    geom_boxplot() + theme_minimal() + 
    stat_compare_means(aes(group = cohort), method="wilcox.test", paired=FALSE, 
                       method.args=list(alternative = "less"))

ggplot(dat, aes(x=sums, fill=cohort)) +
    geom_histogram(alpha=0.5) +
    xlab("n variants") + ylab("count") +
    theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12), 
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=12), 
          axis.title.y=element_text(size=12), 
          panel.border=element_rect(colour="black", fill=NA, size=1))

hist(dat[dat$cohort=="cases","sums"])
hist(dat[dat$cohort=="mgrb","sums"])

