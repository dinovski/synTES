## https://github.com/gaow/kbac/blob/master/README.md
#devtools::install_github("gaow/kbac")

library(KBAC)
# KBAC with regression can correct for covariates, KBAC/permutation cannot

## output from 07_filterVars.sh
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/shared_variants/'
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/all_maf_1/'

outPath=paste0(inPath, "skato/")

## sample info
pd_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/pdseq_pops.csv"
mgrb_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/mgrb_pops.csv"

pd_pops <- read.csv(pd_pops_file, header=TRUE)
mgrb_pops <- read.csv(mgrb_pops_file, header=TRUE)
all_pops<-rbind(pd_pops, mgrb_pops)
colnames(all_pops)<-c("POP", "ID")

##----------------
## variants MAF <1%
var_type <- "nonsynon"
var_type <- "nonsynon_no_clinvar"
var_type <- "nonsynon_fe"
var_type <- "missense"
var_type <- "lof"
var_type <- "synon"
##----------------
## import genotypes
dat <- read.table(paste0(inPath, var_type, ".GT"), header=TRUE, check.names=FALSE)
dat <- dat[,-1] ## remove SNP info

## exclude HapMap controls
ceu_ids <- as.character(all_pops[all_pops$POP=="CEU_CTRL","ID"])
dat <- dat[,!colnames(dat) %in% ceu_ids]

##-------------
## KBAC by gene
all.genes <- unique(dat$GENE)
kbac.genes <- NULL
kbac.pvals <- NULL

for (i in 1:length(all.genes)) {
    
    gene <- as.character(all.genes[i])
    kbac.genes <- append(kbac.genes, gene)
    
    df <- dat[dat$GENE==gene,]
    df$GENE <- NULL
    
    df <- data.frame(t(df))
    df$ID <- rownames(df)
    
    df <- merge(all_pops, df, by="ID")
    df$ID <- NULL
    df$POP <- ifelse(df$POP=="PD_CASE", 1, 0)
    
    pheno <- df$POP
    geno <- as.matrix(sapply(df[,-1], as.numeric))
    
    ## recode missing GT as homozygous ref
    geno[is.na(geno)] <- 0
    casectrl.dat <- cbind(pheno, geno)
    
    ## Set parameters and use the KbacTest() function to obtain p-value
    alpha <- 0.05 # for non-adaptive, set to >1
    num.permutation <- 10000
    quiet <- 1
    alternative <- 1 # deleterious=1; protective/deleterious=2
    maf.upper.bound <- 0.01
    
    kbac.pval <- KbacTest(casectrl.dat, alpha, num.permutation, quiet, maf.upper.bound, alternative)
    print(paste(gene, ":", kbac.pval))
    kbac.pvals <- append(kbac.pvals, kbac.pval)
}

tab <- data.frame(gene=kbac.genes, pval=kbac.pvals)
tab <- tab[order(tab$pval),]
tab$p.bonf <- c(p.adjust(tab$pval, method="bonferroni"))
tab$p.by <- c(p.adjust(tab$pval, method="BY"))
tab$p.bh <- c(p.adjust(tab$pval, method="BH"))

tab[tab$p.bonf < 0.05,]
hist(tab$pval, col="slategray", main=paste("kbac", var_type))

write.table(tab, file=paste0(outPath, "kbac_", var_type, ".txt"), row.names=FALSE, quote=FALSE, sep='\t')

##----------------------------------
## To evaluate test at small alpha, need huge number of permutations
## use adaptive approach
#kbac.pvalue <- KbacTest(casectrl.dat, 0.00001, 1000000, quiet, maf.upper.bound, alternative)
#print(kbac.pvalue)

# Not using adaptive p-value calculation takes longer
#kbac.pvalue <- KbacTest(casectrl.dat, 9, 1000000, quiet, maf.upper.bound, alternative)
#print(kbac.pvalue)