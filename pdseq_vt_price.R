## variable threshold test: 
library(AssotesteR)
options(digits=20)
#https://cran.r-project.org/web/packages/AssotesteR/AssotesteR.pdf
#assigns different weights to rare variants base on their frequencies

#' Price AL, Kryukov GV, de Bakker PIW, Purcell SM, Staples J, Wei LJ, Sunyaev SR (2010) Pooled Association
#' Tests for Rare Variants in Exon-Sequencing Studies. The American Journal of Human Genetics, 86: 832-838
#'
#' variants with MAF < threshold T are more likely to be functional than MAF > T
#' VT finds max z-score across all possible values for T > improved power of pooled assciation tests
#' ie. MAF of causal rare variants may be different from nonfuntional rare variants
#'


## filter variant sets: output from 07_filterVars.sh
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/shared_variants/'
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/all_maf_1/'

## sample info
pd_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/pdseq_pops.csv"
mgrb_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/mgrb_pops.csv"

pd_pops <- read.csv(pd_pops_file, header=TRUE)
mgrb_pops <- read.csv(mgrb_pops_file, header=TRUE)
all_pops<-rbind(pd_pops, mgrb_pops)
colnames(all_pops)<-c("POP", "ID")

##----------------
var_type <- "nonsynon"
#var_type <- "nonsynon_no_clinvar"
#var_type <- "nonsynon_fe"
#var_type <- "missense"
#var_type <- "lof"
var_type <- "lof_missense_intolerant"
#var_type <- "synon"
##----------------
## import genotypes
dat <- read.table(paste0(inPath, var_type, ".GT"), header=TRUE, check.names=FALSE)
dat <- dat[,-1] ## remove SNP info

## exclude HapMap controls
ceu_ids <- as.character(all_pops[all_pops$POP=="CEU_CTRL","ID"])
dat <- dat[,!colnames(dat) %in% ceu_ids]

##-------------
all.genes <- unique(dat$GENE)
vt.genes <- NULL
vt.pvals <- NULL

for (i in 1:length(all.genes)) {
    
    gene <- as.character(all.genes[i])
    vt.genes <- append(vt.genes, gene)
    print(paste(length(vt.genes), "of", length(all.genes)))
    
    df <- dat[dat$GENE==gene,]
    df$GENE <- NULL
    
    df <- data.frame(t(df)) ## genotype matrix: rows=samps; cols=variants
    df$ID <- rownames(df)
    
    df <- merge(all_pops, df, by="ID")
    df$ID <- NULL
    df$POP <- ifelse(df$POP=="PD_CASE", 1, 0)
    ## missing phenotype status not allowed
    pheno <- df$POP
    
    ## missing genotype data is allowed but are ignored (ie no imputation)
    geno <- as.matrix(sapply(df[,-1], as.numeric))
    ## recode missing GT as homozygous ref
    geno[is.na(geno)] <- 0
    
    vt.test <- AssotesteR::VT(pheno, geno, maf=0.01, perm=1000)
    print(paste(gene, ":", vt.test$perm.pval))
    vt.pvals <- append(vt.pvals, vt.test$perm.pval)
}

tab <- data.frame(gene=vt.genes, pval=vt.pvals)
tab <- tab[order(tab$pval),]
tab$p.bonf <- c(p.adjust(tab$pval, method="bonferroni"))
tab$p.by <- c(p.adjust(tab$pval, method="BY"))
tab$p.bh <- c(p.adjust(tab$pval, method="BH"))

tab[tab$p.bonf < 0.05,]
hist(tab$pval, col="slategray", main=paste("VT", var_type))

write.table(tab, file=paste0(inPath, "vt_price_", var_type, ".txt"), row.names=FALSE, quote=FALSE, sep='\t')

