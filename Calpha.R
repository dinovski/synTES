library(AssotesteR)
library(qqman)

## C-alpha test: 500 PD cases v. 2572 MGRB controls
## non-burden-based test: robust to the direction and magnitude of effect
## assumes counts follow a binomial distribution
## singletons provide no direct info about over-dispersion; can be pooled 
## into a single binomial count to be included i c-alpha test
## only informative if majority of singlton variants have effects in same dir

##----------------
## 500 PD cases
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_JULY_2019/pdseq/tables_and_variants/individual_burden/'

## genotype matrix, all qual filtered variants
pd.gt.all <- read.table(paste0(inPath, "cases.gt"), header=TRUE, stringsAsFactors=FALSE)
pd.gt.all$CHROM <- paste0(pd.gt.all$CHROM, ":", pd.gt.all$POS)
pd.gt.all$POS <- NULL
names(pd.gt.all)[names(pd.gt.all) == "CHROM"] <- "SNP"

## all quality filtered variants per sample
pd.burden.all <- read.table(paste0(inPath, "cases.nonsynonymous.samp_ids.non-neuro.txt"),
                            header=TRUE, stringsAsFactors = FALSE)

##----------------
## 2572 MGRB
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_JULY_2019/mgrb/individual_burden/'

## genotype matrix, all qual filtered variants
ctrl.gt.all <- read.table(paste0(inPath, "mgrb.gt"), header=TRUE, stringsAsFactors=FALSE)
ctrl.gt.all$CHROM <- paste0(ctrl.gt.all$CHROM, ":", ctrl.gt.all$POS)
ctrl.gt.all$POS <- NULL
names(ctrl.gt.all)[names(ctrl.gt.all) == "CHROM"] <- "SNP"

## all qual filtered variants per samp
ctrl.burden.all <- read.table(paste0(inPath, "mgrb.nonsynonymous.samp_ids.txt"),
                     header=TRUE, stringsAsFactors = FALSE)

## phenotype status: 0=controls, 1=cases. no missing allowed
pheno = c(rep(1, 500), rep(0, 2572))

## test variants by gene
gene_list <- unique(pd.burden.all$GL)
#gene_list<-c("LRRK2", "GBA", "PTPRR", "PTPRS")

## C-alpha test by gene
perm.pvals<-NULL
asym.pvals<-NULL
genes<-NULL

for (gene in gene_list) {
    
    ##--------
    ## per gene GT
    pd.burden <- pd.burden.all[pd.burden.all$GL==gene,] ## gene of interest
    pd.burden <- pd.burden[pd.burden$AC_pdseq > 1,] ## no singletons
    pd.burden <- pd.burden[pd.burden$CHROM != "X",] ## autosomes only
    pd.burden <- pd.burden[nchar(pd.burden$ALT)=='1',] ## SNPs only
    pd.burden <- pd.burden[rowSums(pd.burden[grep("AC_", colnames(pd.burden))])/rowSums(pd.burden[grep("AN_", colnames(pd.burden))]) < 0.01,] ## maf<1%
    
    if (nrow(pd.burden) < 1) {
        print(gene)
        next
    } else {
        pd.count <- pd.burden[,c("CHROM", "POS", "GT")]
        pd.count$CHROM<-paste0(pd.count$CHR, ":", pd.count$POS)
        pd.count$POS<-NULL
        names(pd.count)[names(pd.count) == "CHROM"] <- "SNP"
    }
    
    ## genotype matrix of non-synonmous, biallelic SNPs MAF<1%
    pd.gt <- pd.gt.all[pd.gt.all$SNP %in% unique(pd.count$SNP),]

    ##------------------
    ## MGRB
    ctrl.burden <- ctrl.burden.all[ctrl.burden.all$GL==gene,] ## gene of interest
    ctrl.burden <- ctrl.burden[ctrl.burden$AC_mgrb > 1,] ## no singletons
    ctrl.burden <- ctrl.burden[ctrl.burden$CHROM != "X",] ## autosomes only
    ctrl.burden <- ctrl.burden[nchar(ctrl.burden$ALT)=='1',] ## SNPs only
    ctrl.burden <- ctrl.burden[rowSums(ctrl.burden[grep("AC_", colnames(ctrl.burden))])/rowSums(ctrl.burden[grep("AN_", colnames(ctrl.burden))]) < 0.01,] ## maf<1%

    if (nrow(ctrl.burden) < 1) {
        next
    } else {
        ctrl.count <- ctrl.burden[,c("CHROM", "POS", "GT")]
        ctrl.count$CHROM<-paste0(ctrl.count$CHR, ":", ctrl.count$POS)
        ctrl.count$POS<-NULL
        names(ctrl.count)[names(ctrl.count) == "CHROM"] <- "SNP"
    }

    ## genotype matrix of non-synonmous, biallelic SNPs MAF<1%
    #ctrl.gt <- ctrl.gt[ctrl.gt$SNP %in% unique(pd.count$SNP),]
    ctrl.gt <- ctrl.gt.all[ctrl.gt.all$SNP %in% unique(ctrl.count$SNP),]

    ##----------------
    ## combine case and control GT matrices
    gt.mat <- merge(pd.gt, ctrl.gt, by="SNP", all=TRUE)

    rownames(gt.mat)<-gt.mat$SNP
    gt.mat$SNP<-NULL
    gt.mat[gt.mat=="./."]<-NA
    gt.mat[gt.mat=="0/0"]<-0
    gt.mat[gt.mat=="0/1"]<-1
    gt.mat[gt.mat=="1/1"]<-2

    ##--------------
    ## C-alpha Test
    set.seed(123)
    
    if (dim(gt.mat) < 2) {
        next
    } else {
        pd.ctrl.calpha = CALPHA(pheno, t(gt.mat), perm=1000)
        p.pval <- pd.ctrl.calpha$perm.pval
        a.pval <- pd.ctrl.calpha$asym.pval
    }
    
    genes <- append(genes, gene)
    perm.pvals <- append(perm.pvals, p.pval)
    asym.pvals <- append(asym.pvals, a.pval)
}

## permutation testing is recommended for accurate significance estimation when asymptotic behavior 
## is not assured, eg. small numbers of variants
results <- data.frame(gene=genes, asym.p=asym.pvals, perm.p=perm.pvals)

tab <- results[order(results$perm.p),]
#tab$asym.p<-NULL
tab$fe.bonf<-c(p.adjust(tab$perm.p, method="bonferroni"))
tab$fe.by<-c(p.adjust(tab$perm.p, method="BY"))
tab$fe.bh<-c(p.adjust(tab$perm.p, method="BH"))

## bonf threshold:
bonf_th <- 0.05/length(tab$perm.p)
tab[tab$fe.bonf<bonf_th,]

hist(results$perm.p)
## QQ plot
qqPlot(results$perm.p, equal.axes=F, qq.line.type="0-1", add.line=T)

