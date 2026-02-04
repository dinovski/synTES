## C-alpha score test
## missing values are ignored; only genes with > 1 variants permitted

library(AssotesteR)

## output from 07_filterVars.sh
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/no_min_maf/'

## sample info
pd_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/pdseq_pops.csv"
mgrb_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/mgrb_pops.csv"

pd_pops <- read.csv(pd_pops_file, header=TRUE)
mgrb_pops <- read.csv(mgrb_pops_file, header=TRUE)
all_pops <- rbind(pd_pops, mgrb_pops)
colnames(all_pops) <- c("POP", "ID")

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

##---------------------------------------
## SKATO by gene: no covariate adjustment
all.genes <- unique(dat$GENE)
test.genes <- NULL
test.pvals <- NULL

for (i in 1:length(all.genes)) {
    
    gene <- as.character(all.genes[i])
    dat.gene <- dat[dat$GENE==gene,]
    dat.gene$GENE <- NULL
    
    dat.gene <- data.frame(t(dat.gene))
    dat.gene$ID <- rownames(dat.gene)
    
    ## add population label
    df <- merge(all_pops, dat.gene, by="ID", all.y=TRUE)
    rownames(df) <- df$ID
    df$ID <- NULL
    
    pheno <- ifelse(df$POP=="PD_CASE", 1, 0)
    geno <- as.matrix(sapply(df[,-1], as.numeric))
    rownames(geno) <- rownames(df)
    
    if (dim(geno)[2] < 2) {
        print(paste("skipping", gene))
        next
    }
    ## recode missing GT as homozygous ref (ie. rather than impute)
    # geno[is.na(geno)] <- 0
    
    c.stat <- CALPHA(pheno, geno, perm=1000)
    print(paste(gene, ":", c.stat$perm.pval))
    test.genes <- append(test.genes, gene)
    test.pvals <- append(test.pvals, c.stat$perm.pval)
   
}

tab <- data.frame(gene=test.genes, pval=test.pvals)
tab <- tab[order(tab$pval),]
tab$p.bonf <- c(p.adjust(tab$pval, method="bonferroni"))
tab$p.by <- c(p.adjust(tab$pval, method="BY"))
tab$p.bh <- c(p.adjust(tab$pval, method="BH"))

tab[tab$p.bonf < 0.05,]
hist(tab$pval, col="slategray", main=paste("calpha", var_type))

write.table(tab, file=paste0(inPath, "calpha_", var_type, ".txt"), row.names=FALSE, quote=FALSE, sep='\t')

