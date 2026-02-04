## cohort allelic sums test of variants collapsed by gene

## sample info
pd_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/pdseq_pops.csv"
mgrb_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/mgrb_pops.csv"

pd_pops <- read.csv(pd_pops_file, header=TRUE)
mgrb_pops <- read.csv(mgrb_pops_file, header=TRUE)
all_pops <- rbind(pd_pops, mgrb_pops)
colnames(all_pops) <- c("POP", "ID")

inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/shared_variants/' # AC>0 in cases and controls
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/all_maf_1/' # AC>0 in cases and controls or AC>1 cases or AC>1 controls

outPath=paste0(inPath, "cast/")

##------------------
var_type <- "nonsynon"
var_type <- "nonsynon_no_clinvar"
var_type <- "nonsynon_fe"
var_type <- "missense"
var_type <- "vep_mod_high"
##var_type <- "lof"
##var_type <- "lof_missense_intolerant"
#var_type <- "synon"
#var_type <- "benign"
##------------------

##------------------------------------
## CAST: gene-based
##------------------------------------

## import genotypes
dat <- read.table(paste0(inPath, var_type, ".GT"), header=TRUE, check.names=FALSE)

## exclude HapMap controls
ceu_ids <- as.character(all_pops[all_pops$POP=="CEU_CTRL","ID"])
dat <- dat[,!colnames(dat) %in% ceu_ids]

##------------------
## variants > maf and "NA" values are excluded (or recode missing GT as 0)
all.genes <- unique(dat$GENE)
ft.genes <- NULL
ft.pvals <- NULL
ft.ors <- NULL
skipped.genes <- NULL

for (i in 1:length(all.genes)) {
    
    maf=0.02 ## max MAF (already filtered MAF<1% across all samples)
    gene <- as.character(all.genes[i])
    
    df <- dat[,-1]
    df <- df[df$GENE==gene,]
    df$GENE <- NULL
    
    df <- data.frame(t(df)) ## genotype matrix: rows=samps; cols=variants
    df$ID <- rownames(df)
    
    df <- merge(all_pops, df, by="ID")
    df$ID <- NULL
    
    df$POP <- ifelse(df$POP=="PD_CASE", 1, 0)
    pheno <- df$POP

    ## missing genotype data is allowed but are ignored (ie no imputation)
    geno <- as.matrix(sapply(df[,-1], as.numeric))

    ## recode missing GT as homozygous ref
    #geno[is.na(geno)] <- 0
    
    ## CAST (fisher)
    N = nrow(geno) ## total cases and controls
    MAFS = colSums(geno, na.rm = TRUE)/(2 * N) ## MAF for each variant
    
    rare = sum(MAFS < maf)
    if (rare == 0) {
        print(paste("No qualifying variants found in ", gene))
        skipped.genes <- append(skipped.genes, gene)
        next    
    } else if (rare == 1) {
        geno.collapsed = rowSums(geno, na.rm = TRUE)
    } else {
        geno.collapsed = rowSums(geno[, MAFS < maf], na.rm = TRUE) #allele counts per sample for variants < MAF
    }
    
    geno.collapsed[geno.collapsed != 0] = 1 #convert allele count to binary: individuals with at least 1 variant
    
    props = table(pheno, geno.collapsed)
    ft <- fisher.test(props, alternative="greater", conf.int=TRUE, or)
    print(paste(gene, ":", ft$p.value))
    
    ft.genes <- append(ft.genes, gene)
    ft.pvals <- append(ft.pvals, ft$p.value)
    ft.ors <- append(ft.ors, ft$estimate)
}

tab <- data.frame(gene=ft.genes, pval=ft.pvals, odds_ratio=ft.ors)
tab <- tab[order(tab$pval),]
tab$p.bonf <- c(p.adjust(tab$pval, method="bonferroni"))
tab$p.by <- c(p.adjust(tab$pval, method="BY"))
tab$p.bh <- c(p.adjust(tab$pval, method="BH"))

print(paste(length(skipped.genes), "genes skipped"))
tab[tab$p.bonf < 0.05,]
hist(tab$pval, col="slategray", main=paste("CAST", var_type))

write.table(tab, file=paste0(outPath, "cast_", var_type, "_genes.txt"), row.names=FALSE, quote=FALSE, sep='\t')

##------------------------------------
## variant-level Fisher's exact test
##------------------------------------
## number of individuals harboring a mutation (fe_test uses allele counts); ie. dominant model

## import genotypes
dat <- read.table(paste0(inPath, var_type, ".GT"), header=TRUE, check.names=FALSE)

## exclude HapMap controls
ceu_ids <- as.character(all_pops[all_pops$POP=="CEU_CTRL","ID"])
dat <- dat[,!colnames(dat) %in% ceu_ids]

## keep only variants found in at least one case carrier
case_ids <- all_pops[all_pops$POP=="PD_CASE","ID"]
ids.keep <- append(c("CHROM:POS:REF:ALT", "GENE"), case_ids)
dat.carriers <- dat[,colnames(dat) %in% ids.keep]
dat <- dat[which(rowSums(dat.carriers[,-c(1:2)], na.rm=TRUE) > 0),]

ft.vars <- NULL
ft.genes <- NULL
ft.vars <- NULL
ft.pvals <- NULL
ft.ors <- NULL

for (i in 1:nrow(dat)) {
    
    df <- dat[i,]
    gene <- as.character(df[,"GENE"])
    df$GENE <- NULL
    var <- as.character(df[,"CHROM:POS:REF:ALT"])
    df$'CHROM:POS:REF:ALT' <- NULL
    
    df <- data.frame(t(df)) ## genotype matrix: rows=samps; cols=variants
    
    df$ID <- rownames(df)
    
    df <- merge(all_pops, df, by="ID")
    df$ID <- NULL
    
    df$POP <- ifelse(df$POP=="PD_CASE", 1, 0)
    pheno <- df$POP
    
    geno <- as.matrix(sapply(df[,-1], as.numeric))
    
    geno[is.na(geno)] = 0 #convert NA to 0; otherwise comment to ignore
    
    ##---------------------
    ## 01 allelic sums model:
    ## todo: for missing genotypes set sum(na.rm=T) and subtract from AN
    AC_cases=sum(geno[pheno==1])
    AN_cases=length(pheno[pheno==1])*2
    AC_controls=sum(geno[pheno==0])
    AN_controls=length(pheno[pheno==0])*2
    props <- matrix(c(AN_controls-AC_controls, AC_controls, AN_cases-AC_cases, AC_cases), ncol=2, byrow=TRUE)
    rownames(props)<-c("0", "1")
    colnames(props)<-c("0", "1")
    
    ## 02 genotypic model:
    #props = table(pheno, geno)
    
    ## 03 dominant model:convert genotype count to total individuals
    #geno[is.na(geno)] <- 0 ## recode missing GT as homozygous ref
    #geno[geno != 0] = 1
    #props = table(geno, pheno)
    ##---------------------
    
    ft <- fisher.test(props, alternative="greater", conf.int=TRUE, or)
    print(paste(gene, ":", ft$p.value))
    
    ft.genes <- append(ft.genes, gene)
    ft.vars <- append(ft.vars, var)
    ft.pvals <- append(ft.pvals, ft$p.value)
    ft.ors <- append(ft.ors, ft$estimate)
}

tab <- data.frame(gene=ft.genes, var=ft.vars, odds_ratio=ft.ors, pval=ft.pvals)
tab <- tab[order(tab$pval),]
tab$p.bonf <- c(p.adjust(tab$pval, method="bonferroni"))
tab$p.by <- c(p.adjust(tab$pval, method="BY"))
tab$p.bh <- c(p.adjust(tab$pval, method="BH"))

tab[tab$p.bonf < 0.05,]
hist(tab$pval, col="slategray", main=paste("CAST", var_type))

write.table(tab, file=paste0(outPath, "cast_", var_type, "_vars.txt"), row.names=FALSE, quote=FALSE, sep='\t')

##----------
## QQ plot
o.pvals=tab$pval
e.pvals=ppoints(length(o.pvals))
estlambda <- round(QQperm::estlambda2(o.pvals, e.pvals, plot=FALSE)$estimate, 4)
estlambda_se <- QQperm::estlambda2(o.pvals, e.pvals, plot=FALSE)$se

## "robust" = line is fit through the first and third quartiles; default = standard norm (u=0,sd=1)
EnvStats::qqPlot(-log10(e.pvals), -log10(o.pvals), add.line=TRUE, qq.line.type="0-1", 
                 equal.axes=FALSE, points.col="black", line.col="red", 
                 xlab="Expected -log10(p)", ylab="Observed -log10(p)", main="")
text(max(-log10(e.pvals))-1, 1, bquote(~lambda==.(estlambda)), col="blue")


