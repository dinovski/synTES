## cohort allelic sums test of variants and variants collapsed by gene
## lrrk2 and gba cases v. all other cases
## missing genotypes are ignored

#library(AssotesteR)

## all QC filtered variants 07_filterVars*.sh
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/all_maf_1/'
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/shared_variants/'
outPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/gba_lrrk2/single_variant/'

idPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_2021/tables_and_variants/gba_lrrk2/'

## LRRK2 rs34637584 and GBA rs76763715 and rs421016 carriers
## rs421016 found in 9 cases but was not sig at var level and has conflicting interpretations in clinvar
lrrk2_ids <- read.table(paste0(idPath, "lrrk2_cases.txt"), stringsAsFactors=FALSE)
#gba_ids <- read.table(paste0(idPath, "gba_all_cases.txt"), stringsAsFactors=FALSE)
#gba_ids <- read.table(paste0(idPath, "gba_L444P_cases.txt"), stringsAsFactors=FALSE) #n=9
gba_ids <- read.table(paste0(idPath, "gba_N370S_cases.txt"), stringsAsFactors=FALSE) #n=13

## cases and controls with N370S variant: comp are cases (n=13) v controls (n=10)
mgrb_ids <- read.table(paste0(idPath, "gba_N370S_mgrb.txt"), stringsAsFactors=FALSE) #n=13
#gba_ids <- rbind(gba_ids, mgrb_ids)

## all carriers of any deleterious gba or lrrk2 mutation
#gba_ids <- read.table(paste0(idPath, "gba_all_vars_cases.txt"), stringsAsFactors=FALSE)
#lrrk2_ids <- read.table(paste0(idPath, "lrrk2_all_vars_cases.txt"), stringsAsFactors=FALSE)

## gene pd prefrontal cortex samples
#pd_brain_ids <- read.table(paste0(idPath, "genepd_brains.txt"), stringsAsFactors=FALSE)

## sample info
pd_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/pdseq_pops.csv"
pd_pops <- read.csv(pd_pops_file, header=TRUE)

##----------------------
## CAST
##----------------------
## exclude gene from test
test_gene <- "GBA"
carrier_ids <- gba_ids[,1]
var_pos <- c('1:155205634:T:C', '1:155205043:A:G')
#---------------------------
#test_gene <- "LRRK2"
#carrier_ids <- lrrk2_ids[,1]
#var_pos <- '12:40734202:G:A'
#---------------------------
## genePD brain samples
#carrier_ids <- pd_brain_ids[,1]
##-----------------
var_type <- "vep_mod_high"
#var_type <- "nonsynon"
#var_type <- "nonsynon_no_clinvar"
#var_type <- "nonsynon_fe"
#var_type <- "missense"
#var_type <- "missense_revel"
#var_type <- "synon"
#var_type <- "benign"
##var_type <- "lof"
##-----------------

## import genotypes
dat <- read.table(paste0(inPath, var_type, ".GT"), header=TRUE, check.names=FALSE)

## exclude lrrk2 or gba gene
dat <- dat[dat$GENE != test_gene,]
#dat <- dat[!dat$GENE %in% c("GBA", "LRRK2"),]

##------------------
## case carriers v. cases: exclude all controls
case_ids <- as.character(pd_pops[pd_pops$POP=="PD_CASE","ID"])
keep_cols <- append(c("CHROM:POS:REF:ALT", "GENE"), case_ids)
## gba cases v. gba controls
#keep_cols <- append(c("CHROM:POS:REF:ALT", "GENE"), carrier_ids)
##------------------

dat <- dat[,colnames(dat) %in% keep_cols]
dat <- dat[which(rowSums(dat[,-c(1:2)], na.rm=TRUE) > 0),]

length(colnames(dat)) -2 #total samples

##----------------------
## Cohort allelic sums test
##----------------------
## variants > maf and "NA" values are excluded (or recode missing GT as 0)
all.genes <- unique(dat$GENE)
all.genes <- all.genes[!all.genes %in% test_gene]
ft.genes <- NULL
ft.pvals <- NULL
ft.ors <- NULL
skipped.genes <- NULL

for (i in 1:length(all.genes)) {
    
    gene <- as.character(all.genes[i])
    
    df <- dat[,-1]
    df <- df[df$GENE==gene,]
    df$GENE <- NULL
    
    df <- data.frame(t(df)) ## genotype matrix: rows=samps; cols=variants
    
    ## lrrk2 or gba
    pheno <- ifelse(rownames(df) %in% carrier_ids, 1, 0) ##cases v. cases
    #pheno <- ifelse(rownames(df) %in% pd_pops$ID, 1, 0) ##cases v. mgrb
    print(paste("num case carriers:", sum(pheno)))
          
    ## missing genotype data is allowed but are ignored (ie no imputation)
    geno <- as.matrix(sapply(df, as.numeric))
    
    ## CAST (fisher)
    ## variants are pre-filtered to include MAF<=1% across all cases/controls
    ## uncomment to use MAF filter:
    #maf=0.01
    #N = nrow(geno) ## total samples
    #MAFS = colSums(geno, na.rm = TRUE)/(2 * N) ## MAF for each variant
    
    #rare = sum(MAFS <= maf)
    #if (rare == 0) {
    if (dim(geno)[2]<1) {
        print(paste("No qualifying variants found in", gene))
        skipped.genes <- append(skipped.genes, gene)
        next    
    #} else if (rare == 1) {
    #    geno.collapsed = rowSums(geno, na.rm = TRUE)
    } else {
        #geno.collapsed = rowSums(geno[, MAFS <= maf], na.rm = TRUE) #allele counts per sample for variants < MAF
        geno.collapsed = rowSums(geno, na.rm = TRUE) 
    }
    
    geno.collapsed[is.na(geno.collapsed)] = 0 #recode missing GT as homozygous ref
    
    #ft$p.value <- CAST(pheno, geno, test="fisher")$asym.pval
    
    geno.collapsed[geno.collapsed != 0] = 1 #convert AC to total individuals
    props = table(pheno, geno.collapsed)
    ft <- fisher.test(props, alternative="greater", conf.int=TRUE, or)
    ft.or <- ft$estimate

    print(paste(gene, ":", ft$p.value))
    
    ft.genes <- append(ft.genes, gene)
    ft.pvals <- append(ft.pvals, ft$p.value)
    ft.ors <- append(ft.ors, ft.or)
}

tab <- data.frame(gene=ft.genes, odds_ratio=ft.ors, pval=ft.pvals)
tab <- tab[order(tab$pval),]
tab$p.bonf <- c(p.adjust(tab$pval, method="bonferroni"))
tab$p.by <- c(p.adjust(tab$pval, method="BY"))
tab$p.bh <- c(p.adjust(tab$pval, method="BH"))

print(paste(length(skipped.genes), "genes skipped"))
tab[tab$p.bonf < 0.05,]
hist(tab$pval, col="slategray", main=paste("CAST", var_type))

out_file=paste0(outPath, "cast_", var_type, "_genes_", test_gene, ".txt")
write.table(tab, out_file, row.names=FALSE, quote=FALSE, sep='\t')

##----------------------
## variant-level analysis
##----------------------
## import genotypes
dat <- read.table(paste0(inPath, var_type, ".GT"), header=TRUE, check.names=FALSE)

## exclude lrrk2 or gba variant
dat <- dat[!dat$`CHROM:POS:REF:ALT` %in% var_pos,]

## case carriers v. cases: exclude all controls
case_ids <- as.character(pd_pops[pd_pops$POP=="PD_CASE","ID"])
keep_cols <- append(c("CHROM:POS:REF:ALT", "GENE"), case_ids)

dat <- dat[,colnames(dat) %in% keep_cols]

## keep only variants found in at least one case carrier
ids.keep <- append(c("CHROM:POS:REF:ALT", "GENE"), carrier_ids)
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
    
    ## lrrk2 or gba
    pheno <- ifelse(rownames(df)%in% carrier_ids, 1, 0)
    
    ## missing genotype data is allowed but are ignored (ie no imputation)
    geno <- as.matrix(sapply(df, as.numeric))
    
    ## recode missing GT as homozygous ref | ignore NAs
    #geno[is.na(geno)] <- 0
    
    N = nrow(geno) ## total cases and controls
    #MAFS = colSums(geno, na.rm = TRUE)/(2 * N) ## MAF for each variant
    
    geno[is.na(geno)] = 0 #convert NA to 0
    
    ##---------------------
    ## 01 allelic sums model:
    #AC_cases=sum(geno[pheno==1])
    #AN_cases=length(pheno[pheno==1])*2
    #AC_controls=sum(geno[pheno==0])
    #AN_controls=length(pheno[pheno==0])*2
    #props <- matrix(c(AN_controls-AC_controls, AC_controls, AN_cases-AC_cases, AC_cases), ncol=2, byrow=TRUE)
    #rownames(props)<-c("0", "1")
    #colnames(props)<-c("0", "1")
    
    ## 02 genotypic model:
    #props = table(pheno, geno)
    
    ## 03 dominant model:convert genotype count to total individuals
    geno[geno != 0] = 1
    props = table(pheno, geno)
    ##---------------------
    
    ##---------
    ## fisher's exact test
    ft <- fisher.test(props, alternative="greater", conf.int=TRUE, or)
    ft.or <- ft$estimate
    ## cochran armitage trend test
    #ft <- CochranArmitageTest(props, alternative="increasing")
    #ft.or <- (props[1,1]/props[2,1])/(props[1,2]/props[2,2])
    ##----------
    
    print(paste(gene, ":", ft$p.value))
    
    ft.genes <- append(ft.genes, gene)
    ft.vars <- append(ft.vars, var)
    ft.pvals <- append(ft.pvals, ft$p.value)
    ft.ors <- append(ft.ors, ft.or)
}

tab <- data.frame(gene=ft.genes, var=ft.vars, odds_ratio=ft.ors, pval=ft.pvals)
tab <- tab[order(tab$pval),]
tab$p.bonf <- c(p.adjust(tab$pval, method="bonferroni"))
tab$p.by <- c(p.adjust(tab$pval, method="BY"))
tab$p.bh <- c(p.adjust(tab$pval, method="BH"))

tab[tab$p.bonf < 0.05,]
hist(tab$pval, col="slategray", main=paste("CAST", var_type))

write.table(tab, file=paste0(outPath, "cast_", var_type, "_vars_", test_gene, ".txt"), row.names=FALSE, quote=FALSE, sep='\t')

##---------------------------------------
## SKATO by gene: no covariate adjustment
## import genotypes
dat <- read.table(paste0(inPath, var_type, ".GT"), header=TRUE, check.names=FALSE)

## exclude lrrk2 or gba gene
dat <- dat[dat$GENE != test_gene,]
#dat <- dat[!dat$GENE %in% c("GBA", "LRRK2"),]

## case carriers v. cases: exclude all controls
case_ids <- as.character(pd_pops[pd_pops$POP=="PD_CASE","ID"])
keep_cols <- append(c("CHROM:POS:REF:ALT", "GENE"), case_ids)

dat <- dat[,colnames(dat) %in% keep_cols]
dat <- dat[,-1]

all.genes <- unique(dat$GENE)
tab <- data.frame(gene=all.genes)
tab$pval <- rep(NA, length(all.genes))

for (i in 1:length(all.genes)) {
    
    gene <- as.character(all.genes[i])
    dat.gene <- dat[dat$GENE==gene,]
    dat.gene$GENE <- NULL
    
    dat.gene <- data.frame(t(dat.gene))

    ## add carrier status
    pheno <- ifelse(rownames(dat.gene) %in% carrier_ids, 1, 0)
    geno <- as.matrix(sapply(dat.gene, as.numeric))
    rownames(geno) <- rownames(dat.gene)
    
    obj <- SKAT_Null_Model(pheno ~ 1, out_type="D")
    
    ## recode missing GT as homozygous ref (ie. rather than impute):
    # geno[is.na(geno)] <- 0
    skatT <- SKAT(geno, obj, method="SKATO", kernel="linear.weighted", impute.method="fixed")
    #skatT <- SKAT(geno, obj, method="Burden", kernel="linear.weighted", impute.method="fixed") #burden
    print(paste(gene, ":", skatT$p.value))
    tab[tab$gene==gene,]$pval <- skatT$p.value
}

tab <- tab[order(tab$pval),]
tab$p.bonf <- c(p.adjust(tab$pval, method="bonferroni"))
tab$p.by <- c(p.adjust(tab$pval, method="BY"))
tab$p.bh <- c(p.adjust(tab$pval, method="BH"))

tab[tab$p.bonf < 0.05,]
hist(tab$pval, col="slategray", main=paste("skato", var_type))

write.table(tab, file=paste0(outPath, "skato_", var_type, "_", test_gene, ".txt"), row.names=FALSE, quote=FALSE, sep='\t')
