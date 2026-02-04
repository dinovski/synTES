#detach("package:AssotesteR", unload=TRUE)
library(SKAT)

## output from 07_filterVars_*.sh
## variants AC>0 cases and MGRB
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/shared_variants/'
outPath=paste0(inPath, "skato/")
## all variants MAF<=1% (except singletons)
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/all_maf_1/'
#outPath=paste0(inPath, "skato/")
## 08_filterVars_no_gba_lrrk2.sh (filter variants after excluding carriers)
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/no_gba_lrrk2/'
#outPath=paste0(inPath, "skato/no_gba_lrrk2_carriers/")

## sample info
pd_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/pdseq_pops.csv"
mgrb_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/mgrb_pops.csv"

pd_pops <- read.csv(pd_pops_file, header=TRUE)
mgrb_pops <- read.csv(mgrb_pops_file, header=TRUE)
all_pops <- rbind(pd_pops, mgrb_pops)
colnames(all_pops) <- c("POP", "ID")

## LRRK2 rs34637584 and GBA rs76763715 and rs421016 carriers
#idPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_MARCH_2020/joint_calling/tables_and_variants/gba_lrrk2/'
#gba_ids <- read.table(paste0(idPath, "gba_all_cases.txt"), stringsAsFactors=FALSE)
#lrrk2_ids <- read.table(paste0(idPath, "lrrk2_cases.txt"), stringsAsFactors=FALSE)

##-----------
## covariates
## sex, etc
pd_info <- read.table("~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/sample_info/ALL/pdseq_sample_info_all.txt", header=TRUE, stringsAsFactors=FALSE)
#inferred sex: 1=male; 2=female (134 discordant)
#snp_sex <- read.table('~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_MARCH_2020/joint_calling/tables_and_variants/QC/jc.sexcheck.tab', header=TRUE)
#snp_sex <- snp_sex[,c("IID", "SNPSEX")]
#colnames(snp_sex) <- c("sample_id", "snpsex")
#snp_sex$snpsex <- ifelse(snp_sex$snpsex=="1", "Male", ifelse(snp_sex$SNPSEX=="2", "Female", "NA"))
#snp_sex <- snp_sex[snp_sex$sample_id %in% pd_info$sample_id,] #pdseq cohort only
#s.tab <- merge(snp_sex, pd_info[,c("sample_id", "sex")], by="sample_id")

mgrb_info <- read.table('~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/sample_info/MGRB/MGRB_info.txt', header=TRUE, sep='\t', stringsAsFactors=FALSE)
mgrb_info <- mgrb_info[,c("sampleID", "AgeAtCollectionYears", "isFemale")]
colnames(mgrb_info) <- c("sample_id", "age", "sex")
mgrb_info$cohort<-"mgrb"
mgrb_info$sex <- ifelse(mgrb_info$sex=="1", "Female", "Male")
mgrb_info <- mgrb_info[mgrb_info$sample_id %in% mgrb_pops$ID,]
mgrb_info$diagnosis <- "healthy"

pd_mgrb_info <- rbind(pd_info[,c("sample_id", "cohort", "age", "sex", "diagnosis")], mgrb_info[,c("sample_id", "cohort", "age", "sex", "diagnosis")])
colnames(pd_mgrb_info)[colnames(pd_mgrb_info)=="sample_id"]<-"ID"
pd_mgrb_info <- pd_mgrb_info[pd_mgrb_info$ID!="BABGA",]
pd_mgrb_info$diagnosis[pd_mgrb_info$diagnosis!="healthy"]<-"PD"

## age at onset for cases; age at sample collection for controls
#ggpubr::ggdensity(pd_mgrb_info$age)
#ggpubr::ggqqplot(pd_mgrb_info$age)
#shapiro.test(pd_mgrb_info$age)
#t.test(age ~ diagnosis, pd_mgrb_info)
#wilcox.test(age ~ diagnosis, pd_mgrb_info, paired=FALSE)
## If the medians are similar U will be close to n1*n2/2 (where n is num samples in cases and controls): 29*50/2=725
## MW exact test to handle ties: uses permutation distribution to get exact values
#coin::wilcox_test(age ~ status, tab, distribution="exact")

##------------
## PCA with 1KG
princomp <- read.table("~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/sequencing/pca_mgrb_euro/jc_hapmap3.eigenvec", header=FALSE, sep=' ')
princomp <- princomp[,2:12]
colnames(princomp) <- c("ID", "PC1", "PC2", "PC3", "PC4", "PC5", "PC6", "PC7", "PC8", "PC9", "PC10")

## sanity check
tab<-merge(all_pops, princomp, by="ID")
table(tab$POP)

##------------
## depth per sample per site: all QC filtered variants (n=15655 snps/indels)
# all.gd <- read.table("~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_MARCH_2020/joint_calling/tables_and_variants/QC/with_hapmap/joint.gdepth", header=T, check.names=F, sep='\t')
# all.gd$'POS' <- paste(all.gd$CHROM, all.gd$POS, sep=":")
# all.gd[,c("CHROM", "GENE")]<-NULL
# all.gd[all.gd=="."] <- NA
# all.gd[-1] <- sapply(all.gd[-1], as.character)
# all.gd[-1] <- sapply(all.gd[-1], as.numeric)
# rownames(all.gd) <- all.gd$'POS'
# all.gd$'POS' <- NULL

## depth per individual across all QCd variants
#dp <- apply(all.gd, 2, mean, na.rm=TRUE)
#ind.depths <- data.frame(ID=names(dp), dp=dp)

## mean depth per sample
psc <- read.table("~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_MARCH_2020/joint_calling/tables_and_variants/QC/no_hapmap/joint.psc.stats.txt", header=TRUE, stringsAsFactors=FALSE)
psc <- psc[,c("sample", "average_depth")]
colnames(psc) <- c("ID", "depth")

## mean depth per gene:
#gene.depths <- aggregate(all.gd[,-1], by=list(all.gd$GENE), FUN=mean, na.rm=TRUE)
## depth per gene/per individual
#all.depths <- gene.depths
#rownames(all.depths) <- paste0(all.depths$Group.1, "_depth")
#all.depths$Group.1 <- NULL
#gene.depths <- data.frame(t(all.depths), check.names=FALSE)
#gene.depths$ID <- rownames(gene.depths)

##------------
## combine all covars to include
#covars.all <- merge(princomp, gene.depths, by="ID")
#covars.all <- princomp
covars.all <- pd_mgrb_info[,c("ID", "sex")]

##----------------
## variants MAF<=1%
var_type <- "nonsynon"
#var_type <- "nonsynon_fe"
#var_type <- "missense"
##var_type <- "missense_revel"
#var_type <- "vep_mod_high"
#var_type <- "synon"
#var_type <- "benign"
##var_type <- "lof"
##var_type <- "lof_missense_intolerant"
##var_type <- "lof_missense_ccrs90"
##----------------
## import genotypes
dat <- read.table(paste0(inPath, var_type, ".GT"), header=TRUE, check.names=FALSE)

## calc mean depth per ind across tested variants only
#gt.sites <- data.frame(POS=dat[,1])
#gt.sites <- tidyr::separate(data=gt.sites, col=POS, into = c("CHROM", "POS", "REF", "ALT"), sep = "\\:")
#gt.sites$POS <- paste(gt.sites$CHROM, gt.sites$POS, sep=":")
#gt.sites$POS[!gt.sites$POS %in% rownames(all.gd)]
#dp <- apply(all.gd[rownames(all.gd) %in% gt.sites$POS,], 2, mean, na.rm=TRUE)
#ind.depths <- data.frame(ID=names(dp), dp=dp)

## remove SNP info grom GT matrix
dat <- dat[,-1]

## exclude HapMap controls
ceu_ids <- as.character(all_pops[all_pops$POP=="CEU_CTRL","ID"])
dat <- dat[,!colnames(dat) %in% ceu_ids]

## exclude lrrk2/gba carriers (n=30)
#dat <- dat[,!colnames(dat) %in% c(lrrk2_ids[,1],  gba_ids[,1])]

##---------------------------------------
## SKATO by gene: no covariate adjustment
all.genes <- unique(dat$GENE)
tab <- data.frame(gene=all.genes)
tab$pval <- rep(NA, length(all.genes))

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
    
    obj <- SKAT_Null_Model(pheno ~ 1, out_type="D")
    
    ## recode missing GT as homozygous ref (ie. rather than impute):
    # geno[is.na(geno)] <- 0
    
    skatT <- SKAT(geno, obj, method="SKATO", kernel="linear.weighted", impute.method="fixed")
    #skatT <- SKAT(geno, obj, method="Burden", kernel="linear.weighted", impute.method="fixed")
    print(paste(gene, ":", skatT$p.value))
    tab[tab$gene==gene,]$pval <- skatT$p.value
}

tab <- tab[order(tab$pval),]
tab$p.bonf <- c(p.adjust(tab$pval, method="bonferroni"))
tab$p.by <- c(p.adjust(tab$pval, method="BY"))
tab$p.bh <- c(p.adjust(tab$pval, method="BH"))

tab[tab$p.bonf < 0.05,]
hist(tab$pval, col="slategray", main=paste("skato", var_type))

write.table(tab, file=paste0(outPath, "skato_", var_type, "_no_covars.txt"), row.names=FALSE, quote=FALSE, sep='\t')

##---------------------------------------
## SKATO by gene: with covariate adjustment
#covars.all <- psc
#covars.all <- pd_mgrb_info
#covars.all <- covars.all[!covars.all$ID %in% ceu_ids,]
#covars.all <- covars.all[,c("ID", "sex")]
covars.all$sex <- ifelse(covars.all$sex=="Male", 1, 
                         ifelse(covars.all$sex=="Female", 2, "NA"))
#covars.all <- princomp

## exclude samples with missing covariate info
dat <- dat[,colnames(dat) %in% c("GENE", covars.all$ID)]
dim(dat)

## exclude samples not in genotype matrix
covars.all <- covars.all[covars.all$ID %in% colnames(dat),]

## sanity check
length(unique(dat$GENE)) ## total unique genes in expression matrix
#length(colnames(covars.all[,-c(1:10)])) ## total genes with avg depth
#all(unique(dat$GENE) %in% gsub("_depth", "", colnames(covars.all))) ##all genes have depth info

all.genes <- unique(dat$GENE)
tab <- data.frame(gene=all.genes)
tab$pval <- rep(NA, length(all.genes))

for (i in 1:length(all.genes)) {
    
    gene <- as.character(all.genes[i])
    
    ## covariates to include
    #gind <- which(gsub("_depth", "", colnames(covars.all))==gene)
    #covars.gene <- data.frame(depth=covars.all[,gind], ID=covars.all$ID) #depth only
    #covars.gene <- covars.all[,c(1:11,gind)] #PCs + depth
    #covars.gene <- covars.all[,c(1:6)] #5 PCs only
    covars.gene <- covars.all
    
    ## genotype matrix
    dat.gene <- dat[dat$GENE==gene,]
    dat.gene$GENE <- NULL
    dat.gene <- data.frame(t(dat.gene))
    dat.gene$ID <- rownames(dat.gene)
    
    ## add population label and covariates
    covars.pop <- merge(covars.gene, all_pops, by="ID")
    rownames(covars.pop) <- covars.pop$ID
    covars.pop$ID <- NULL
    
    pheno <- ifelse(covars.pop$POP=="PD_CASE", 1, 0)
    covars.pop$POP <- NULL
    covars.pop <- as.matrix(covars.pop)
    
    ## sort genotype matrix ID to match covar/status ID
    dat.gene.sort <- dat.gene[order(match(dat.gene$ID, rownames(covars.pop))),]
    dat.gene.sort$ID <- NULL
    
    geno <- as.matrix(sapply(dat.gene.sort, as.numeric))
    rownames(geno) <- rownames(dat.gene.sort)
    
    if ( !all(rownames(geno)==rownames(covars.pop)) ) {
        stop("genotype matrix and covariate sample IDs do not match", call.=TRUE)
    }
    
    ## model parameters and residuals for dichotomous trait
    obj <- SKAT_Null_Model(pheno ~ covars.pop, out_type="D")
    
    ## geno=numeric genotype matrix; each row = individual and column = separate gene/snp
    skatT <- SKAT(geno, obj, method="SKATO", kernel="linear.weighted", impute.method="fixed")
    #skatT <- SKAT(geno, obj, method="Burden", kernel="linear.weighted", impute.method="fixed")
    print(paste(gene, ":", skatT$p.value))
    tab[tab$gene==gene,]$pval <- skatT$p.value
}

tab <- tab[order(tab$pval),]
tab$p.bonf <- c(p.adjust(tab$pval, method="bonferroni"))
tab$p.by <- c(p.adjust(tab$pval, method="BY"))
tab$p.bh <- c(p.adjust(tab$pval, method="BH"))

tab[tab$p.bonf < 0.05,]
hist(tab$pval, col="slategray", main=paste("skato", var_type))

#write.table(tab, file=paste0(outPath, "skato_", var_type, "_sex.txt"), row.names=FALSE, quote=FALSE, sep='\t')
#write.table(tab, file=paste0(outPath, "skato_", var_type, "_pcs_1_5.txt"), row.names=FALSE, quote=FALSE, sep='\t')

##-----------
warnings = names(as.vector(warnings()))
wardf <- data.frame(V1=paste("warning", 1:length(warnings), ':', sep=""), V2=warnings)
output = rbind(
    data.frame(
        V1=c("samples", "controls", "cases", paste("pval for rho=", skatT$param$rho, ":", sep=""), "test_p:"),
        V2=c(length(pheno), table(pheno)[[2]], table(pheno)[[1]], skatT$param$p.val.each, skatT$p.value)),
    wardf)

##----------
## QQ plots
o.pvals=tab$pval
e.pvals=ppoints(length(o.pvals))
estlambda <- round(QQperm::estlambda2(o.pvals, e.pvals, plot=FALSE)$estimate, 4)
estlambda_se <- QQperm::estlambda2(o.pvals, e.pvals, plot=FALSE)$se

## "robust" = line is fit through the first and third quartiles; default = standard norm (u=0,sd=1)
EnvStats::qqPlot(-log10(e.pvals), -log10(o.pvals), add.line=TRUE, qq.line.type="0-1", 
                 equal.axes=FALSE, points.col="black", line.col="red", 
                 xlab="Expected -log10(p)", ylab="Observed -log10(p)", main="")
text(max(-log10(e.pvals))-1, 1, bquote(~lambda==.(estlambda)), col="blue")

##-------------------
## power calculations
##https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4761288/
#https://rdrr.io/cran/SKAT/man/Power_Logistic.html
Power_Logistic_R(Haplotypes = NULL, SNP.Location = NULL, SubRegion.Length=-1,
                 Prevalence=0.01, Case.Prop=499/2571, 
                 Causal.Percent=5, Causal.MAF.Cutoff=0.01,
                 alpha =c(0.01,10^(-3),0.05/430), N.Sample.ALL = 500 * (1:10),
                 Weight.Param=c(1,25), N.Sim=100, OR.Type = "Log",
                 MaxOR=5, Negative.Percent=0, r.corr=0)
