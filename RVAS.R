library(AssotesteR)
library(SKAT)

## C-alpha test: 500 PD cases v. 2572 MGRB controls
## non-burden-based test: robust to the direction and magnitude of effect
## assumes counts follow a binomial distribution
## singletons provide no direct info about over-dispersion; can be pooled 
## into a single binomial count to be included i c-alpha test
## only informative if majority of singlton variants have effects in same dir

## 500 PD cases
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_JULY_2019/pdseq/tables_and_variants/individual_burden/'

## genotype matrix, all qual filtered variants
pd.gt <- read.table(paste0(inPath, "cases.gt"), header=TRUE, stringsAsFactors=FALSE)
pd.gt$CHROM <- paste0(pd.gt$CHROM, ":", pd.gt$POS)
pd.gt$POS <- NULL
names(pd.gt)[names(pd.gt) == "CHROM"] <- "SNP"

## all quality filtered variants per sample
burden <- read.table(paste0(inPath, "cases.nonsynonymous.samp_ids.non-neuro.txt"),
                        header=TRUE, stringsAsFactors = FALSE)

burden <- burden[burden$AC_pdseq > 1,] ## no singletons
burden <- burden[burden$CHROM != "X",] ## autosomes only
burden <- burden[nchar(burden$ALT)=='1',] ## SNPs only
burden <- burden[rowSums(burden[grep("AC_", colnames(burden))])/rowSums(burden[grep("AN_", colnames(burden))]) < 0.01,] ## maf<1%
burden <- burden[burden$GL=="PTPRR",] ## gene of interest

burden <- burden[,c("CHROM", "POS", "REF", "ALT", "GT", "SAMPLE")]
burden$GT[burden$GT=="0/1"]<-"1"
burden$GT[burden$GT=="1/1"]<-"2"

names(burden)[names(burden) == "GT"] <- "GT_cases"
names(burden)[names(burden) == "SAMPLE"] <- "ID_cases"
pd.count<-burden

#pd.count<-paste0(pd.count$CHR, ":", pd.count$POS, ":", pd.count$REF, ":", pd.count$ALT)
pd.count <- pd.count[,c("CHROM", "POS", "GT_cases")]
pd.count$CHROM<-paste0(pd.count$CHR, ":", pd.count$POS)
pd.count$POS<-NULL
names(pd.count)[names(pd.count) == "CHROM"] <- "SNP"

## sum genotype counts
#pd.count <- table(pd.count[,c("GT_cases", "SNP")])
#pd.df <- data.frame(SNP=rownames(data.frame(pd.count[1,])), counts_cases=pd.count[1,])

## genotype matrix of non-synonmous, biallelic SNPs MAF<1%
length(unique(pd.count$SNP))
pd.gt <- pd.gt[pd.gt$SNP %in% unique(pd.count$SNP),]

##------------------
## MGRB
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_JULY_2019/mgrb/individual_burden/'

## genotype matrix, all qual filtered variants
ctrl.gt <- read.table(paste0(inPath, "mgrb.gt"), header=TRUE, stringsAsFactors=FALSE)
ctrl.gt$CHROM <- paste0(ctrl.gt$CHROM, ":", ctrl.gt$POS)
ctrl.gt$POS <- NULL
names(ctrl.gt)[names(ctrl.gt) == "CHROM"] <- "SNP"

## all qual filtered variants per samp
burden <- read.table(paste0(inPath, "mgrb.nonsynonymous.samp_ids.txt"),
                        header=TRUE, stringsAsFactors = FALSE)

burden <- burden[burden$AC_mgrb > 1,] ## no singletons
burden <- burden[burden$CHROM != "X",] ## autosomes only
burden <- burden[nchar(burden$ALT)=='1',] ## SNPs only
burden <- burden[rowSums(burden[grep("AC_", colnames(burden))])/rowSums(burden[grep("AN_", colnames(burden))]) < 0.01,] ## maf<1%
burden <- burden[burden$GL=="PTPRR",] ## gene of interest

burden <- burden[,c("CHROM", "POS", "REF", "ALT", "GT")]
burden$GT[burden$GT=="0/1"]<-"1"
burden$GT[burden$GT=="1/1"]<-"2"

names(burden)[names(burden) == "GT"] <- "GT_ctrls"
ctrl.count<-burden

#ctrl.count<-paste0(ctrl.count$CHR, ":", ctrl.count$POS, ":", ctrl.count$REF, ":", ctrl.count$ALT)
ctrl.count <- ctrl.count[,c("CHROM", "POS", "GT_ctrls")]
ctrl.count$CHROM<-paste0(ctrl.count$CHR, ":", ctrl.count$POS)
ctrl.count$POS<-NULL
names(ctrl.count)[names(ctrl.count) == "CHROM"] <- "SNP"

## sum genotype counts
#ctrl.count <- table(ctrl.count[,c("GT_cases", "SNP")])
#ctrl.df <- data.frame(SNP=rownames(data.frame(ctrl.count[1,])), counts_cases=ctrl.count[1,])

## genotype matrix of non-synonmous, biallelic SNPs MAF<1%
length(unique(ctrl.count$SNP))
#ctrl.gt <- ctrl.gt[ctrl.gt$SNP %in% unique(pd.count$SNP),]
ctrl.gt <- ctrl.gt[ctrl.gt$SNP %in% unique(ctrl.count$SNP),]

##----------------
## combine cases and controls:
## sum counts
#all.gt <- merge(pd.df, ctrl.df, by=c("SNP"))

## ind genotype matrix
gt.mat <- merge(pd.gt, ctrl.gt, by="SNP", all=TRUE)

rownames(gt.mat)<-gt.mat$SNP
gt.mat$SNP<-NULL
gt.mat[gt.mat=="./."]<-NA
gt.mat[gt.mat=="0/0"]<-0
gt.mat[gt.mat=="0/1"]<-1
gt.mat[gt.mat=="1/1"]<-2

## phenotype status: 0=controls, 1=cases. no missing allowed
pheno = c(rep(1, 500), rep(0, 2572))

##--------------
## C-alpha Test

## y=numeric vector with phenotype status: 0=controls, 1=cases. no missing allowed
## x=numeric matrix or data frame with genotype data coded as 0, 1, 2. missing allowed

set.seed(123)

# apply CALPHA with 500 permutations
pd.ctrl.calpha = CALPHA(pheno, t(gt.mat), perm=500)

pd.ctrl.skat = SKAT(pheno, t(gt.mat), perm=50)

## CAST

## SKAT-O
