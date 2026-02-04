source('~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/dina_scripts/optimal_trend_test.R')

## sample info
pd_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/pdseq_pops.csv"
mgrb_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/mgrb_pops.csv"

pd_pops <- read.csv(pd_pops_file, header=TRUE)
mgrb_pops <- read.csv(mgrb_pops_file, header=TRUE)
all_pops <- rbind(pd_pops, mgrb_pops)
colnames(all_pops) <- c("POP", "ID")

inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/shared_variants/' # AC>0 in cases and controls

## import genotype matrix
var_type="nonsynon"
dat <- read.table(paste0(inPath, var_type, ".GT"), header=TRUE, check.names=FALSE)

## exclude HapMap controls
ceu_ids <- as.character(all_pops[all_pops$POP=="CEU_CTRL","ID"])
dat <- dat[,!colnames(dat) %in% ceu_ids]

## keep only variants found in at least one case carrier
case_ids <- all_pops[all_pops$POP=="PD_CASE","ID"]
ids.keep <- append(c("CHROM:POS:REF:ALT", "GENE"), case_ids)
dat.carriers <- dat[,colnames(dat) %in% ids.keep]
dat <- dat[which(rowSums(dat.carriers[,-c(1:2)], na.rm=TRUE) > 0),]

gt_code<-c("0", "1", "2")
tt.vars <- NULL
tt.genes <- NULL
tt.vars <- NULL
tt.pvals <- NULL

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

    cases<-df[df$POP==1,]
    controls<-df[df$POP==0,]

    cases.tab <- data.frame(table(sapply(cases[,-1], as.numeric)))
    colnames(cases.tab) <- c("Var1", "cases")
    
    tab <- merge(cases.tab, data.frame(table(sapply(controls[,-1], as.numeric))), by="Var1", all=TRUE)
    colnames(tab) <- c("genotype", "cases", "controls")
    tab[is.na(tab)]<-0
    
    ott <- optimal.trend.test(case=as.vector(tab[,c("cases")]), 
                             control=as.vector(tab[,c("controls")]), 
                             RR=1.2, cv.RR=0.8)
    
    ft.genes <- append(tt.genes, gene)
    ft.vars <- append(tt.vars, var)
    ft.pvals <- append(tt.pvals, ott$Cochran.Armitage.Trend.Test)

}
