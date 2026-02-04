
#' FDR adjustment for non-uniform p-values
#' This test is based on the discrete FDR correction described in the following paper:
#'
#'    Weghorn, Donate, and Shamil Sunyaev. "Bayesian inference of negative and positive selection in human cancers." 
#'    Nature genetics 49.12 (2017): 1785-1788.
#'    
#' Author(s): Dina Zielinski, Sumaiya Nazeen
#'
#' @param n_permutations: number of iterations to run
#' 
#' #' permute case/control status > cast > avg pval across all perms
#' simulate null p-value distribution
#' compare observed pval to mean pval across N simulations for modified FDR correction

args = commandArgs(trailingOnly=TRUE)
n_permutations <- as.integer(args[1])
var_type <- as.character(args[2])
#var_type <- "nonsynon"
#var_type <- "nonsynon_no_clinvar"
#var_type <- "nonsynon_fe"
#var_type <- "missense"
#var_type <- "lof"
#var_type <- "synon"
##-----------------------------
## output from  07_filterVars_cases_shared.sh: no singletons; no variants in controls only
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/cast_variants/'

## sample info
pd_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/pdseq_pops.csv"
mgrb_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/mgrb_pops.csv"

pd_pops <- read.csv(pd_pops_file, header=TRUE)
mgrb_pops <- read.csv(mgrb_pops_file, header=TRUE)
all_pops<-rbind(pd_pops, mgrb_pops)
colnames(all_pops) <- c("POP", "ID")

##----------------
## genotype matrix
dat <- read.table(paste0(inPath, var_type, ".GT"), header=TRUE, check.names=FALSE)
dat <- dat[,-2] ## exclude gene name

## exclude HapMap controls
ceu_ids <- as.character(all_pops[all_pops$POP=="CEU_CTRL","ID"])
dat <- dat[,!colnames(dat) %in% ceu_ids]

## PERMUTE CASE/CONTROL STATUS
n_subjects <- dim(dat[,-1])[2]

## convert sample IDs to case/control status
case_ctrl_status <- all_pops[all_pops$ID %in% colnames(dat[,-1]),]
case_ctrl_status$group <- ifelse(case_ctrl_status$POP=="PD_CASE", 1, 0)
n_cases=sum(case_ctrl_status$group)

## permute case/control status
all.perms <- matrix(ncol=n_subjects, nrow=n_permutations) #nrow=perm, col=samp
for (i in 1:n_permutations) {
    perm <- sample(case_ctrl_status$group, n_subjects, replace=FALSE)
    all.perms[i,] <- perm
}

#apply(all.perms, 1, function(x) { sum(x) })

##--------------
## permute case/control status to generate NULL distribution
cast_permutations <- matrix(nrow=nrow(dat), ncol=n_permutations)
rownames(cast_permutations) <- dat[,1]

for (n in 1:n_permutations) {
    
    pheno <- all.perms[n,] ## case/control status
    print(paste("permutation:", n))
    
    for (i in 1:nrow(dat)) {
        
        df <- dat[i,]
        var <- as.character(df[,"CHROM:POS:REF:ALT"])
        df$'CHROM:POS:REF:ALT' <- NULL
        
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
        geno[geno != 0] = 1 #convert allele count to binary: individuals with at least 1 variant
        
        props = table(pheno, geno)
        ft <- fisher.test(props, alternative="greater", conf.int=TRUE)
        
        cast_permutations[i,n] <- ft$p.value
    }
    
}

##----------------------
## output permuted pvals
tab <- as.data.frame(cast_permutations)
colnames(tab) <- paste0("N_", seq_along(1:n_permutations))
tab$var <- rownames(tab)
write.table(tab, file=paste0(inPath, "cast_", var_type, "_", n_permutations, "_sim.txt"), row.names=TRUE, quote=FALSE, sep='\t')

#tab$mean_pval <- apply(tab, 1, mean)
#tab <- arrange(tab, mean_pval)
