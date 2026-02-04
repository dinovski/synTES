library(SKAT)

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
#' #' collapse variants by gene > permute case/control status > SKATO > avg pval across all perms
#' simulate null p-value distribution
#' compare observed pval to mean pval across N simulations for modified FDR correction

args = commandArgs(trailingOnly=TRUE)
n_permutations <- as.integer(args[1])
var_type <- as.character(args[2])

##-----------------------------
## output from 07_filterVars_2.sh
inPath='/data2/dina/tmp/skato/'
outPath='/data2/dina/tmp/skato/'

## sample info
pd_pops_file="/data2/dina/tmp/pdseq_pops.csv"
mgrb_pops_file="/data2/dina/tmp/mgrb_pops.csv"

pd_pops <- read.csv(pd_pops_file, header=TRUE)
mgrb_pops <- read.csv(mgrb_pops_file, header=TRUE)
all_pops<-rbind(pd_pops, mgrb_pops)
colnames(all_pops) <- c("POP", "ID")

##----------------
## variants MAF <1%
#var_type <- "nonsynon"
#var_type <- "nonsynon_no_clinvar"
#var_type <- "nonsynon_fe"
#var_type <- "missense"
#var_type <- "lof"
#var_type <- "synon"
##----------------
## genotype matrix
dat <- read.table(paste0(inPath, var_type, ".GT"), header=TRUE, check.names=FALSE)
dat <- dat[,-1] ## remove SNP info

## exclude HapMap controls
ceu_ids <- as.character(all_pops[all_pops$POP=="CEU_CTRL","ID"])
dat <- dat[,!colnames(dat) %in% ceu_ids]

## PERMUTE CASE/CONTROL STATUS
n.subjects <- dim(dat[,-1])[2]

## convert sample IDs to case/control status
case_ctrl_status <- all_pops[all_pops$ID %in% colnames(dat[,-1]),]
case_ctrl_status$group <- ifelse(case_ctrl_status$POP=="PD_CASE", 1, 0)
n.cases=sum(case_ctrl_status$group)

## permute case/control status
all.perms <- matrix(ncol=n.subjects, nrow=n_permutations) #nrow=perm, col=samp
for (i in 1:n_permutations) {
    perm <- sample(case_ctrl_status$group, n.subjects, replace=FALSE)
    all.perms[i,] <- perm
}

#apply(all.perms, 1, function(x) { sum(x) })

##--------------
## SKATO permutation without covariate adjustment
all.genes <- unique(dat$GENE)
skato_permutations <- matrix(nrow=length(all.genes), ncol=n_permutations)
rownames(skato_permutations) <- all.genes

for (n in 1:n_permutations) {
    
    pheno <- all.perms[n,] ## case/control status
    print(paste("permutation:", n))
    
    for (i in 1:length(all.genes)) {
        gene <- as.character(all.genes[i])
        
        df <- dat[dat$GENE==gene,]
        df$GENE <- NULL
        df <- data.frame(t(df))
        geno <- as.matrix(df[,1]) #genotype matrix: rows=samples, columns=variants within ROI/gene
        
        obj <- SKAT_Null_Model(pheno ~ 1, out_type="D")
        skatT <- SKAT(geno, obj, method="SKATO", kernel="linear.weighted", impute.method="fixed")
        print(paste(gene, ":", skatT$p.value))
        
        skato_permutations[i,n] <- skatT$p.value
    }
    
}

##----------------------
## output permuted pvals
tab <- as.data.frame(skato_permutations)
colnames(tab) <- paste0("N_", seq_along(1:n_permutations))
tab$gene <- rownames(tab)
write.table(tab, file=paste0(inPath, "skato_", var_type, "_", n_permutations, "_sim.txt"), row.names=TRUE, quote=FALSE, sep='\t')

#tab$mean_pval <- apply(tab, 1, mean)
#tab <- arrange(tab, mean_pval)

## adjust pval for each gene
#pdseq_qadj.R
