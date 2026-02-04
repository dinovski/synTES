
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
#' #' collapse variants by gene > permute case/control status > cast > avg pval across all perms
#' simulate null p-value distribution
#' compare observed pval to mean pval across N simulations for modified FDR correction

args = commandArgs(trailingOnly=TRUE)
n_permutations <- as.integer(args[1])
var_type <- as.character(args[2])

##-----------------------------
## output from  07_filterVars_cases_shared.sh: no singletons; no variants in controls only
inPath='/data2/dina/tmp/cast/genes/'

## sample info
pd_pops_file='/data2/dina/tmp/pdseq_pops.csv'
mgrb_pops_file='/data2/dina/tmp/mgrb_pops.csv'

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
dat <- dat[,-1] ## exclude snp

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

##--------------
## permute case/control status to generate NULL distribution
all.genes <- unique(dat$GENE)
cast_permutations <- matrix(nrow=length(all.genes), ncol=n_permutations)
rownames(cast_permutations) <- all.genes

for (n in 1:n_permutations) {
    
    pheno <- all.perms[n,] ## case/control status
    print(paste("permutation:", n))
    
    for (i in 1:length(all.genes)) {
        
        maf=0.02
        gene <- as.character(all.genes[i])
        
        df <- dat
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
            next    
        } else if (rare == 1) {
            geno.collapsed = rowSums(geno, na.rm = TRUE)
        } else {
            geno.collapsed = rowSums(geno[, MAFS < maf], na.rm = TRUE) #allele counts per sample for variants < MAF
        }
        
        geno.collapsed[geno.collapsed != 0] = 1 #convert allele count to binary: individuals with at least 1 variant
        
        props = table(pheno, geno.collapsed)
        ft <- fisher.test(props, alternative="greater", conf.int=TRUE, or)
        
        cast_permutations[i,n] <- ft$p.value
    }
    
}

## output permuted pvals
tab <- as.data.frame(cast_permutations)
colnames(tab) <- paste0("N_", seq_along(1:n_permutations))
tab$gene <- rownames(tab)
write.table(tab, file=paste0(inPath, "cast_", var_type, "_", n_permutations, "_sim.txt"), row.names=TRUE, quote=FALSE, sep='\t')

#tab$mean_pval <- apply(tab, 1, mean)
#tab <- arrange(tab, mean_pval)
