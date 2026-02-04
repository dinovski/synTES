#' FDR adjustment for non-uniform p-values
#' This test is based on the discrete FDR correction described in the following paper:
#'
#'    Weghorn, Donate, and Shamil Sunyaev. "Bayesian inference of negative and positive selection in human cancers." 
#'    Nature genetics 49.12 (2017): 1785-1788.
#'    
#' Author(s): Dina Zielinski, Sumaiya Nazeen
#'
#' @param n_permutations: number of iterations to run
#' @param var_type: variants class to test (eg. nonsynon)
#' 
#' permute carrier status > avg pval across all perms
#' simulate null p-value distribution
#' compare observed pval to mean pval across N simulations for modified FDR correction

args = commandArgs(trailingOnly=TRUE)
n_permutations <- as.integer(args[1])
var_type <- as.character(args[2])

##-----------------------------
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/gba_lrrk2/'

## sample info
pd_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/pdseq_pops.csv"
pd_pops <- read.csv(pd_pops_file, header=TRUE)

idPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_MARCH_2020/joint_calling/tables_and_variants/'

lrrk2_ids <- read.table(paste0(idPath, "lrrk2_cases.txt"), stringsAsFactors=FALSE)
test_gene <- "LRRK2"
carrier_ids <- lrrk2_ids[,1]
var_pos <- '12:40734202:G:A'

#gba_ids <- read.table(paste0(idPath, "gba_cases.txt"), stringsAsFactors=FALSE)
#test_gene <- "GBA"
#carrier_ids <- gba_ids[,1]
#var_pos <- '1:155205634:T:C'

## gene pd prefrontal cortex samples
pd_brain_ids <- read.table(paste0(idPath, "genepd_brains.txt"), stringsAsFactors=FALSE)
carrier_ids <- pd_brain_ids[,1]

#---------------------------
## variants MAF <1%
var_type <- "nonsynon"
#var_type <- "nonsynon_no_clinvar"
#var_type <- "nonsynon_fe"
#var_type <- "missense"
#var_type <- "lof"
#var_type <- "synon"
##----------------
## import genotypes
dat <- read.table(paste0(inPath, var_type, ".GT"), header=TRUE, check.names=FALSE)

## exclude lrrk2 or gba variant
dat <- dat[dat$`CHROM:POS:REF:ALT` != var_pos,]
## exclude lrrk2 or gba gene
#dat <- dat[dat$GENE != test_gene,]

## exclude all controls
case_ids <- as.character(pd_pops[pd_pops$POP=="PD_CASE","ID"])
keep_cols <- append(c("CHROM:POS:REF:ALT", "GENE"), case_ids)
dat <- dat[,colnames(dat) %in% keep_cols]

## keep only variants with AC>0 in carriers
ids.keep <- append(c("CHROM:POS:REF:ALT", "GENE"), carrier_ids)
dat.carriers <- dat[,colnames(dat) %in% ids.keep]

dat <- dat[which(rowSums(dat.carriers[,-c(1:2)], na.rm=TRUE) > 0),]

## PERMUTE CASE/CARRIER STATUS
n_subjects <- dim(dat[,-c(1:2)])[2]

## convert sample IDs to carrier status
case_status <- ifelse(colnames(dat[,-c(1:2)]) %in% carrier_ids, 1, 0)
n_carriers <- length(carrier_ids)

## permute case/control status
all.perms <- matrix(ncol=n_subjects, nrow=n_permutations) #nrow=perm, col=samp
for (i in 1:n_permutations) {
    perm <- sample(case_status, n_subjects, replace=FALSE)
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
        
        maf=0.02 ## variants already filtered to include MAF < 1% across cases/controls
        gene <- as.character(all.genes[i])
        
        df <- dat[,-1]
        df <- df[df$GENE==gene,]
        df$GENE <- NULL
        
        df <- data.frame(t(df)) ## genotype matrix: rows=samps; cols=variants
        
        ## missing genotype data is allowed but are ignored (ie no imputation)
        geno <- as.matrix(sapply(df, as.numeric))
        
        ## recode missing GT as homozygous ref
        #geno[is.na(geno)] <- 0
        
        ## CAST (fisher)
        N = nrow(geno) ## total samples
        MAFS = colSums(geno, na.rm = TRUE)/(2 * N) ## MAF for each variant
        
        rare = sum(MAFS < maf)
        if (rare == 0) {
            print(paste("No qualifying variants found in", gene))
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
        
        cast_permutations[i,n] <- ft$p.value
    }
    
}

##----------------------
## output permuted pvals
tab <- as.data.frame(cast_permutations)
colnames(tab) <- paste0("N_", seq_along(1:n_permutations))
tab$mean_pval <- apply(tab, 1, mean)
tab <- tab[order(tab$mean_pval, decreasing=FALSE),]
tab$gene <- rownames(tab)
write.table(tab, file=paste0(inPath, "cast_", var_type, "_genes_", test_gene, "_", n_permutations, "_sim.txt"), row.names=FALSE, quote=FALSE, sep='\t')
