
## nonuniform q adjustment
## null distribution generated from pdseq_skat_permute.R or pdseq_cast_permute.R

inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/shared_variants/skato/'
method="skato_"

#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/shared_variants/cast/'
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/cast_variants/'
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/gba_lrrk2/single_variant/'
#method="cast_"

#test_gene="GBA"
#test_gene="LRRK2"

##----------------
var_type <- "nonsynon"
#var_type <- "nonsynon_no_clinvar"
#var_type <- "nonsynon_fe"
#var_type <- "lof"
#var_type <- "missense"
#var_type <- "synon"
##----------------
n_permutations=10000

in_file = paste0(inPath, method, var_type, "_no_covars.txt") #skat
#in_file = paste0(inPath, method, var_type, "_genes.txt") #cast genes
#in_file = paste0(inPath, method, var_type, "_vars.txt") #cast variants

#in_file = paste0(inPath, method, var_type, "_vars_", test_gene, ".txt") #lrrk2/gba variants
#in_file = paste0(inPath, method, var_type, "_genes_", test_gene, ".txt") #lrrk2/gba genes
df <- read.table(in_file, header=TRUE) ## observed pvals

## simulated p-values
sim_file = paste0(inPath, gsub(".txt", "", basename(in_file)), "_", n_permutations, "_sim.txt")
tab <- read.table(sim_file, header=TRUE) ## permuted pvals

i = n_permutations+1
#tab[,i] ## gene names or chr:pos
tab$mean_pval <- apply(tab[,-i], 1, mean)

## combine empirical and simulated p-values
if (!nrow(df) == nrow(tab)){
    stop("number of genes/variants discordant in observed and permuted tables")
}

## gene or variant based
df.tab <- merge(df, tab[,c("gene", "mean_pval")], by="gene")
#df.tab <- merge(df, tab[,c("var", "mean_pval")], by="var")

df.tab <- df.tab[order(df.tab$pval),]
Ntests = dim(df)[1]
df_q <- rep(0,Ntests)
df_qadj <- rep(0,Ntests)

## adjust pval for each gene or variant
for (i in seq_along(1:Ntests)){
    obs_p <- df[i,"pval"]
    df_p <- df.tab[i,"mean_pval"]
    cump <- obs_p + sum(df_p[which(df_p<obs_p)]) ## sim pvals < observed p
    df_q[i] <- cump * Ntests/i
}

for(i in seq_along(1:Ntests)){
    df_qadj[i] = min(1, df_q[i:Ntests]) ## compute rank-ordered q-value
}

df.tab["qval"] <- df_q
df.tab["adj_pval"] <- df_qadj
df.tab <- df.tab[order(df.tab$adj_pval),]

df.tab$mean_pval <- NULL
df.tab$qval <- NULL
outfile_name <- gsub(".txt", "_qadj.txt", basename(in_file))

write.table(df.tab, paste0(inPath, outfile_name), quote=FALSE, row.names=FALSE, sep='\t')
