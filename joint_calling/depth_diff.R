## test if case-control status and coverage status are independent

## sample info
pd_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/pdseq_pops.csv"
mgrb_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/mgrb_pops.csv"

pd_pops <- read.csv(pd_pops_file, header=TRUE)
mgrb_pops <- read.csv(mgrb_pops_file, header=TRUE)

## depth per site
all.gd <- read.table("~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_MARCH_2020/joint_calling/tables_and_variants/QC/pd.gdepth", header=TRUE, check.names=FALSE)

all.gd[all.gd=="."]<-"NA"

## proportion of individuals with >10X coverage at each site
## pdseq
pd.prop <- all.gd[,colnames(all.gd) %in% pd_pops$ID]
pd.prop <- data.frame(chrom=all.gd$CHROM, pos=all.gd$POS, gene=all.gd$GENE,
                      prop_p=apply(pd.gd, 1, function(x) { sum(x >= 10) }),
                      tot_p=ncol(pd.gd))

## mgrb
mgrb.prop <- all.gd[,colnames(all.gd) %in% mgrb_pops$ID]
mgrb.prop <- data.frame(chrom=mgrb.gd$CHROM, pos=mgrb.gd$POS, gene=mgrb.gd$GENE,
                        prop_m=apply(mgrb.gd[,-c(1:3)], 1, function(x) { sum(x >= 10) }),
                        tot_m=ncol(mgrb.gd[,-c(1:3)]))

## combine: common sites only
pm.prop <- merge(pd.prop, mgrb.prop, by=c("chrom", "pos", "gene"))

## two-sided binomial test on number of samples covered at given site
## test for the equality of two binomial proportions
pvals <- NULL

for (i in 1:nrow(pm.prop)){
        my.counts <- matrix(c(pm.prop$prop_p[i], pm.prop$tot_p[i]-pm.prop$prop_p[i], pm.prop$prop_m[i], pm.prop$tot_m[i]-pm.prop$prop_m[i]), ncol=2, byrow=TRUE)
        #pval <- prop.test(my.counts, alternative = c("two.sided"), conf.level = 0.95)$p.value
        pval <- fisher.test(my.counts, alternative="two.sided", conf.int=T, or)$p.value
        pvals <- append(pvals, pval)
}

df <- data.frame(CHR=pm.prop$chrom, POS=pm.prop$pos, pval=pvals)
df <- df[which(df$pval<0.001),] ##sites to exclude

df$START<-df$POS-1

write.table(df[,c("CHR", "START", "POS")], file="~/Desktop/site.depth.exclude.bed", quote=FALSE, sep='\t', col.names=F, row.names=F)

## exclude sites significantly different (p < 0.001)

