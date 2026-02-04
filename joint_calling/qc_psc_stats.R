## per sample counts
library(ggplot2)
library(ggpubr)

inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_2021/tables_and_variants/QC/'
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_2020/tables_and_variants/QC/no_hapmap/'

outPath=inPath

pd_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/pdseq_pops.csv"
mgrb_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/mgrb_pops.csv"

pd_pops <- read.csv(pd_pops_file, header=TRUE)
mgrb_pops <- read.csv(mgrb_pops_file, header=TRUE)
all_pops<-rbind(pd_pops, mgrb_pops)
colnames(all_pops)<-c("POP", "sample")

cases_ids <- as.character(all_pops[all_pops$POP=="PD_CASE","sample"])
mgrb_ids <- as.character(all_pops[all_pops$POP=="MGRB","sample"])

se <- function(x, na.rm=FALSE) {
    if (na.rm) x <- na.omit(x)
    sqrt(var(x)/length(x))
}

##-----------
## data output from 03_stats*sh (either no singletons or shared)
## individual sample stats
psc <- read.table(paste0(inPath, "joint.psc.stats.txt"), header=TRUE, stringsAsFactors=FALSE) ## all QC filtered SNVs
psc <- read.table(paste0(inPath, "joint.psc.stats.nonsynon.txt"), header=TRUE, stringsAsFactors=FALSE)
psc <- read.table(paste0(inPath, "joint.psc.stats.missense.txt"), header=TRUE, stringsAsFactors=FALSE)
#psc <- read.table(paste0(inPath, "joint.psc.stats.damaging.txt"), header=TRUE, stringsAsFactors=FALSE)
#psc <- read.table(paste0(inPath, "joint.psc.stats.vep_high.txt"), header=TRUE, stringsAsFactors=FALSE)
psc <- read.table(paste0(inPath, "joint.psc.stats.synon.txt"), header=TRUE, stringsAsFactors=FALSE)
psc <- read.table(paste0(inPath, "joint.psc.stats.benign.txt"), header=TRUE, stringsAsFactors=FALSE)
#psc <- read.table(paste0(inPath, "joint.psc.stats.vep_low.txt"), header=TRUE, stringsAsFactors=FALSE)

## allele frequency
af <- read.table(paste0(inPath, "joint.af.stats.txt"), header=TRUE, stringsAsFactors=FALSE)
## depth
dp <- read.table(paste0(inPath, "joint.dp.stats.txt"), header=TRUE, stringsAsFactors=FALSE)
## quality
qual <- read.table(paste0(inPath, "joint.qual.stats.txt"), header=TRUE, stringsAsFactors=FALSE)
##-------
## cases only:
#dp_cases <- read.table(paste0(inPath, "cases.dp.stats.txt"), header=TRUE, stringsAsFactors=FALSE)
#qual_cases <- read.table(paste0(inPath, "cases.qual.stats.txt"), header=TRUE, stringsAsFactors=FALSE)
##-------
## MGRB only:
#dp_mgrb <- read.table(paste0(inPath, "mgrb.dp.stats.txt"), header=TRUE, stringsAsFactors=FALSE)
#qual_mgrb <- read.table(paste0(inPath, "mgrb.qual.stats.txt"), header=TRUE, stringsAsFactors=FALSE)
##-------------------

psc$TSTV <- psc$nTransitions/psc$nTransversions
psc.ids <- merge(psc, all_pops, by="sample", all.x=TRUE)
psc.ids$POP <- factor(psc.ids$POP)
psc.ids$het_hom_alt_ratio <- psc.ids$nHets/psc.ids$nNonRefHom
psc.ids$snv_count <- 2*psc.ids$nNonRefHom + psc.ids$nHets
psc.ids$hap_count <- psc.ids$nNonRefHom + 2*psc.ids$nHets

#my_cols=c("blue3", "springgreen", "paleturquoise")
my_cols=c("paleturquoise", "dodgerblue", "slategray")
#my_cols=c("slategray", "dodgerblue")

## box or density plot: avergae depth per individual
ggplot(psc.ids, aes(x=average_depth, y=POP, color=POP, fill=POP)) + 
    geom_violin() +
    #geom_density(alpha=0.1) +
    #geom_boxplot() +
    xlab("mean depth") + ylab("") +
    scale_color_manual(values=rev(my_cols)) +
    scale_fill_manual(values=rev(my_cols)) +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          legend.title=element_blank(),
          axis.text.x=element_text(face="bold", size=14, angle=0),
          axis.text.y=element_blank(),
          axis.title.x=element_text(size=14, margin=margin(t=15)), 
          axis.title.y=element_blank(), 
          panel.border=element_rect(colour="black", fill=NA, size=1))

ggplot(psc.ids, aes(x=sample, y=average_depth), col="dodgerblue") + 
    geom_point(fill="") +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.title=element_blank(),
          axis.text.x=element_blank(),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=14, margin=margin(t=15)), 
          axis.title.y=element_blank(), 
          panel.border=element_rect(colour="black", fill=NA, size=1))

##-----------------------
## SNVs per individual (2*nNonRefHom + nHets)
hist(psc.ids[psc.ids$POP=="PD_CASE","snv_count"], main="")
hist(psc.ids[psc.ids$POP=="CEU_CTRL","snv_count"], main="")
hist(psc.ids[psc.ids$POP=="MGRB","snv_count"], main="")

ggdensity(psc.ids[psc.ids$POP=="PD_CASE","snv_count"])
ggdensity(psc.ids[psc.ids$POP=="MGRB","snv_count"])

ggqqplot(psc.ids[psc.ids$POP=="PD_CASE","snv_count"])
ggqqplot(psc.ids[psc.ids$POP=="MGRB","snv_count"])

shapiro.test(psc.ids[psc.ids$POP=="PD_CASE","snv_count"])
shapiro.test(psc.ids[psc.ids$POP=="MGRB","snv_count"])

## cases and ceu are normally distributed; mgrb are not: wilcox
ggplot(psc.ids, aes(x=POP, y=snv_count, fill=POP)) +
    geom_boxplot() +
    xlab("") + ylab("SNVs per individual") +
    scale_fill_manual(values=my_cols) +
    stat_compare_means(aes(group = POP), method="kruskal.test", method.args=list(alternative = "two.sided")) +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), 
          panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.position="none",
          axis.text.x=element_text(face="bold", size=12, angle=0),
          axis.text.y=element_text(face="bold", size=12, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "snv_count_boxplot_all.pdf"), width=7, height=5, device="pdf") 

ggplot(psc.ids[psc.ids$POP!="CEU_CTRL",], aes(x=POP, y=snv_count, fill=POP)) +
    geom_boxplot() +
    xlab("") + ylab("SNVs per individual") +
    scale_fill_manual(values=rev(my_cols[2:3])) +
    stat_compare_means(aes(group = POP), method="wilcox.test", method.args=list(alternative = "two.sided")) +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.position="none",
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "snv_count_boxplot_cases_mgrb.pdf"), width=7, height=5, device="pdf") 

ggplot(psc.ids[psc.ids$POP!="MGRB",], aes(x=POP, y=snv_count, fill=POP)) +
    geom_boxplot() +
    xlab("") + ylab("SNVs per individual") +
    scale_fill_manual(values=my_cols[1:2]) +
    stat_compare_means(aes(group = POP), method="wilcox.test", method.args=list(alternative = "two.sided")) +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.position="none",
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "snv_count_boxplot_cases_hapmap.pdf"), width=7, height=5, device="pdf") 

ggplot(psc.ids[psc.ids$POP!="PD_CASE",], aes(x=POP, y=snv_count, fill=POP)) +
    geom_boxplot() +
    xlab("") + ylab("SNVs per individual") +
    scale_fill_manual(values=my_cols[-2]) +
    stat_compare_means(aes(group = POP), method="wilcox.test", method.args=list(alternative = "two.sided")) +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.position="none",
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "snv_count_boxplot_hapmap_mgrb.pdf"), width=7, height=5, device="pdf") 

wilcox.test(psc.ids[psc.ids$POP=="PD_CASE","snv_count"], psc.ids[psc.ids$POP=="MGRB","snv_count"])
wilcox.test(psc.ids[psc.ids$POP=="PD_CASE","snv_count"], psc.ids[psc.ids$POP=="CEU_CTRL","snv_count"])
wilcox.test(psc.ids[psc.ids$POP=="MGRB","snv_count"], psc.ids[psc.ids$POP=="CEU_CTRL","snv_count"])

## density plot
ggplot(psc.ids, aes(x=snv_count, color=POP, fill=POP)) + 
    geom_density(alpha=0.1) +
    xlab("# SNVs") + ylab("density") +
    scale_color_manual(values=rev(my_cols)) +
    scale_fill_manual(values=rev(my_cols)) +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.title=element_blank(),
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "snv_density_all.pdf"), width=7, height=5, device="pdf") 

ggplot(data=psc.ids[psc.ids$POP!="CEU_CTRL",], aes(x=snv_count, fill=POP, color=POP)) + 
    geom_density(alpha=0.3) +
    xlab("# SNVs") + ylab("density") +
    scale_color_manual(values=rev(my_cols[1:2])) +
    scale_fill_manual(values=rev(my_cols[1:2])) +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.title=element_blank(),
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "snv_density_cases_mgrb.pdf"), width=7, height=5, device="pdf") 

ggplot(data=psc.ids[psc.ids$POP!="MGRB",], aes(x=snv_count, fill=POP, color=POP)) + 
    geom_density(alpha=0.3) +
    xlab("# SNVs") + ylab("density") +
    scale_color_manual(values=rev(my_cols[2:3])) +
    scale_fill_manual(values=rev(my_cols[2:3])) +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.title=element_blank(),
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "snv_density_cases_hapmap.pdf"), width=7, height=5, device="pdf") 

ggplot(data=psc.ids[psc.ids$POP!="PD_CASE",], aes(x=snv_count, fill=POP, color=POP)) + 
    geom_density(alpha=0.3) +
    xlab("# SNVs") + ylab("density") +
    scale_color_manual(values=rev(my_cols[-2])) +
    scale_fill_manual(values=rev(my_cols[-2])) +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.title=element_blank(),
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "snv_density_mgrb_hapmap.pdf"), width=7, height=5, device="pdf") 

## TSTV ratio
#psc.ids<-psc.ids[!psc.ids$sample %in% mgrb_pops$ID,] ## cases only
tt <- psc.ids[,c("sample", "TSTV", "POP")]

psc <- read.table(paste0(inPath, "joint.psc.stats.damaging.txt"), header=TRUE, stringsAsFactors=FALSE)
mu=mean(tt$TSTV)
sd=sd(tt$TSTV)

hist(tt$TSTV)
abline(v=mu, col="red")

tt[tt$TSTV>mu+3*sd | tt$TSTV<mu-3*sd,]

tt <- tt[order(tt$POP),]
tt$order <- c(1:length(tt$POP))
tt$sample <- factor(tt$sample, levels=tt$sample)

ggplot(tt, aes(x=reorder(sample, order), y=TSTV)) + ylim(2,6) +
    geom_point(aes(fill=POP), pch=21, colour="azure4", size=3, alpha=0.7) +
    xlab("sample") + ylab("Ts/Tv") +
    scale_fill_manual(values=rev(my_cols)) +
    geom_hline(yintercept=mu, linetype="dashed", col="firebrick") +
    geom_hline(yintercept=mu+3*sd, linetype="dashed", col="gray") +
    geom_hline(yintercept=mu-3*sd, linetype="dashed", col="gray") +
    theme(panel.grid.major=element_blank(), 
          panel.grid.minor=element_blank(),
          panel.background=element_blank(), 
          axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.title=element_blank(),
          axis.text.x=element_blank(),
          axis.text.y=element_text(face="bold", size=12, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "ts_tv_all.pdf"), width=7, height=5, device="pdf") 

ggplot(tt, aes(x=POP, y=TSTV, fill=POP)) +
    geom_boxplot() + 
    #stat_boxplot(geom='errorbar') +
    xlab("") + ylab("Ts/Tv") +
    scale_fill_manual(values=rev(my_cols)) +
    #stat_compare_means(aes(group = POP), method="kruskal.test", 
    #                   method.args=list(alternative = "two.sided")) +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.position="none",
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "ts_tv_all_boxplot.pdf"), width=7, height=5, device="pdf") 

ggplot(tt[tt$POP!="CEU_CTRL",], aes(x=POP, y=TSTV, fill=POP)) +
    geom_boxplot() + theme_minimal() +
    xlab("") + ylab("Ts/Tv") +
    scale_fill_manual(values=rev(my_cols[1:2])) +
    stat_compare_means(aes(group = POP), method="wilcox.test", method.args=list(alternative = "two.sided")) +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.position="none",
          axis.text.x=element_text(color="black", size=12, angle=0),
          axis.text.y=element_text(color="black", size=12, angle=0),
          axis.title.x=element_text(color="black", size=14, margin=margin(t=15)), 
          axis.title.y=element_text(color="black", size=14, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "ts_tv_cases_mgrb_boxplot.pdf"), width=7, height=5, device="pdf") 

wilcox.test(psc.ids[psc.ids$POP=="PD_CASE","TSTV"], psc.ids[psc.ids$POP=="MGRB","TSTV"])
wilcox.test(psc.ids[psc.ids$POP=="PD_CASE","TSTV"], psc.ids[psc.ids$POP=="CEU_CTRL","TSTV"])
wilcox.test(psc.ids[psc.ids$POP=="MGRB","TSTV"], psc.ids[psc.ids$POP=="CEU_CTRL","TSTV"])

##-----------
## (het/nonref-hom) ratio
## heterozygosity ratio: heterozygous sites in an individual divided by the number of nonreference homozygous sites
## is strongly affected by the degree of genetic admixture of the population and varies across human populations (10.1534/genetics.116.189936)

ggdensity(psc.ids[psc.ids$POP=="PD_CASE","het_hom_alt_ratio"])
ggdensity(psc.ids[psc.ids$POP=="MGRB","het_hom_alt_ratio"])

ggqqplot(psc.ids[psc.ids$POP=="PD_CASE","het_hom_alt_ratio"])
ggqqplot(psc.ids[psc.ids$POP=="MGRB","het_hom_alt_ratio"])

shapiro.test(psc.ids[psc.ids$POP=="PD_CASE","het_hom_alt_ratio"])
shapiro.test(psc.ids[psc.ids$POP=="MGRB","het_hom_alt_ratio"])

hist(psc.ids$het_hom_alt_ratio)
mu=mean(psc.ids$het_hom_alt_ratio)
sd=sd(psc.ids$het_hom_alt_ratio)

## mean/sd by group
mu_group <- plyr::ddply(tt, "POP", summarise, grp.mean=mean(TSTV))
sd_group <- plyr::ddply(tt, "POP", summarise, grp.sd=sd(TSTV))
se_group <- plyr::ddply(tt, "POP", summarise, grp.se=se(TSTV))

## SD from mean
psc.ids[psc.ids$het_hom_alt_ratio>mu+3*sd | psc.ids$het_hom_alt_ratio<mu-3*sd,c("sample", "het_hom_alt_ratio")]
psc.ids[psc.ids$het_hom_alt_ratio>mu+5*sd | psc.ids$het_hom_alt_ratio<mu-5*sd,c("sample", "het_hom_alt_ratio")]

psc.ids <- psc.ids[order(psc.ids$POP),]
psc.ids$sample <- factor(psc.ids$sample, levels=psc.ids$sample)

ggplot(psc.ids, aes(x=order(sample, POP), y=het_hom_alt_ratio)) + ylim(0.5,3) + 
    xlab("sample") + ylab("het/hom_alt") +
    scale_fill_manual(values=rev(my_cols)) +
    geom_point(aes(fill=POP), pch=21, colour="azure4", size=3, alpha=0.7) +
    geom_hline(yintercept=mu, linetype="dashed", col="firebrick") +
    geom_hline(yintercept=mu+3*sd, linetype="dashed", col="gray") +
    geom_hline(yintercept=mu-3*sd, linetype="dashed", col="gray") +
    theme(panel.grid.major=element_blank(), 
          panel.grid.minor=element_blank(),
          panel.background=element_blank(), 
          axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12), 
          axis.text.x=element_blank(),
          axis.title.x=element_text(size=12), 
          axis.title.y=element_text(size=12), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "het_hom_alt_all.pdf"), width=7, height=5, device="pdf")

ggplot(psc.ids, aes(x=POP, y=het_hom_alt_ratio, fill=POP)) +
    geom_boxplot() + xlab("") + ylab("het/hom_alt") +
    scale_fill_manual(values=rev(my_cols)) +
    #stat_compare_means(aes(group = POP), method="kruskal.test", method.args=list(alternative = "two.sided")) +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.position="none",
          axis.text.x=element_text(face="bold", size=12, angle=0),
          axis.text.y=element_text(face="bold", size=12, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "het_hom_alt_all_boxplot.pdf"), width=7, height=5, device="pdf") 

ggplot(psc.ids[psc.ids$POP!="CEU_CTRL",], aes(x=POP, y=het_hom_alt_ratio, fill=POP)) +
    geom_boxplot() + xlab("") + ylab("het/hom alt") +
    scale_fill_manual(values=rev(my_cols[1:2])) +
    #stat_compare_means(aes(group = POP), method="wilcox.test", method.args=list(alternative = "two.sided")) +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), 
          panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.position="none",
          axis.text.x=element_text(color="black", size=12, angle=0),
          axis.text.y=element_text(color="black", size=12, angle=0),
          axis.title.x=element_text(color="black", size=14, margin=margin(t=15)), 
          axis.title.y=element_text(color="black", size=14, margin=margin(r=15)), 
          panel.border=element_rect(color="black", fill=NA, size=1))
ggsave(paste0(outPath, "het_hom_alt_cases_mgrb_boxplot.pdf"), width=7, height=5, device="pdf") 

wilcox.test(psc.ids[psc.ids$POP=="PD_CASE","het_hom_alt_ratio"], psc.ids[psc.ids$POP=="MGRB","het_hom_alt_ratio"])
wilcox.test(psc.ids[psc.ids$POP=="PD_CASE","het_hom_alt_ratio"], psc.ids[psc.ids$POP=="CEU_CTRL","het_hom_alt_ratio"])
wilcox.test(psc.ids[psc.ids$POP=="MGRB","het_hom_alt_ratio"], psc.ids[psc.ids$POP=="CEU_CTRL","het_hom_alt_ratio"])

##-------------
## singletons (excluded from analysis) per sample
my_cols=c("paleturquoise", "dodgerblue", "slategray")
psc.single <- read.table(paste0(inPath, "joint.psc.singleton.stats.txt"), header=TRUE, stringsAsFactors=FALSE)
psc.single.ids <- merge(psc.single, all_pops, by="sample", all.x=TRUE)
psc.single.ids$POP <- factor(psc.single.ids$POP)

ggdensity(psc.single.ids[psc.single.ids$POP=="PD_CASE","nSingletons"])
ggdensity(psc.single.ids[psc.single.ids$POP=="MGRB","nSingletons"])

ggqqplot(psc.single.ids[psc.single.ids$POP=="PD_CASE","nSingletons"])
ggqqplot(psc.single.ids[psc.single.ids$POP=="MGRB","nSingletons"])

shapiro.test(psc.single.ids[psc.single.ids$POP=="PD_CASE","nSingletons"])
shapiro.test(psc.single.ids[psc.single.ids$POP=="MGRB","nSingletons"])

ggplot(psc.single.ids[psc.single.ids$POP!="CEU_CTRL",], aes(x=POP, y=nSingletons, fill=POP)) + 
    geom_boxplot(outlier.size=1, outlier.shape=21, outlier.fill="whitesmoke") +
    #geom_violin() + stat_summary(fun=mean, geom="point", shape=19, size=2, color="whitesmoke") +
    #geom_violin() + geom_boxplot() +
    xlab("") + ylab("nSingeltons") +
    scale_color_manual(values=rev(my_cols)) + scale_fill_manual(values=my_cols) +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=14),
          legend.title=element_blank(), legend.position="none",
          axis.text.x=element_text(face="bold", size=14, angle=0),
          axis.text.y=element_text(size=14, margin=margin(t=15)),
          axis.title.x=element_text(size=14, margin=margin(t=15)), 
          axis.title.y=element_text(size=16, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "singletons_boxplot.pdf"), width=7, height=5, device="pdf")

## density plots
mu <- plyr::ddply(psc.single.ids, "POP", summarise, grp.mean=mean(nSingletons))

ggplot(psc.single.ids, aes(x=nSingletons, fill=POP, color=POP)) + geom_density(alpha=0.2) +
    geom_vline(data=mu, aes(xintercept=grp.mean, color=POP), linetype="dashed") +
    xlab("total singletons") +
    scale_color_npg() + scale_fill_npg() +
    theme(legend.position="right", legend.title=element_blank(),
          panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=14, margin=margin(t=15)), 
          axis.title.y=element_text(size=14, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))

##------------
## hap count
hist(psc.ids$hap_count)
mu=mean(psc.ids$hap_count)
sd=sd(psc.ids$hap_count)

ggplot(psc.ids, aes(x=sample, y=hap_count)) + ylim(400,1000) + 
    xlab("sample") + ylab("hom_alt + 2*het") +
    scale_fill_manual(values=c("paleturquoise", "springgreen", "blue3")) +
    geom_point(aes(fill=POP), pch=21, colour="azure4", size=3, alpha=0.7) +
    geom_hline(yintercept=mu, linetype="dashed", col="firebrick") +
    geom_hline(yintercept=mu+3*sd, linetype="dashed", col="gray") +
    geom_hline(yintercept=mu-3*sd, linetype="dashed", col="gray") +
    theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12), 
          axis.text.x=element_blank(),
          axis.title.x=element_text(size=12), 
          axis.title.y=element_text(size=12), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "hap_count_all.pdf"), width=7, height=5, device="pdf") 

## potential outliers
psc.ids[psc.ids$hap_count>800 |psc.ids$hap_count<600,"sample"]

ggplot(psc.ids, aes(x=POP, y=hap_count, fill=POP)) +
    geom_boxplot() + theme_minimal() +
    xlab("") + ylab("SNVs per individual (hom_alt + 2*het)") +
    scale_fill_manual(values=c("paleturquoise", "springgreen", "blue3")) +
    stat_compare_means(aes(group = POP), method="kruskal.test",method.args=list(alternative = "two.sided"))
ggsave(paste0(outPath, "hap_count_boxplot.pdf"), width=7, height=5, device="pdf") 

## density plot
dat <- psc.ids
dat <- dat[dat$POP!="CEU_CTRL",]
dat <- dat[,c("sample", "POP", "hap_count")]

#num_bins<-max(sort(unique(dat$snv_count)))

ggplot(dat, aes(x=hap_count, fill=POP)) + geom_density(alpha=0.5) +
    xlab("# SNVs") + ylab("density") +
    scale_fill_manual(values=c("springgreen", "blue3")) +
    theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12), 
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=12), 
          axis.title.y=element_text(size=12), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "hap_density.pdf"), width=7, height=5, device="pdf") 

## quality scores by site
qual_cases$fractionSNPs<-qual_cases$nSNPs/sum(qual_cases$nSNPs)
qual_mgrb$fractionSNPs<-qual_mgrb$nSNPs/sum(qual_mgrb$nSNPs)

ggplot(qual_cases, aes(x=QUAL, y=fractionSNPs)) + geom_line(color="springgreen") +
    geom_line(data=qual_mgrb, color="blue3") +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.title=element_blank(),
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
#ggsave(paste0(outPath, "site_qual_cases_mgrb.pdf"), width=7, height=5, device="pdf") 

##------------------------------------------
## Depth stats: per sample, site, gene
##------------------------------------------

##-----------------------
## Mean depth per sample
ggdensity(psc.ids[psc.ids$POP=="PD_CASE","average_depth"])
ggdensity(psc.ids[psc.ids$POP=="MGRB","average_depth"])

ggqqplot(psc.ids[psc.ids$POP=="PD_CASE","average_depth"])
ggqqplot(psc.ids[psc.ids$POP=="MGRB","average_depth"])

shapiro.test(psc.ids[psc.ids$POP=="PD_CASE","average_depth"])
shapiro.test(psc.ids[psc.ids$POP=="MGRB","average_depth"])

ggplot(psc.ids, aes(x=reorder(sample, average_depth, order=TRUE), y=average_depth)) +
    xlab("sample") + ylab("Avg. depth") +
    scale_fill_manual(values=rev(my_cols)) +
    geom_point(aes(fill=POP), pch=21, colour="azure4", size=3, alpha=0.7)

## density plot
ggplot(psc.ids, aes(x=average_depth, color=POP, fill=POP)) + 
    geom_density(alpha=0.1) +
    xlab("mean depth per sample") + ylab("density") +
    geom_vline(aes(xintercept=median(psc.ids$'average_depth')), color="firebrick", linetype="dashed", size=0.5) +
    geom_vline(aes(xintercept=median(psc.ids[psc.ids$'POP'=="PD_CASE","average_depth"])), color="dodgerblue", linetype="dashed", size=0.5) +
    geom_vline(aes(xintercept=median(psc.ids[psc.ids$'POP'=="MGRB","average_depth"])), color="slategray", linetype="dashed", size=0.5) +
    scale_color_manual(values=rev(my_cols)) +
    scale_fill_manual(values=rev(my_cols)) +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.title=element_blank(),
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))

## density histogram
ggplot() +
    geom_histogram(data=psc.ids, aes(x=average_depth, y=..density..), alpha=0.8, color="black", fill="whitesmoke") +
    geom_density(data=psc.ids, aes(x=average_depth), color="black", alpha=1) +
    geom_vline(aes(xintercept=median(psc.ids$average_depth)), color="firebrick", linetype="dashed", size=0.5) +
    geom_vline(aes(xintercept=median(psc.ids[psc.ids$POP=="PD_CASE","average_depth"])), color="dodgerblue", linetype="dashed", size=0.5) +
    geom_vline(aes(xintercept=median(psc.ids[psc.ids$POP=="MGRB","average_depth"])), color="slategray", linetype="dashed", size=0.5) +
    xlab("mean depth per sample") +
    #geom_density(data=cases.site.depths, aes(x=DP), color="dogerblue", alpha=1) +
    #geom_density(data=mgrb.site.depths, aes(x=DP), color="slategray", alpha=1) +
    #geom_histogram(data=cases.site.depths, aes(x=DP, y=..density..), alpha=0.8, color="dogerblue", fill="whitesmoke") +
    #geom_histogram(data=mgrb.site.depths, aes(x=DP, y=..density..), alpha=0.8, color="slategray", fill="whitesmoke") +
    #geom_vline(data=mu, aes(xintercept=grp.mean, color=cohort), linetype="dashed") +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.title=element_blank(),
          axis.text.x=element_text(face="bold", size=12, angle=0),
          axis.text.y=element_text(face="bold", size=12, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "sample_depth_cases_mgrb_density.pdf"), width=7, height=5, device="pdf") 

## boxplots
ggplot(psc.ids, aes(x=POP, y=average_depth, fill=POP)) + geom_boxplot() +
    xlab("") + ylab("mean depth per sample") +
    scale_fill_manual(values=rev(my_cols)) +
    #stat_compare_means(aes(group = POP), method="kruskal.test", 
    #                   method.args=list(alternative = "two.sided")) +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.title=element_blank(),
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "avg_depth_all_boxplot.pdf"), width=7, height=5, device="pdf") 

ggplot(psc.ids[psc.ids$POP!="CEU_CTRL",], aes(x=POP, y=average_depth, fill=POP)) +
    geom_boxplot() + theme_minimal() +
    xlab("") + ylab("mean depth") +
    scale_fill_manual(values=c("springgreen", "blue3")) +
    stat_compare_means(aes(group = POP), method="wilcox.test", 
                       method.args=list(alternative = "two.sided")) +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.title=element_blank(),
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "avg_depth_cases_mgrb_boxplot.pdf"), width=7, height=5, device="pdf") 

wilcox.test(psc.ids[psc.ids$POP=="PD_CASE","average_depth"], psc.ids[psc.ids$POP=="MGRB","average_depth"])
wilcox.test(psc.ids[psc.ids$POP=="MGRB","average_depth"], psc.ids[psc.ids$POP=="CEU_CTRL","average_depth"])
wilcox.test(psc.ids[psc.ids$POP=="PD_CASE","average_depth"], psc.ids[psc.ids$POP=="CEU_CTRL","average_depth"])

## bcftools depth distribution
dp_cases<-dp_cases[-502,]
dp_cases$bin<-as.numeric(dp_cases$bin)

dp_mgrb<-dp_mgrb[-502,]
dp_mgrb$bin<-as.numeric(dp_mgrb$bin)

ggplot(dp_cases, aes(x=bin, y=fractionGT)) + geom_line(color="dodgerblue") +
    geom_line(data=dp_mgrb, color="slategray") +
    xlab("bin") + ylab("fraction GT") +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.title=element_blank(),
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
#ggsave(paste0(outPath, "gt_depth_cases_mgrb.pdf"), width=7, height=5, device="pdf") 

##-----------------------
## mean depth per site/gene

## joint calling
all.gd <- read.table(paste0(inPath, "all.gdepth"), header=TRUE, check.names=FALSE)
all.gd[all.gd=="."] <- NA

all.gd$POS <- paste(all.gd$CHROM, all.gd$POS, sep=":")
all.gd$CHROM <- NULL

all.gd[-(1:2)] <- sapply(all.gd[-(1:2)], as.character)
all.gd[-(1:2)] <- sapply(all.gd[-(1:2)], as.numeric)

cases.gd <- all.gd[,colnames(all.gd) %in% c("POS", "GENE", cases_ids)]
mgrb.gd <- all.gd[,colnames(all.gd) %in% c("POS", "GENE", mgrb_ids)]

## mean depth per site
all.site.depths <- data.frame(POS=all.gd$POS, DP=apply(all.gd[,-(1:2)], 1, function(x) { mean(x, na.rm=TRUE) } ))
cases.site.depths <- data.frame(POS=cases.gd$POS, DP=apply(cases.gd[,-(1:2)], 1, function(x) { mean(x, na.rm=TRUE) } ))
mgrb.site.depths <- data.frame(POS=mgrb.gd$POS, DP=apply(mgrb.gd[,-(1:2)], 1, function(x) { mean(x, na.rm=TRUE) } ))

## mean depth per gene per sample
all.ind.gene.depths <- aggregate(all.gd[,-(1:2)], by=list(all.gd$GENE), FUN=mean, na.rm=TRUE)
colnames(all.ind.gene.depths)[colnames(all.ind.gene.depths)=="Group.1"]<-"GENE"

cases.ind.gene.depths <- aggregate(cases.gd[,-(1:2)], by=list(cases.gd$GENE), FUN=mean, na.rm=TRUE)
colnames(cases.ind.gene.depths)[colnames(cases.ind.gene.depths)=="Group.1"]<-"GENE"

mgrb.ind.gene.depths <- aggregate(mgrb.gd[,-(1:2)], by=list(mgrb.gd$GENE), FUN=mean, na.rm=TRUE)
colnames(mgrb.ind.gene.depths)[colnames(mgrb.ind.gene.depths)=="Group.1"]<-"GENE"

## mean depth per gene across samples
all.gene.depths <- data.frame(GENE=all.ind.gene.depths$GENE, DP=apply(all.ind.gene.depths[,-1], 1, function(x) { mean(x, na.rm=TRUE) } ))
cases.gene.depths <- data.frame(GENE=cases.ind.gene.depths$GENE, DP=apply(cases.ind.gene.depths[,-1], 1, function(x) { mean(x, na.rm=TRUE) } ))
mgrb.gene.depths <- data.frame(GENE=mgrb.ind.gene.depths$GENE, DP=apply(mgrb.ind.gene.depths[,-1], 1, function(x) { mean(x, na.rm=TRUE) } ))

## mean depth per site
ggplot(data=all.site.depths, aes(x=DP)) +
    geom_histogram(binwidth=2, color="steelblue4", fill="whitesmoke") +
    geom_vline(aes(xintercept=mean(DP)), color="red", linetype="dashed", size=0.5) +
    #geom_vline(aes(xintercept=median(DP)), color="blue", linetype="dashed", size=0.5) +
    theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12), 
          axis.text.x=element_text(face="bold", size=10, angle=270),
          axis.title.x=element_text(size=12), 
          axis.title.y=element_blank(), 
          panel.border=element_rect(colour="black", fill=NA, size=1))

## site depth plot
ggplot() + geom_density(data=cases.site.depths, aes(x=DP), color="dodgerblue", alpha=1) + 
    geom_density(data=mgrb.site.depths, aes(x=DP), color="slategray", alpha=1) + theme_minimal()

ggplot() +
    geom_histogram(data=all.site.depths, aes(x=DP, y=..density..), alpha=0.8, color="black", fill="whitesmoke") +
    geom_density(data=all.site.depths, aes(x=DP), color="black", alpha=1) +
    geom_vline(aes(xintercept=median(all.site.depths$DP)), color="firebrick", linetype="dashed", size=0.5) +
    geom_vline(aes(xintercept=median(cases.site.depths$DP)), color="dodgerblue", linetype="dashed", size=0.5) +
    geom_vline(aes(xintercept=median(mgrb.site.depths$DP)), color="slategray", linetype="dashed", size=0.5) +
    xlab("mean depth per site") +
    #geom_histogram(data=cases.site.depths, aes(x=DP, y=..density..), alpha=0.8, color="springgreen", fill="whitesmoke") +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.title=element_blank(),
          axis.text.x=element_text(face="bold", size=12, angle=0),
          axis.text.y=element_text(face="bold", size=12, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "site_depth_cases_mgrb_density.pdf"), width=7, height=5, device="pdf") 

## gene depth plot
ggplot() + geom_density(data=cases.gene.depths, aes(x=DP), color="dodgerblue", alpha=1) + 
    geom_density(data=mgrb.gene.depths, aes(x=DP), color="slategray", alpha=1) + theme_minimal()

ggplot() +
    geom_histogram(data=all.gene.depths, aes(x=DP, y=..density..), alpha=0.8, color="black", fill="whitesmoke") +
    geom_density(data=all.gene.depths, aes(x=DP), color="black", alpha=1) +
    geom_vline(aes(xintercept=median(all.gene.depths$DP)), color="firebrick", linetype="dashed", size=0.5) +
    geom_vline(aes(xintercept=median(cases.gene.depths$DP)), color="dodgerblue", linetype="dashed", size=0.5) +
    geom_vline(aes(xintercept=median(mgrb.gene.depths$DP)), color="slategray", linetype="dashed", size=0.5) +
    xlab("mean depth per gene") +
    #geom_density(data=cases.site.depths, aes(x=DP), color="springgreen", alpha=1) +
    #geom_density(data=mgrb.site.depths, aes(x=DP), color="blue3", alpha=1) +
    #geom_histogram(data=cases.site.depths, aes(x=DP, y=..density..), alpha=0.8, color="springgreen", fill="whitesmoke") +
    #geom_histogram(data=mgrb.site.depths, aes(x=DP, y=..density..), alpha=0.8, color="blue3", fill="whitesmoke") +
    #geom_vline(data=mu, aes(xintercept=grp.mean, color=cohort), linetype="dashed") +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.title=element_blank(),
          axis.text.x=element_text(face="bold", size=12, angle=0),
          axis.text.y=element_text(face="bold", size=12, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "gene_depth_cases_mgrb_density.pdf"), width=7, height=5, device="pdf")

##-----------------
## fraction of samples with depth >=10X
fd <- read.table(paste0(inPath, "pd.fraction.depth"), header=F)
colnames(fd) <- c("CHR","POS","FRAC")

ggplot(data=fd, aes(x=FRAC)) + ggtitle("Sites with depth >= 10X v. fraction of samples ") + 
    geom_histogram(color="steelblue4", fill="whitesmoke") +
    geom_vline(aes(xintercept=0.9), color="red", linetype="dashed", size=0.5) +
    theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12), 
          axis.text.x=element_text(face="bold", size=10, angle=270),
          axis.title.x=element_text(size=12), 
          axis.title.y=element_blank(), 
          panel.border=element_rect(colour="black", fill=NA, size=1))

## sites that were excluded
ggplot(data=fd[fd$FRAC<0.9,], aes(x=FRAC)) + ggtitle("Sites with depth >= 10X v. fraction of samples (below 0.9 threshold)") + 
    geom_histogram(color="steelblue4", fill="whitesmoke") +
    theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12), 
          axis.text.x=element_text(face="bold", size=10, angle=270),
          axis.title.x=element_text(size=12), 
          axis.title.y=element_blank(), 
          panel.border=element_rect(colour="black", fill=NA, size=1))

##-----------------
## mean coverage (target region) v. total library size (see 01_plotCov.sh)
## all reads, downsampling to median coverage, and downsampling to 2 million reads
#/data2/dina/ADPD/PDSEQ/results/all
#/data2/dina/ADPD/PDSEQ/results/downsampling/QC/
#/data2/dina/ADPD/PDSEQ/results/downsampling_2/QC/
dp<-read.table(paste0(inPath, 'avg_depth.txt'))
colnames(dp)<-c("sample","coverage")
tot<-read.table(paste0(inPath, 'total_reads.txt'))
colnames(tot)<-c("sample","tot_reads","round")
tot$round<-NULL
tot$sample<-gsub(".downsample", "", tot$sample)

tab<-merge(dp, tot, by="sample")

gp<-ggplot(tab, aes(x=tab$tot_reads, y=tab$coverage)) + geom_point() +
    xlab("total reads") + ylab("mean coverage") +
    ggtitle("Mean coverage (target region) v. total downsampled reads") +
    geom_point(shape = 21, colour = "black", fill = "slategray", size=3) +
    geom_vline(xintercept=median(tab$tot_reads), colour="firebrick", linetype="dashed") +
    #geom_vline(xintercept=2e6, colour="slategray", linetype="dashed") +
    theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="black"),
          axis.text=element_text(size=14),
          axis.title.x=element_text(size=14),
          axis.title.y=element_text(size=14), panel.border=element_rect(colour="black", fill=NA, size=1))

