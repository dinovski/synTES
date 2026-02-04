## per sample counts
library(ggplot2)
library(ggpubr)

inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_2021/tables_and_variants/QC/'
outPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_2021/figures/QC/'

pd_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/pdseq_pops.csv"
mgrb_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/mgrb_pops.csv"

pd_pops <- read.csv(pd_pops_file, header=TRUE)
mgrb_pops <- read.csv(mgrb_pops_file, header=TRUE)
all_pops<-rbind(pd_pops, mgrb_pops)
colnames(all_pops)<-c("POP", "sample")

case_ids <- all_pops[all_pops$POP=="PD_CASE","sample"]
ceu_ids <- all_pops[all_pops$POP=="CEU_CTRL","sample"]
mgrb_ids <- all_pops[all_pops$POP=="MGRB","sample"]

##-----------
## ind sample stats
psc <- read.table(paste0(inPath, "joint.psc.stats.txt"), header=TRUE, stringsAsFactors=FALSE)
#psc <- read.table(paste0(inPath, "joint.pseq.istats.txt"), header=TRUE, stringsAsFactors=FALSE) ##plink-seq

psc$TSTV <- psc$nTransitions/psc$nTransversions
psc.ids <- merge(psc, all_pops, by="sample", all.x=TRUE)
psc.ids$POP <- factor(psc.ids$POP)
psc.ids$het_hom_alt_ratio <- psc.ids$nHets/psc.ids$nNonRefHom
psc.ids$snv_count <- 2*psc.ids$nNonRefHom + psc.ids$nHets
psc.ids$hap_count <- psc.ids$nNonRefHom + 2*psc.ids$nHets

table(psc.ids$POP)
case_depth <- psc.ids[psc.ids$POP=="PD_CASE","average_depth"]
mgrb_depth <- psc.ids[psc.ids$POP=="MGRB","average_depth"]

mean(case_depth)
median(case_depth)
mean(mgrb_depth)
median(mgrb_depth)

## cases only
#psc.ids<-psc.ids[!psc.ids$sample %in% mgrb_pops$ID,]
tt<-psc.ids[,c("sample", "TSTV", "POP")]

mu=mean(tt$TSTV)
sd=sd(tt$TSTV)

tt[tt$TSTV>mu+3*sd | tt$TSTV<mu-3*sd,]

ggplot(tt, aes(x=sample, y=TSTV)) + ylim(2,6) + 
    xlab("sample") + ylab("Ts/Tv") +
    scale_fill_manual(values=c("blue3", "dodgerblue", "paleturquoise")) +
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
ggsave(paste0(outPath, "ts_tv_all.pdf"), width=7, height=5, device="pdf") 

ggplot(tt, aes(x=POP, y=TSTV, fill=POP)) +
    geom_boxplot() + theme_minimal() +
    xlab("") + ylab("Ts/Tv") +
    scale_fill_manual(values=c("blue3", "dodgerblue", "paleturquoise")) +
    stat_compare_means(aes(group = POP), method="kruskal.test", 
                       method.args=list(alternative = "two.sided"))
ggsave(paste0(outPath, "ts_tv_all_boxplot.pdf"), width=7, height=5, device="pdf") 

##-----------
## (het/nonref-hom) ratio
hist(psc.ids$het_hom_alt_ratio)
mu=mean(psc.ids$het_hom_alt_ratio)
sd=sd(psc.ids$het_hom_alt_ratio)

psc.ids[psc.ids$het_hom_alt_ratio>mu+3*sd | psc.ids$het_hom_alt_ratio<mu-3*sd,c("sample", "het_hom_alt_ratio")]

ggplot(psc.ids, aes(x=sample, y=het_hom_alt_ratio)) + ylim(0.5,3) + 
    xlab("sample") + ylab("het/hom_alt") +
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
ggsave(paste0(outPath, "het_hom_alt_all.pdf"), width=7, height=5, device="pdf")

##-----------
## Depth
ggplot(psc.ids, aes(x=reorder(sample, average_depth, order=TRUE), y=average_depth)) +
    xlab("sample") + ylab("Avg. depth") +
    scale_fill_manual(values=c("paleturquoise", "springgreen", "blue3")) +
    geom_point(aes(fill=POP), pch=21, colour="azure4", size=3, alpha=0.7) +
    geom_hline(yintercept=mean(psc.ids$average.depth), linetype="dashed", col="slategray") +
    theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12), 
          axis.text.x=element_blank(),
          axis.title.x=element_text(size=12), 
          axis.title.y=element_text(size=12), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
#ggsave(paste0(outPath, "avg_depth.pdf"), width=7, height=5, device="pdf") 

ggplot(psc.ids, aes(x=POP, y=average_depth, fill=POP)) +
    geom_boxplot() + theme_minimal() +
    xlab("") + ylab("mean depth") +
    scale_fill_manual(values=c("paleturquoise", "springgreen", "blue3")) +
    stat_compare_means(aes(group = POP), method="kruskal.test", 
                       method.args=list(alternative = "two.sided"))
ggsave(paste0(outPath, "avg_depth_boxplot.pdf"), width=7, height=5, device="pdf") 

ggplot(psc.ids, aes(x=POP, y=nSingletons, fill=POP)) +
    geom_boxplot() + theme_minimal() +
    xlab("") + ylab("# singletons") +
    scale_fill_manual(values=c("paleturquoise", "springgreen", "blue3")) +
    stat_compare_means(aes(group = POP), method="kruskal.test", 
                       method.args=list(alternative = "two.sided"))
ggsave(paste0(outPath, "singletons_boxplot.pdf"), width=7, height=5, device="pdf") 

## SNVs per individual (2*hom_alt + het)
ggplot(psc.ids, aes(x=POP, y=snv_count, fill=POP)) +
    geom_boxplot() + theme_minimal() +
    xlab("") + ylab("SNVs per individual (2*hom_alt + het)") +
    scale_fill_manual(values=c("paleturquoise", "springgreen", "blue3")) +
    stat_compare_means(aes(group = POP), method="kruskal.test", 
                       method.args=list(alternative = "two.sided"))
ggsave(paste0(outPath, "snv_count_boxplot.pdf"), width=7, height=5, device="pdf") 

## density plot
dat <- psc.ids
dat <- dat[dat$POP!="CEU_CTRL",]
dat$POP<-drop.levels(dat$POP)
dat <- dat[,c("sample", "POP", "snv_count")]

#num_bins<-max(sort(unique(dat$snv_count)))

ggplot(dat, aes(x=snv_count, fill=POP)) + geom_density(alpha=0.5) +
    xlab("# SNVs") + ylab("density") +
    scale_fill_manual(values=c("springgreen", "blue3")) +
    theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12), 
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=12), 
          axis.title.y=element_text(size=12), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
ggsave(paste0(outPath, "snv_density.pdf"), width=7, height=5, device="pdf") 

ggplot(dat, aes(x=POP, y=snv_count, fill=POP)) +
    geom_boxplot() + theme_minimal() +
    xlab("") + ylab("SNVs per individual (2*hom_alt + het)") +
    scale_fill_manual(values=c("springgreen", "blue3")) +
    stat_compare_means(aes(group = POP), method="wilcox.test", 
                       method.args=list(alternative = "two.sided"))
ggsave(paste0(outPath, "snv_count_boxplot_cases_mgrb.pdf"), width=7, height=5, device="pdf") 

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

