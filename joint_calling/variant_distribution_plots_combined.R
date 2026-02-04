## overlaid variant distribution in cases and MGRB
library(ggsci)
library(ggplot2)
library(gridExtra)
library(plyr)

## individual level data from /data2/dina/ADPD/PDSEQ/analysis/scripts/06_indGT*.sh
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_MARCH_2020/joint_calling/tables_and_variants/'

##---------------
## PD cases

## all quality filtered autosomal SNVs MAF <= 15% per sample
cases_all <- read.table(paste0(inPath, "cases.all.samp_ids.txt"),
                        header=TRUE, stringsAsFactors = FALSE, sep='\t')
## qual filtered nonsynonymous MAF <= 5%
cases_ns <- read.table(paste0(inPath, "cases.nonsynonymous.samp_ids.txt"),
                       header=TRUE, stringsAsFactors = FALSE)
## qual filtered synonymous MAF <= 1%
cases_syn <- read.table(paste0(inPath, "cases.synonymous.samp_ids.txt"),
                        header=TRUE, stringsAsFactors = FALSE)

## exclude case/control singletons
cases_all <- cases_all[cases_all$AC>1,]
cases_ns <- cases_ns[cases_ns$AC>1,]
cases_syn <- cases_syn[cases_syn$AC>1,]

## exclude study wide ac/an fields
cases_all[,c("AC", "AN")] <- NULL
cases_ns[,c("AC", "AN")] <- NULL
cases_syn[,c("AC", "AN")] <- NULL

## id, freq, case/control group
cases <- cases_all
#cases <- cases_ns
#cases <- cases_syn

## MAF <= 0.01
#colnames(cases)[grep("AC_", colnames(cases))]
cases <- cases[rowSums(cases[grep("AC_", colnames(cases))])/rowSums(cases[grep("AN_", colnames(cases))]) <= 0.01,]

cases <- data.frame(cases$SAMPLE)
cases <- data.frame(table(cases))
cases$cohort <- rep("cases", nrow(cases))
colnames(cases) <- c("id", "Freq", "cohort")

##---------------
## MGRB CONTROLS

## ## all quality filtered autosomal SNVs MAF <= 0.10 in cases and mgrb per sample
mgrb_all <- read.table(paste0(inPath, "mgrb.all.samp_ids.txt"),
                       header=TRUE, stringsAsFactors = FALSE)
## qual filt, nonsynonymous
mgrb_ns <- read.table(paste0(inPath, "mgrb.nonsynonymous.samp_ids.txt"),
                      header=TRUE, stringsAsFactors = FALSE)
## qual filtered synonymous
mgrb_syn <- read.table(paste0(inPath, "mgrb.synonymous.samp_ids.txt"),
                       header=TRUE, stringsAsFactors = FALSE)

## exclude case/control singletons
mgrb_all <- mgrb_all[mgrb_all$AC>1,]
mgrb_ns <- mgrb_ns[mgrb_ns$AC>1,]
mgrb_syn <- mgrb_syn[mgrb_syn$AC>1,]

## exclude study wide ac/an fields
mgrb_all[,c("AC", "AN")] <- NULL
mgrb_ns[,c("AC", "AN")] <- NULL
mgrb_syn[,c("AC", "AN")] <- NULL

## id, freq, case/control group
mgrb <- mgrb_all
#mgrb <- mgrb_ns
#mgrb <- mgrb_syn

## MAF <= 0.01
#colnames(mgrb)[grep("AC_", colnames(mgrb))]
mgrb <- mgrb[rowSums(mgrb[grep("AC_", colnames(mgrb))])/rowSums(mgrb[grep("AN_", colnames(mgrb))]) <= 0.01,]

mgrb <- data.frame(mgrb$SAMPLE)
mgrb <- data.frame(table(mgrb))
mgrb$cohort <- rep("mgrb", nrow(mgrb))
colnames(mgrb) <- c("id", "Freq", "cohort")

## id, frequency of variants of interest, cohort
dat <- rbind(cases, mgrb)

##-----------------------------------
#main=paste("Autosomal SNPs MAF<=0.01")

## density plot
## mean variant count in cases and controls
mu <- ddply(dat, "cohort", summarise, grp.mean=mean(Freq))

ggplot(dat, aes(x=Freq, fill=cohort, color=cohort)) + geom_density(alpha=0.2) +
    geom_vline(data=mu, aes(xintercept=grp.mean, color=cohort), linetype="dashed") +
    xlab("total variants") +
    scale_color_npg() + scale_fill_npg() +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12), 
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=14, margin=margin(t=15)), 
          axis.title.y=element_text(size=14, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
    
ggsave(paste0(outPath, "cases_mgrb_maf_1_density.pdf"), width=7, height=5, device="pdf") 

## histogram
num_bins<-max(sort(unique(dat$Freq)))

ggplot(dat, aes(x=Freq, fill=cohort)) +
    scale_color_npg() + scale_fill_npg() +
    geom_histogram(alpha=0.5, breaks=seq(0,num_bins,1)) +
    xlab("n variants") + ylab("count") +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12), 
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=14, margin=margin(t=15)), 
          axis.title.y=element_text(size=14, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))

ggsave(paste0(outPath, "cases_mgrb_maf_1_histogram.pdf"), width=7, height=5, device="pdf") 

## histogram + density plot
num_bins<-max(sort(unique(dat$Freq)))

ggplot(dat, aes(x=Freq, color=cohort, fill=cohort)) +
    scale_color_npg() + scale_fill_npg() +
    geom_vline(data=mu, aes(xintercept=grp.mean, color=cohort), linetype="dashed") +
    geom_histogram(aes(y=..density..), alpha=0.1,  breaks=seq(0,num_bins,1), position="identity") +
    geom_density(alpha=.2) + xlab("total variants") +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12), 
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=14, margin=margin(t=15)), 
          axis.title.y=element_text(size=14, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))

ggsave(paste0(outPath, "cases_mgrb_maf_1_density_histogram.pdf"), width=7, height=5, device="pdf") 

## histogram + norm density plot
ggplot(dat, aes(x=Freq, fill=cohort)) +  ggtitle(main) + 
    geom_histogram(aes(y=..density..), alpha=0.5, breaks=seq(0,num_bins,1)) +
    geom_line(data=dat[dat$cohort=="cases",], aes(y=dnorm(Freq, mean(Freq), sd(Freq))),color="salmon", linetype="dashed", size=0.5) +
    geom_line(data=dat[dat$cohort=="mgrb",], aes(y=dnorm(Freq, mean(Freq), sd(Freq))),color="darkturquoise", linetype="dashed", size=0.5) +
    xlab("n variants") + ylab("density") +
    theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12), 
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=12), 
          axis.title.y=element_text(size=12), 
          panel.border=element_rect(colour="black", fill=NA, size=1))

ggsave(paste0(outPath, "cases_mgrb_maf_1_density_histogram.pdf"), width=7, height=5, device="pdf") 

## boxplot
ggplot(dat, aes(x=cohort, y=Freq, fill=cohort)) + 
    #ggtitle(main) + 
    geom_boxplot() + theme_minimal() + 
    stat_compare_means(aes(group = cohort), method="wilcox.test", paired=FALSE, 
                       method.args=list(alternative = "two.sided"))

ggsave(paste0(outPath, "cases_mgrb_maf_1_boxplot.pdf"), width=7, height=5, device="pdf") 

##-----------------------------------
main=paste("Singletons")

## histogram + density plot
num_bins<-max(sort(unique(dat$Freq)))

ggplot(dat, aes(x=Freq, fill=cohort)) +  ggtitle(main) + 
    geom_histogram(aes(y=..density..), alpha=0.5, breaks=seq(0,num_bins,1)) +
    geom_line(data=dat[dat$cohort=="cases",], aes(y=dnorm(Freq, mean(Freq), sd(Freq))),color="sienna", linetype="dashed", size=0.5) +
    geom_line(data=dat[dat$cohort=="mgrb",], aes(y=dnorm(Freq, mean(Freq), sd(Freq))),color="dodgerblue4", linetype="dashed", size=0.5) +
    xlab("n variants") + ylab("density") +
    theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12), 
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=12), 
          axis.title.y=element_text(size=12), 
          panel.border=element_rect(colour="black", fill=NA, size=1))

ggsave(paste0(outPath, "cases_mgrb_singletons_density_histogram.pdf"), width=7, height=5, device="pdf") 

## boxplot
ggplot(dat, aes(x=cohort, y=Freq, fill=cohort)) + ggtitle(main) + 
    geom_boxplot() + theme_minimal() + 
    stat_compare_means(aes(group = cohort), method="wilcox.test", paired=FALSE, 
                       method.args=list(alternative = "two.sided"))

ggsave(paste0(outPath, "cases_mgrb_singletons_boxplot.pdf"), width=7, height=5, device="pdf") 

