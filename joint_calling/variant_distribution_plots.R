## variant distribution in pdseq and MGRB
## histograms with density scale + normal density curve
outPath='~/Dropbox/WI/AD_PD/manuscript_prep_BIOARXIV_exome_screening/Previous/FIGURES/Dina/misc/'
pd_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/pdseq_pops.csv"

## individual level data from /data2/dina/ADPD/PDSEQ/analysis/scripts/06_indGT*.sh
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_MARCH_2020/joint_calling/tables_and_variants/'

##-----------------------------------------------------------------------------------
## PD cases
##-----------------------------------------------------------------------------------
## individual genotypes
## all quality filtered autosomal SNVs MAF <= 0.10 in cases and mgrb per sample
cases_all <- read.table(paste0(inPath, "cases.all.samp_ids.txt"),
                        header=TRUE, stringsAsFactors = FALSE, sep='\t')
## qual filtered nonsynonymous MAF < 5%
cases_ns <- read.table(paste0(inPath, "cases.nonsynonymous.samp_ids.txt"),
                       header=TRUE, stringsAsFactors = FALSE)
## qual filtered synonymous MAF < 1%
cases_syn <- read.table(paste0(inPath, "cases.synonymous.samp_ids.txt"),
                        header=TRUE, stringsAsFactors = FALSE)

## exclude case/control singletons
cases_all <- cases_all[cases_all$AC>1,]
cases_ns <- cases_ns[cases_ns$AC>1,]
cases_syn <- cases_syn[cases_syn$AC>1,]

## exclude study wide ac/an fileds
cases_all[,c("AC", "AN")] <- NULL
cases_ns[,c("AC", "AN")] <- NULL
cases_syn[,c("AC", "AN")] <- NULL

##------------
## autosomal snps, maf<=1% per sample
burden <- cases_all
burden <- burden[burden$CHROM != "X",] ## autosomes only
burden <- burden[(nchar(burden$REF)==1 & nchar(burden$ALT)==1),] ## SNPs only
burden <- burden[rowSums(burden[grep("AC_", colnames(burden))])/rowSums(burden[grep("AN_", colnames(burden))]) <= 0.01,]

n_vars<-nrow(unique(burden[,c("CHROM", "POS")]))
main=paste("Autosomal SNPs MAF<=0.01: per case,", n_vars, "variants")

## variants, patient ID
samps <- data.frame(burden$SAMPLE)
cases <- data.frame(table(samps))
cases$cohort <- rep("cases", nrow(cases))

## histogram
## density = bin_count/[N*bin_width]
## scaling factor: bin_count=density(N*bin_width)
num_bins<-max(sort(unique(cases$Freq)))

ggplot(cases, aes(x=Freq)) + 
  #ggtitle(main) +
  #geom_histogram(aes(y=..count..), breaks=seq(0,num_bins,1), color="steelblue4", fill="whitesmoke") + 
  #geom_density(aes(y=..density..*num_bins), color="dodgerblue4", linetype="dashed", size=0.5) +
  geom_histogram(aes(y=..density..), breaks=seq(0,num_bins,1), color="steelblue4", fill="whitesmoke") +
  geom_line(data=cases, aes(y=dnorm(Freq, mean(Freq), sd(Freq))),color="dodgerblue4", linetype="dashed", size=0.5) +
  xlab("n variants") + ylab("density") +
  geom_vline(aes(xintercept=round(mean(Freq),0)), color="red", linetype="dashed", size=0.5) +
  #geom_vline(aes(xintercept=round(sd(Freq),0)), color="black", linetype="dashed", size=0.5) +
  theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
        panel.background=element_blank(), axis.line=element_line(colour="white"), 
        axis.text=element_text(size=12), 
        axis.text.x=element_text(face="bold", size=10, angle=0),
        axis.title.x=element_text(size=12), 
        axis.title.y=element_text(size=12), 
        panel.border=element_rect(colour="black", fill=NA, size=1))

ggsave(paste0(outPath, "cases_maf_1.pdf"), width=7, height=5, device="pdf") 

## plot
#pdf(paste0(outPath, "pdseq_maf_1.pdf"), width=7, height=5)
#hist(samps$Freq, breaks=seq(0,num_bins,1), main=main, xlab="# variants", ylab="n samples", 
#     col="whitesmoke", border="steelblue4", cex.main=1.2, cex.lab=1.2)
#abline(v=round(mean(samps[,2]),0), col="red", lty=2)
#abline(v=round(sd(samps[,2]),0), col="black", lty=2)
#dev.off()

##------------
## singletons | doubletons/tripletons
burden <- cases_all
#burden <- burden[burden$CHROM != "X",] ## autosomes only
burden <- burden[(nchar(burden$REF)==1 & nchar(burden$ALT)==1),] ## SNPs only
burden <- burden[burden$AC_cases==1,] ## singletons only
#burden <- burden[(burden$AC_cases + burden$AC_mgrb)==2 | (burden$AC_cases + burden$AC_mgrb)==3,]

n_vars <- nrow(unique(burden[,c("CHROM", "POS")]))
main=paste("Autosomal singletons: cases,", n_vars, "variants")

## variants, patient ID (if 0/0 or ./. GT were excluded)
samps <- data.frame(samps=burden$SAMPLE)
cases <- data.frame(table(samps))
cases$cohort <- rep("cases", nrow(cases))

## histogram
num_bins<-max(sort(unique(cases$Freq)))

ggplot(cases, aes(x=Freq)) + ggtitle(main) +
  geom_histogram(aes(y=..density..), breaks=seq(0,num_bins,1), color="steelblue4", fill="whitesmoke") +
  geom_line(data=cases, aes(y=dnorm(Freq, mean(Freq), sd(Freq))),color="dodgerblue4", linetype="dashed", size=0.5) +
  xlab("n variants") + ylab("density") +
  geom_vline(aes(xintercept=round(mean(Freq),0)), color="red", linetype="dashed", size=0.5) +
  #geom_vline(aes(xintercept=round(sd(Freq),0)), color="black", linetype="dashed", size=0.5) +
  theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
        panel.background=element_blank(), axis.line=element_line(colour="white"), 
        axis.text=element_text(size=12), 
        axis.text.x=element_text(face="bold", size=10, angle=0),
        axis.title.x=element_text(size=12), 
        axis.title.y=element_text(size=12), 
        panel.border=element_rect(colour="black", fill=NA, size=1))

ggsave(paste0(outPath, "cases_singletons.pdf"), width=7, height=5, device="pdf") 

##------------------------------------
## quality filtered, nonsynonymous
##------------------------------------
## autosomal nonsynonymous SNPs MAF<1% per case
burden <- cases_ns
burden <- burden[burden$CHROM != "X",] ## autosomes only
burden <- burden[(nchar(burden$REF)==1 & nchar(burden$ALT)==1),] ## SNPs only
burden <- burden[rowSums(burden[grep("AC_", colnames(burden))])/rowSums(burden[grep("AN_", colnames(burden))]) <= 0.01,] ## maf<1%
burden <- burden[burden$AC_cases > 1,] ## no singletons
#burden <- burden[burden$PH >0.8,] ## likely damaging

n_vars<-nrow(unique(burden[,c("CHROM", "POS")]))
main=paste("Non-synonymous autosomal SNPs MAF<=0.01: cases,", n_vars, "variants")

## variants, patient ID
samps <- data.frame(burden$SAMPLE)
cases_ns <- data.frame(table(samps))
cases_ns$cohort <- rep("cases", nrow(cases_ns))

## histogram
num_bins <- max(sort(unique(cases_ns$Freq)))

ggplot(cases_ns, aes(x=Freq)) + ggtitle(main) +
  geom_histogram(aes(y=..density..), breaks=seq(0,num_bins,1), color="steelblue4", fill="whitesmoke") +
  geom_line(data=cases_ns, aes(y=dnorm(Freq, mean(Freq), sd(Freq))),color="dodgerblue4", linetype="dashed", size=0.5) +
  xlab("n variants") + ylab("density") +
  geom_vline(aes(xintercept=round(mean(Freq),0)), color="red", linetype="dashed", size=0.5) +
  #geom_vline(aes(xintercept=round(sd(Freq),0)), color="black", linetype="dashed", size=0.5) +
  theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
        panel.background=element_blank(), axis.line=element_line(colour="white"), 
        axis.text=element_text(size=12), 
        axis.text.x=element_text(face="bold", size=10, angle=0),
        axis.title.x=element_text(size=12), 
        axis.title.y=element_text(size=12), 
        panel.border=element_rect(colour="black", fill=NA, size=1))

ggsave(paste0(outPath, "cases_nonsynonymous_maf_1.pdf"), width=7, height=5, device="pdf")

##------------------------------------
## non-synonymous variants MAF<1% in lrrk2 or gba carriers
## NOTE: remove singleton filter first
## sample IDs GBA rs76763715 carriers only

##------------
## GBA rs76763715 carriers
# gba <- read.table(paste0(inPath, "gba_carriers.txt"), skip=1, stringsAsFactors = F)
# burden.gba <- burden[burden$SAMPLE %in% gba[,1],]
# main=paste0("GBA rs76763715 carriers: n=", nrow(gba))
# 
# samps<-data.frame(burden.gba$SAMPLE)
# samps<-data.frame(table(samps))
# num_bins<-max(sort(unique(samps$Freq)))
# 
# ggplot(samps, aes(x=Freq)) + ggtitle(main) +
#   geom_histogram(aes(y=..density..), breaks=seq(0,num_bins,2), color="steelblue4", fill="whitesmoke") +
#   geom_line(data=samps, aes(y=dnorm(Freq, mean(Freq), sd(Freq))),color="dodgerblue4", linetype="dashed", size=0.5) +
#   xlab("n variants") + ylab("density") + ggtitle(main) +
#   geom_vline(aes(xintercept=round(mean(Freq),0)), color="red", linetype="dashed", size=0.5) +
#   theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
#         panel.background=element_blank(), axis.line=element_line(colour="white"), 
#         axis.text=element_text(size=12), 
#         axis.text.x=element_text(face="bold", size=10, angle=0),
#         axis.title.x=element_text(size=12), 
#         axis.title.y=element_text(size=12), 
#         panel.border=element_rect(colour="black", fill=NA, size=1))
# 
# ggsave(paste0(outPath, "pdseq_nonsynonymous_maf_1_gba.pdf"), width=7, height=5, device="pdf") 

##------------
## LRRK2 rs34637584 carriers
# lrrk2 <- read.table(paste0(inPath, "lrrk2_carriers.txt"), skip=1)
# burden.lrrk2 <- burden[burden$SAMPLE %in% lrrk2[,1],]
# main=paste0("LRRK2 rs34637584 carriers: n=", nrow(lrrk2))
# samps<-data.frame(burden.lrrk2$SAMPLE)
# samps<-data.frame(table(samps))
# num_bins<-max(sort(unique(samps$Freq)))
# 
# ggplot(samps, aes(x=Freq)) +
#   geom_histogram(aes(y=..density..), breaks=seq(0,num_bins,1), color="steelblue4", fill="whitesmoke") +
#   geom_line(data=samps, aes(y=dnorm(Freq, mean(Freq), sd(Freq))),color="dodgerblue4", linetype="dashed", size=0.5) +
#   xlab("n variants") + ylab("density") + ggtitle(main) +
#   geom_vline(aes(xintercept=round(mean(Freq),0)), color="red", linetype="dashed", size=0.5) +
#   theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
#         panel.background=element_blank(), axis.line=element_line(colour="white"), 
#         axis.text=element_text(size=12), 
#         axis.text.x=element_text(face="bold", size=10, angle=0),
#         axis.title.x=element_text(size=12), 
#         axis.title.y=element_text(size=12), 
#         panel.border=element_rect(colour="black", fill=NA, size=1))
# 
# ggsave(paste0(outPath, "pdseq_nonsynonymous_maf_1_lrrk2.pdf"), width=7, height=5, device="pdf") 

##------------
## non-synonymous singletons
burden <- cases_ns
burden <- burden[burden$AC_cases==1,] ## singletons only
#burden <- burden[burden$PH >0.8,] ## likely damaging
#burden <- burden[burden$CHROM != "X",] ## autosomes only
burden <- burden[(nchar(burden$REF)==1 & nchar(burden$ALT)==1),] ## SNPs only

n_vars<-nrow(unique(burden[,c("CHROM", "POS")]))
main=paste("Non-synonymous autosomal singletons: cases,", n_vars, "variants")

## variants, patient ID
samps <- data.frame(burden$SAMPLE)
cases <- data.frame(table(samps))
cases$cohort <- rep("cases", nrow(cases))

## histogram
num_bins<-max(sort(unique(cases$Freq)))

ggplot(cases, aes(x=Freq)) + ggtitle(main) +
  geom_histogram(aes(y=..density..), breaks=seq(0,num_bins,1), color="steelblue4", fill="whitesmoke") +
  #geom_line(data=cases, aes(y=dnorm(Freq, mean(Freq), sd(Freq))),color="dodgerblue4", linetype="dashed", size=0.5) +
  xlab("n variants") + ylab("density") +
  geom_vline(aes(xintercept=round(mean(Freq),0)), color="red", linetype="dashed", size=0.5) +
  #geom_vline(aes(xintercept=round(sd(Freq),0)), color="black", linetype="dashed", size=0.5) +
  theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
        panel.background=element_blank(), axis.line=element_line(colour="white"), 
        axis.text=element_text(size=12), 
        axis.text.x=element_text(face="bold", size=10, angle=0),
        axis.title.x=element_text(size=12), 
        axis.title.y=element_text(size=12), 
        panel.border=element_rect(colour="black", fill=NA, size=1))

ggsave(paste0(outPath, "cases_nonsynonymous_singletons.pdf"), width=7, height=5, device="pdf") 

#axis(1,at=seq(0.5,21.5,1),labels=seq(1,22,1), tck=0)
#axis(side=1, at=sort(unique(burden[,1]))-0.5, labels=sort(unique(burden[,1])), tck=0)

##------------------------------------
## private, nonsynonymous autosomal SNPs per patient
## ie. not in any control cohort
##------------------------------------
private <- read.table(paste0(inPath, "cases.nonsynonymous.private.samp_ids.txt"),
                      header=TRUE, stringsAsFactors = FALSE)
private <- private[(nchar(private$REF)==1 & nchar(private$ALT)==1),] ## SNPs only
private <- private[private$CHROM != "X",] ## autosomes only
#private <- private[private$PH >0.8,] ## likely damaging

## variants, patient ID
samps <- data.frame(burden$SAMPLE)
cases <- data.frame(table(samps))
cases$cohort <- rep("cases", nrow(cases))

## histogram
num_bins<-max(sort(unique(cases$Freq)))

ggplot(cases, aes(x=Freq)) +
  geom_histogram(aes(y=..density..), breaks=seq(0,num_bins,1), color="steelblue4", fill="whitesmoke") +
  geom_line(data=cases, aes(y=dnorm(Freq, mean(Freq), sd(Freq))),color="dodgerblue4", linetype="dashed", size=0.5) +
  xlab("n variants") + ylab("density") +
  geom_vline(aes(xintercept=round(mean(Freq),0)), color="red", linetype="dashed", size=0.5) +
  #geom_vline(aes(xintercept=round(sd(Freq),0)), color="black", linetype="dashed", size=0.5) +
  theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
        panel.background=element_blank(), axis.line=element_line(colour="white"), 
        axis.text=element_text(size=12), 
        axis.text.x=element_text(face="bold", size=10, angle=0),
        axis.title.x=element_text(size=12), 
        axis.title.y=element_text(size=12), 
        panel.border=element_rect(colour="black", fill=NA, size=1))

#ggsave(paste0(outPath, "pdseq_nonsynonymous_private.pdf"), width=7, height=5, device="pdf")

##-----------------------------------------------------------------------------------
## MGRB controls
##-----------------------------------------------------------------------------------

## all quality filtered variants per sample
mgrb_all <- read.table(paste0(inPath, "mgrb.all.samp_ids.txt"),
                       header=TRUE, stringsAsFactors = FALSE,  sep='\t')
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
mgrb_all$AC <- NULL
mgrb_all$AN <- NULL
mgrb_ns$AC <- NULL
mgrb_ns$AN <- NULL
mgrb_syn$AC <- NULL
mgrb_syn$AN <- NULL

##------------
## maf<=1%
burden <- mgrb_all
burden <- burden[burden$CHROM != "X",] ## autosomes only
burden <- burden[(nchar(tab$REF)==1 & nchar(tab$ALT)==1),] ##SNPs only
burden <- burden[rowSums(burden[grep("AC_", colnames(burden))])/rowSums(burden[grep("AN_", colnames(burden))]) <= 0.01,] ## maf<1%

n_vars<-nrow(unique(burden[,c("CHROM", "POS")]))
main=paste("Autosomal SNPs MAF<=0.01: MGRB,", n_vars, "variants")

## variants, patient ID
samps <- data.frame(burden$SAMPLE)
freq <- data.frame(table(samps))
mgrb$cohort <- rep("mgrb", nrow(mgrb))

## histogram
num_bins<-max(sort(unique(mgrb$Freq)))

ggplot(mgrb, aes(x=Freq)) + ggtitle(main) +
  geom_histogram(aes(y=..density..), breaks=seq(0,num_bins,1), color="steelblue4", fill="whitesmoke") +
  geom_line(data=mgrb, aes(y=dnorm(Freq, mean(Freq), sd(Freq))),color="dodgerblue4", linetype="dashed", size=0.5) +
  xlab("n variants") + ylab("density") +
  geom_vline(aes(xintercept=round(mean(Freq),0)), color="red", linetype="dashed", size=0.5) +
  #geom_vline(aes(xintercept=round(sd(Freq),0)), color="black", linetype="dashed", size=0.5) +
  theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
        panel.background=element_blank(), axis.line=element_line(colour="white"), 
        axis.text=element_text(size=12), 
        axis.text.x=element_text(face="bold", size=10, angle=0),
        axis.title.x=element_text(size=12), 
        axis.title.y=element_text(size=12), 
        panel.border=element_rect(colour="black", fill=NA, size=1))

ggsave(paste0(outPath, "mgrb_maf_1.pdf"), width=7, height=5, device="pdf") 

##------------------------------------
## quality filtered, nonsynonymous
##------------------------------------
## MAF<=1%
burden <- mgrb_ns
burden <- burden[burden$CHROM != "X",] ## autosomes only
burden <- burden[(nchar(tab$REF)==1 & nchar(tab$ALT)==1),] ## SNPs only
burden <- burden[rowSums(burden[grep("AC_", colnames(burden))])/rowSums(burden[grep("AN_", colnames(burden))]) <= 0.01,] ## maf<=1%
#burden <- burden[burden$AC_mgrb > 1,] ## no singletons
#burden <- burden[burden$PH >0.8,] ## likely damaging

n_vars<-nrow(unique(burden[,c("CHROM", "POS")]))
main=paste("Non-synonymous autosomal SNPs MAF<0.01: MGRB,", n_vars, "variants")

## variants, patient ID
samps <- data.frame(burden$SAMPLE)
mgrb_ns <- data.frame(table(samps))
mgrb_ns$cohort <- rep("mgrb", nrow(mgrb_ns))

## histogram
num_bins<-max(sort(unique(mgrb_ns$Freq)))

ggplot(mgrb_ns, aes(x=Freq)) + ggtitle(main) +
  geom_histogram(aes(y=..density..), breaks=seq(0,num_bins,1), color="steelblue4", fill="whitesmoke") +
  geom_line(data=mgrb, aes(y=dnorm(Freq, mean(Freq), sd(Freq))),color="dodgerblue4", linetype="dashed", size=0.5) +
  xlab("n variants") + ylab("density") +
  geom_vline(aes(xintercept=round(mean(Freq),0)), color="red", linetype="dashed", size=0.5) +
  #geom_vline(aes(xintercept=round(sd(Freq),0)), color="black", linetype="dashed", size=0.5) +
  theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
        panel.background=element_blank(), axis.line=element_line(colour="white"), 
        axis.text=element_text(size=12), 
        axis.text.x=element_text(face="bold", size=10, angle=0),
        axis.title.x=element_text(size=12), 
        axis.title.y=element_text(size=12), 
        panel.border=element_rect(colour="black", fill=NA, size=1))

ggsave(paste0(outPath, "mgrb_nonsynonymous_maf_1.pdf"), width=7, height=5, device="pdf") 

##------------------------------------
## quality filtered, synonymous
##------------------------------------
## MAF<1%
burden <- mgrb_syn
burden <- burden[burden$CHROM != "X",] ## autosomes only
burden <- burden[(nchar(tab$REF)==1 & nchar(tab$ALT)==1),] ## SNPs only
burden <- burden[rowSums(burden[grep("AC_", colnames(burden))])/rowSums(burden[grep("AN_", colnames(burden))]) <= 0.01,] ## maf<1%
#burden <- burden[burden$AC_mgrb > 1,] ## no singletons

n_vars<-nrow(unique(burden[,c("CHROM", "POS")]))
main=paste("Synonymous autosomal SNPs MAF<=0.01: MGRB,", n_vars, "variants")
## variants of interest per sample: num variants, patient ID
samps<-data.frame(burden$SAMPLE)
samps<-data.frame(table(samps))

## histogram
num_bins<-max(sort(unique(samps$Freq)))

ggplot(samps, aes(x=Freq)) + ggtitle(main) +
  geom_histogram(aes(y=..density..), breaks=seq(0,num_bins,1), color="steelblue4", fill="whitesmoke") +
  geom_line(data=samps, aes(y=dnorm(Freq, mean(Freq), sd(Freq))),color="dodgerblue4", linetype="dashed", size=0.5) +
  xlab("n variants") + ylab("density") +
  geom_vline(aes(xintercept=round(mean(Freq),0)), color="red", linetype="dashed", size=0.5) +
  #geom_vline(aes(xintercept=round(sd(Freq),0)), color="black", linetype="dashed", size=0.5) +
  theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
        panel.background=element_blank(), axis.line=element_line(colour="white"), 
        axis.text=element_text(size=12), 
        axis.text.x=element_text(face="bold", size=10, angle=0),
        axis.title.x=element_text(size=12), 
        axis.title.y=element_text(size=12), 
        panel.border=element_rect(colour="black", fill=NA, size=1))

ggsave(paste0(outPath, "mgrb_synonymous_maf_1.pdf"), width=7, height=5, device="pdf") 

##------------
## non-synonymous singletons
burden <- burden_ns
burden <- burden[burden$AC_mgrb==1,] ## singletons only
#burden <- burden[burden$PH >0.8,] ## likely damaging
#burden <- burden[burden$CHROM != "X",] ## autosomes only
#burden <- burden[(nchar(tab$REF)==1 & nchar(tab$ALT)==1),] ## SNPs only

n_vars<-nrow(unique(burden[,c("CHROM", "POS")]))
main=paste("Non-synonymous autosomal singletons: MGRB,", n_vars, "variants")

## variants, patient ID
samps<-data.frame(burden$SAMPLE)
samps<-data.frame(table(samps))

## histogram
num_bins<-max(sort(unique(samps$Freq)))

ggplot(samps, aes(x=Freq)) + ggtitle(main) +
  geom_histogram(aes(y=..density..), breaks=seq(0,num_bins,1), color="steelblue4", fill="whitesmoke") +
  #geom_line(data=samps, aes(y=dnorm(Freq, mean(Freq), sd(Freq))),color="dodgerblue4", linetype="dashed", size=0.5) +
  xlab("n variants") + ylab("density") +
  geom_vline(aes(xintercept=round(mean(Freq),0)), color="red", linetype="dashed", size=0.5) +
  #geom_vline(aes(xintercept=round(sd(Freq),0)), color="black", linetype="dashed", size=0.5) +
  theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
        panel.background=element_blank(), axis.line=element_line(colour="white"), 
        axis.text=element_text(size=12), 
        axis.text.x=element_text(face="bold", size=10, angle=0),
        axis.title.x=element_text(size=12), 
        axis.title.y=element_text(size=12), 
        panel.border=element_rect(colour="black", fill=NA, size=1))

#ggsave(paste0(outPath, "mgrb_nonsynonymous_singletons.pdf"), width=7, height=5, device="pdf")
