## histograms/density plots of variants in gba or lrrk2 carriers v. all other cases
## (significant or rare NS variants in signficiant genes per individual

library(ggplot2)
library(plyr)

## individual level data from /data2/dina/ADPD/PDSEQ/analysis/scripts/06_indGT*.sh
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_MARCH_2020/joint_calling/tables_and_variants/'

## LRRK2 rs34637584 and GBA rs76763715 carriers
idPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_MARCH_2020/joint_calling/tables_and_variants/'
gba_ids <- read.table(paste0(idPath, "gba_cases.txt"), stringsAsFactors=FALSE)
lrrk2_ids <- read.table(paste0(idPath, "lrrk2_cases.txt"), stringsAsFactors=FALSE)

## all quality filtered autosomal SNVs MAF <= 0.01 in cases and mgrb per sample
cases_all <- read.table(paste0(inPath, "cases.all.samp_ids.txt"),
                        header=TRUE, stringsAsFactors = FALSE, sep='\t')

cases_carrier <- cases_all[cases_all$SAMPLE %in% gba_ids[,1],]
cases_noncarrier <- cases_all[!cases_all$SAMPLE %in% gba_ids[,1],]
    
## variant level
##---------
## top variants cases v. MGRB
topvars <- read.table('~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/shared_variants/fisher/top_vars.garvan.no_clinvar.no_fe.sim10000.txt', stringsAsFactors=FALSE)
topvars <- topvars[topvars$adjusted.pval<0.1,]
topvars$var <- paste(topvars$CHROM, topvars$POS, topvars$REF, topvars$ALT, sep=":")

## OR

## top variants carrier v. non-carrier cases: GBA or LRRK2
#topvars <- read.table('~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/gba_lrrk2/single_variant/cast_nonsynon_vars_GBA_qadj.txt', header=TRUE, stringsAsFactors=FALSE)
#topvars <- read.table('~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/gba_lrrk2/single_variant/cast_nonsynon_vars_LRRK2_qadj.txt', header=TRUE, stringsAsFactors=FALSE)
#topvars <- topvars[topvars$p.bonf<0.05,]

##---------

## carriers
cases_carrier$var <- paste(cases_carrier$CHROM, cases_carrier$POS, cases_carrier$REF, cases_carrier$ALT, sep=":")
carriers_sig <- cases_carrier[cases_carrier$var %in% topvars$var,]

carriers <- data.frame(carriers_sig$SAMPLE)
carriers <- data.frame(table(carriers))
carriers$cohort <- rep("carriers", nrow(carriers))
colnames(carriers) <- c("id", "Freq", "cohort")

## noncarriers
cases_noncarrier$var <- paste(cases_noncarrier$CHROM, cases_noncarrier$POS, cases_noncarrier$REF, cases_noncarrier$ALT, sep=":")
noncarriers_sig <- cases_noncarrier[cases_noncarrier$var %in% topvars$var,]

noncarriers <- data.frame(noncarriers_sig$SAMPLE)
noncarriers <- data.frame(table(noncarriers))
noncarriers$cohort <- rep("noncarriers", nrow(noncarriers))
colnames(noncarriers) <- c("id", "Freq", "cohort")

## id, frequency of variants of interest, cohort
dat <- rbind(carriers, noncarriers)

## histogram + density plot
num_bins<-max(sort(unique(dat$Freq)))

## mean variant count in cases and controls
mu <- plyr::ddply(dat, "cohort", summarise, grp.mean=mean(Freq))

## density plot
ggplot(dat, aes(x=Freq, color=cohort, fill=cohort)) +
    scale_color_manual(values=c("#E69F00", "#3C5488B2")) +
    scale_fill_manual(values=c("#E69F00", "#3C5488B2")) +
    xlim(c(0,3)) +
    #geom_histogram(alpha=0.5, breaks=seq(0,num_bins,1)) +
    #geom_histogram(aes(y=..density..), alpha=0.1,  breaks=seq(0,num_bins,1), position="identity") +
    geom_density(alpha=0.4) + xlab("total variants") + 
    geom_vline(data=mu, aes(xintercept=grp.mean, color=cohort), linetype="dashed") +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.title=element_blank(),
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)), 
          axis.title.y=element_text(size=12, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))

## violin plot
ggplot(dat, aes(x=cohort, y=Freq)) + 
    scale_fill_manual(values=c("#E69F00", "#3C5488B2")) +
    geom_violin(aes(fill=cohort), trim=FALSE) +
    geom_boxplot(width=0.1) + #stat_summary(fun.y=median, geom="point", size=1, color="black") +
    theme(panel.grid.major=element_blank(),
          panel.grid.minor=element_blank(), 
          panel.background=element_blank(),
          legend.title=element_blank(),
          axis.line=element_line(colour="black"))

##-------------------
## gene-based analysis
## top significant genes
topgenes <- read.table('~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/gba_lrrk2/single_variant/cast_nonsynon_genes_GBA.txt', header=TRUE, stringsAsFactors=FALSE)
topgenes <- topgenes[topgenes$p.bonf<0.05,"gene"]

## qual filtered nonsynonymous MAF <= 5%
cases_ns <- read.table(paste0(inPath, "cases.nonsynonymous.samp_ids.txt"),
                       header=TRUE, stringsAsFactors = FALSE)

## MAF <= 0.01
cases_ns <- cases_ns[rowSums(cases_ns[grep("AC_", colnames(cases_ns))])/rowSums(cases_ns[grep("AN_", colnames(cases_ns))]) < 0.01,] ## maf<1%

cases_carrier <- cases_ns[cases_ns$SAMPLE %in% gba_ids[,1],]
cases_noncarrier <- cases_ns[!cases_ns$SAMPLE %in% gba_ids[,1],]

## variants in significant genes
## carriers
carriers_sig <- cases_carrier[cases_carrier$GENE %in% topgenes,]

carriers <- data.frame(carriers_sig$SAMPLE)
carriers <- data.frame(table(carriers))
carriers$cohort <- rep("carriers", nrow(carriers))
colnames(carriers) <- c("id", "Freq", "cohort")

## noncarriers
noncarriers_sig <- cases_noncarrier[cases_noncarrier$GENE %in% topgenes,]

noncarriers <- data.frame(noncarriers_sig$SAMPLE)
noncarriers <- data.frame(table(noncarriers))
noncarriers$cohort <- rep("noncarriers", nrow(noncarriers))
colnames(noncarriers) <- c("id", "Freq", "cohort")

## plot
plot(density(noncarriers$Freq), main="", col="steelblue")
lines(density(carriers$Freq), col="salmon")

## id, frequency of variants of interest, cohort
dat <- rbind(carriers, noncarriers)

ggplot(dat, aes(x=Freq, color=cohort, fill=cohort)) + geom_density()

## histogram + density plot
num_bins<-max(sort(unique(dat$Freq)))

## mean variant count in cases and controls
mu <- ddply(dat, "cohort", summarise, grp.mean=mean(Freq))

ggplot(dat, aes(x=Freq, color=cohort, fill=cohort)) +
    scale_color_manual(values=c("#E69F00", "#3C5488B2")) +
    scale_fill_manual(values=c("#E69F00", "#3C5488B2")) +
    xlim(c(0,4)) +
    geom_vline(data=mu, aes(xintercept=grp.mean, color=cohort), linetype="dashed") +
    #geom_histogram(alpha=0.5, breaks=seq(0,num_bins,1)) +
    geom_density(alpha=.2) + 
    #geom_histogram(aes(y=..density..), alpha=0.1,  breaks=seq(0,num_bins,1), position="identity") +
    xlab("total variants") +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), 
          panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.title=element_blank(),
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=14, margin=margin(t=15)), 
          axis.title.y=element_text(size=14, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))

## violin plot
ggplot(dat, aes(x=cohort, y=Freq)) + 
    scale_fill_manual(values=c("#E69F00", "#3C5488B2")) +
    geom_violin(aes(fill=cohort), trim=FALSE) +
    geom_boxplot(width=0.1) + #stat_summary(fun.y=median, geom="point", size=1, color="black") +
    theme(panel.grid.major=element_blank(),
          panel.grid.minor=element_blank(), 
          panel.background=element_blank(),
          legend.title=element_blank(),
          axis.line=element_line(colour="black"))

ggplot(dat, aes(x=cohort, y=Freq)) + 
    scale_fill_manual(values=c("#E69F00", "#3C5488B2")) +
    geom_boxplot(aes(fill=cohort), width=0.1) + #stat_summary(fun.y=median, geom="point", size=1, color="black") +
    theme(panel.grid.major=element_blank(),
          panel.grid.minor=element_blank(), 
          panel.background=element_blank(),
          legend.title=element_blank(),
          axis.line=element_line(colour="black"))


