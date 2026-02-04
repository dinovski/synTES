## density plot of variants (significant or rare NS variants in signficiant genes per individual

## individual level data from /data2/dina/ADPD/PDSEQ/analysis/scripts/06_indGT*.sh
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_MARCH_2020/joint_calling/tables_and_variants/'

## all quality filtered autosomal SNVs MAF <= 0.10 in cases and mgrb per sample
cases_all <- read.table(paste0(inPath, "cases.all.samp_ids.txt"),
                        header=TRUE, stringsAsFactors = FALSE, sep='\t')

mgrb_all <- read.table(paste0(inPath, "mgrb.all.samp_ids.txt"),
                       header=TRUE, stringsAsFactors = FALSE)

## variant level Fisher's exact test:
topvars <- read.table('~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/shared_variants/fisher/top_vars.garvan.no_fe.sim10000.txt')
topvars <- topvars[topvars$adjusted.pval<0.1,]

## significant variants
topvars_vars <- data.frame(var=paste(topvars$CHROM, topvars$POS, topvars$REF, topvars$ALT, sep=":"))

## cases
cases_vars <- data.frame(var=paste(cases_all$CHROM, cases_all$POS, cases_all$REF, cases_all$ALT, sep=":"))
cases_sig <- cases_all[cases_vars$var %in% topvars_vars$var,]

cases <- data.frame(cases_sig$SAMPLE)
cases <- data.frame(table(cases))
cases$cohort <- rep("cases", nrow(cases))
colnames(cases) <- c("id", "Freq", "cohort")

## mgrb
mgrb_vars <- data.frame(var=paste(mgrb_all$CHROM, mgrb_all$POS, mgrb_all$REF, mgrb_all$ALT, sep=":"))
mgrb_sig <- mgrb_all[mgrb_vars$var %in% topvars_vars$var,]

mgrb <- data.frame(mgrb_sig$SAMPLE)
mgrb <- data.frame(table(mgrb))
mgrb$cohort <- rep("mgrb", nrow(mgrb))
colnames(mgrb) <- c("id", "Freq", "cohort")

## id, frequency of variants of interest, cohort
dat <- rbind(cases, mgrb)

## histogram + density plot
num_bins<-max(sort(unique(dat$Freq)))

## mean variant count in cases and controls
mu <- ddply(dat, "cohort", summarise, grp.mean=mean(Freq))

ggplot(dat, aes(x=Freq, color=cohort, fill=cohort)) +
    scale_color_npg() + scale_fill_npg() +
    #geom_histogram(alpha=0.5, breaks=seq(0,num_bins,1)) +
    #geom_histogram(aes(y=..density..), alpha=0.1,  breaks=seq(0,num_bins,1), position="identity") +
    geom_density(alpha=.1) + xlab("total variants") + scale_x_continuous(labels=c("1", "", "2", "", "3")) +
    geom_vline(data=mu, aes(xintercept=grp.mean, color=cohort), linetype="dashed") +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.title=element_blank(),
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=14, margin=margin(t=15)), 
          axis.title.y=element_text(size=14, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))

##-------------------
## gene-based analysis
## top significant genes
topgenes <- read.table('~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/shared_variants/skato/skato_nonsynon_no_covars_qadj.txt', header=TRUE, stringsAsFactors=FALSE)
topgenes$bonf <- p.adjust(topgenes$pval, method="bonferroni")
#topgenes <- topgenes[topgenes$adj_pval<0.05,]
topgenes <- topgenes[topgenes$bonf<0.05,"gene"]

## qual filtered nonsynonymous MAF <= 5%
cases_ns <- read.table(paste0(inPath, "cases.nonsynonymous.samp_ids.txt"),
                       header=TRUE, stringsAsFactors = FALSE)
## exclude singletons
cases_ns <- cases_ns[cases_ns$AC>1,]
cases_ns$AC <- NULL
cases_ns$AN <- NULL

## MAF <= 0.01
cases_ns <- cases_ns[rowSums(cases_ns[grep("AC_", colnames(cases_ns))])/rowSums(cases_ns[grep("AN_", colnames(cases_ns))]) < 0.01,] ## maf<1%

## variants in significant genes
cases_sig <- cases_ns[cases_ns$GENE %in% topgenes,]

cases <- data.frame(cases_sig$SAMPLE)
cases <- data.frame(table(cases))
cases$cohort <- rep("cases", nrow(cases))
colnames(cases) <- c("id", "Freq", "cohort")

##--------
## MGRB
mgrb_ns <- read.table(paste0(inPath, "mgrb.nonsynonymous.samp_ids.txt"),
                       header=TRUE, stringsAsFactors = FALSE)
## exclude singletons
mgrb_ns <- mgrb_ns[mgrb_ns$AC>1,]
mgrb_ns$AC <- NULL
mgrb_ns$AN <- NULL

## MAF <= 0.01
mgrb_ns <- mgrb_ns[rowSums(mgrb_ns[grep("AC_", colnames(mgrb_ns))])/rowSums(mgrb_ns[grep("AN_", colnames(mgrb_ns))]) < 0.01,] ## maf<1%

## variants in significant genes
mgrb_sig <- mgrb_ns[mgrb_ns$GENE %in% topgenes,]

mgrb <- data.frame(mgrb_sig$SAMPLE)
mgrb <- data.frame(table(mgrb))
mgrb$cohort <- rep("mgrb", nrow(mgrb))
colnames(mgrb) <- c("id", "Freq", "cohort")

## plot
plot(density(mgrb$Freq), main="", col="steelblue")
lines(density(cases$Freq), col="salmon")

## id, frequency of variants of interest, cohort
dat <- rbind(cases, mgrb)

ggplot(dat, aes(x=Freq, color=cohort, fill=cohort)) + geom_density()

## histogram + density plot
num_bins<-max(sort(unique(dat$Freq)))

## mean variant count in cases and controls
mu <- ddply(dat, "cohort", summarise, grp.mean=mean(Freq))

ggplot(dat, aes(x=Freq, color=cohort, fill=cohort)) +
    scale_color_npg() + scale_fill_npg() +
    geom_vline(data=mu, aes(xintercept=grp.mean, color=cohort), linetype="dashed") +
    #geom_histogram(alpha=0.5, breaks=seq(0,num_bins,1)) +
    geom_density(alpha=.1) + scale_x_continuous(labels=c("1", "", "2", "", "3")) +
    #geom_histogram(aes(y=..density..), alpha=0.1,  breaks=seq(0,num_bins,1), position="identity") +
    xlab("total variants") +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12),
          legend.title=element_blank(),
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=14, margin=margin(t=15)), 
          axis.title.y=element_text(size=14, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))

