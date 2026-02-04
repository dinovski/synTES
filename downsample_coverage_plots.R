## coverage plot of joint callset (cases+mgrb) versus downsampled

inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_2021/tables_and_variants/QC/'

pd_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/pdseq_pops.csv"
mgrb_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/mgrb_pops.csv"

pd_pops <- read.csv(pd_pops_file, header=TRUE)
mgrb_pops <- read.csv(mgrb_pops_file, header=TRUE)
all_pops<-rbind(pd_pops, mgrb_pops)
colnames(all_pops)<-c("POP", "sample")

cases_ids <- as.character(all_pops[all_pops$POP=="PD_CASE","sample"])
mgrb_ids <- as.character(all_pops[all_pops$POP=="MGRB","sample"])

## joint stats
psc <- read.table(paste0(inPath, "joint.psc.stats.txt"), header=TRUE, stringsAsFactors=FALSE) ## all QC filtered SNVs
psc.ids <- merge(psc, all_pops, by="sample", all.x=TRUE)
psc.ids$POP <- factor(psc.ids$POP)

## case only variant callset
psc.ds <- read.table("~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/association/all_reads/psc.stats.txt", header=TRUE, stringsAsFactors=FALSE) ## all QC filtered SNVs

## downsampled stats
psc.ds <- read.table("~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/association/downsampling_3/ds3.psc.stats.txt", header=TRUE, stringsAsFactors=FALSE) ## all QC filtered SNVs
#psc.ds <- read.table("~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/association/downsampling_4/ds4.psc.stats.txt", header=TRUE, stringsAsFactors=FALSE) ## all QC filtered SNVs
psc.ds$POP <- "downsampled"

## merge joint and downdampled data
dat <- merge(psc.ids[,c("sample", "POP", "average_depth")], psc.ds[,c("sample", "POP", "average_depth")], all=TRUE)

dat$POP<-as.character(dat$POP)
dat$POP[dat$POP=="PD_CASE"]<-"cases"
dat$POP<-factor(dat$POP, levels=c("MGRB", "downsampled", "cases"))
my_cols=c("slategray", "royalblue", "dodgerblue")
#my_cols=c("skyblue", "royalblue", "dodgerblue", "paleturquoise")

group_means = dat %>% group_by(POP) %>% dplyr::summarize(Mean = mean(average_depth, na.rm=TRUE))
group_means$Mean <- round(group_means$Mean, 2)
group_means <- data.frame(group_means)

group_medians = dat %>% group_by(POP) %>% dplyr::summarize(Median = median(average_depth, na.rm=TRUE))
group_medians$Median <- round(group_medians$Median, 2)
group_medians <- data.frame(group_medians)

## boxplot/violin
ggplot(dat, aes(x=average_depth, y=POP, color=POP, fill=POP)) + 
  #geom_boxplot(outlier.size=1, outlier.shape=21, outlier.fill="whitesmoke") +
  geom_violin() + 
  stat_summary(fun=median, geom="point", shape=19, size=2, color="whitesmoke") +
  stat_summary(geom = 'text', label = group_medians[,2], hjust=-1, vjust=-1) +
  #stat_summary(geom = 'text', label = group_means[,2], hjust=-1, vjust=-1) +
  #geom_violin() + geom_boxplot() +
  xlab("median depth") + ylab("") +
  scale_color_manual(values=my_cols) + scale_fill_manual(values=my_cols) +
  theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
        panel.background=element_blank(), axis.line=element_line(colour="white"),
        legend.title=element_blank(), legend.position="none",
        axis.text.x=element_text(face="bold", size=14, angle=0),
        axis.text.y=element_text(size=12, margin=margin(t=15)),
        axis.title.x=element_text(size=16, margin=margin(t=15)), 
        axis.title.y=element_text(size=14, margin=margin(r=15)), 
        panel.border=element_rect(colour="black", fill=NA, size=1))

## density
ggplot(dat, aes(x=average_depth, color=POP, fill=POP)) + 
  geom_density(alpha=0.1) +
  scale_color_manual(values=my_cols) + scale_fill_manual(values=my_cols) +
  theme(panel.grid.major=element_line(color="gray96", size=0.5), 
        panel.grid.minor=element_blank(),
        panel.background=element_blank(),
        axis.line=element_line(colour="white"), 
        axis.text=element_text(size=14),
        legend.title=element_blank(), legend.position="none",
        axis.text.x=element_text(face="bold", size=14, angle=0),
        axis.text.y=element_text(face="bold", size=14, angle=0),
        axis.title.x=element_text(size=14, margin=margin(t=15)), 
        axis.title.y=element_text(size=14, margin=margin(r=15)), 
        panel.border=element_rect(colour="black", fill=NA, size=1))
  