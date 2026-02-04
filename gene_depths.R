library(car)
library(ggpubr)

## sample info
kg_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/1kg_pops.csv"
pd_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/pdseq_pops.csv"
mgrb_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/mgrb_pops.csv"

kg_pops <- read.csv(kg_pops_file, header=TRUE)
pd_pops <- read.csv(pd_pops_file, header=TRUE)
mgrb_pops <- read.csv(mgrb_pops_file, header=TRUE)

all_pops <- rbind(kg_pops, mgrb_pops, pd_pops)

## PDseq sample info
pd_info <- read.table("~/Dropbox/WI/AD_PD/CURRENT_FILES/sample_info/ALL/pdseq_sample_info_all.txt", header=TRUE)

##------------
## PCA
princomp <- read.table("~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/sequencing/pca_mgrb_phase2/pd_mgrb.eigenvec", header=FALSE, sep=' ')
princomp <- princomp[,2:12]
colnames(princomp) <- c("ID", "PC1", "PC2", "PC3", "PC4", "PC5", "PC6", "PC7", "PC8", "PC9", "PC10")

##------------
## depth per site/per individual
all.gd <- read.table("~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_MARCH_2020/joint_calling/tables_and_variants/QC/with_hapmap/joint.gdepth", header=TRUE, check.names=FALSE)

all.gd <- all.gd[,-(1:2)] 
all.gd[all.gd=="."]<-NA

all.gd[-1] <- sapply(all.gd[-1], as.character)
all.gd[-1] <- sapply(all.gd[-1], as.numeric)

## mean depth per gene
mean.depths <- aggregate(all.gd[,-1], by=list(all.gd$GENE), FUN=mean, na.rm=TRUE)

## depth per gene/per individual
all.depths <- mean.depths
rownames(all.depths) <- paste0(all.depths$Group.1, "_depth")
all.depths$Group.1 <- NULL

gene.depths <- data.frame(t(all.depths), check.names=FALSE)
gene.depths$ID <- rownames(gene.depths)

## depth differences between cases/controls
gene<-"MAP2K3"
gind <- which(gsub("_depth", "", colnames(gene.depths))==gene)

dp <- data.frame(depth=gene.depths[,gind], ID=gene.depths$ID)

dp.pop <- merge(dp, all_pops, by="ID")
table(dp.pop$POP)
dp.pop$group <- ifelse(dp.pop$POP=="PD_CASE", 1, 0)
sum(dp.pop$group)

mean(dp.pop[dp.pop$POP=="PD_CASE","depth"])
mean(dp.pop[dp.pop$POP=="CEU_CTRL","depth"])
mean(dp.pop[dp.pop$POP=="MGRB","depth"])

ggdensity(dp.pop[dp.pop$POP=="PD_CASE","depth"], xlab="depth")

hist(dp.pop$depth)
ggdensity(dp.pop$depth)
ggqqplot(dp.pop$depth)
qqPlot(dp.pop$depth)
shapiro.test(dp.pop$depth)

#tt <- t.test(dp.pop$depth, group)
wt <- wilcox.test(dp.pop$depth, dp.pop$group)

## 1=cases; 0=controls
ggboxplot(dp.pop, x = "group", y = "depth", 
          color = "group", palette = c("#00AFBB", "#E7B800"),
          ylab = "mean depth", xlab = "")
