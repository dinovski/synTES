## heatmap of mutations MAF<=1% in top genes in lrrk2/gba carriers
## GBA N370S (rs76763715) and GBA L444P (rs421016)
## LRRK2 G2019S (rs34637584)
library(data.table)
library(ggplot2)
library(forcats)
library(RColorBrewer)
library(pheatmap)

inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_2021/tables_and_variants/gba_lrrk2/'

pd_info <- read.table("~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/sample_info/ALL/pdseq_sample_info_all.txt", header=TRUE, stringsAsFactors=FALSE)

## rsIDs used to define carriers
rs_ids <- c("rs34637584", "rs76763715", "rs421016")

n_cases=496
n_mgrb=2516

case.tab <- read.table(paste0(inPath, 'gba_lrrk2_cases_variants_top_skato_genes.txt'), header=TRUE, stringsAsFactors=FALSE)
case.tab <- case.tab[,c("SAMPLE", "GT", "COHORT", "GENE", "rsID")]
case.tab$GENE[case.tab$rsID=="rs421016"]<-"GBA_L444P"
case.tab$GENE[case.tab$rsID=="rs76763715"]<-"GBA_N370S"
case.tab$GENE[case.tab$rsID=="rs34637584"]<-"LRRK2_G2019S"

mgrb.tab <- read.table(paste0(inPath, 'gba_lrrk2_mgrb_variants_top_skato_genes.txt'), header=TRUE, stringsAsFactors=FALSE)
mgrb.tab <- mgrb.tab[,c("SAMPLE", "GT", "COHORT", "GENE", "rsID")]
mgrb.tab$GENE[mgrb.tab$rsID=="rs421016"]<-"GBA_L444P"
mgrb.tab$GENE[mgrb.tab$rsID=="rs76763715"]<-"GBA_N370S"
mgrb.tab$GENE[mgrb.tab$rsID=="rs34637584"]<-"LRRK2_G2019S"

## carriers with at least 1 rare nonsynonymous variant in a top gene
## cases
case_ids <- case.tab$SAMPLE[duplicated(case.tab$SAMPLE)]
case.tab <- case.tab[case.tab$SAMPLE %in% case_ids,]
case.gba.ids <- case.tab[case.tab$rsID %in% c("rs76763715", "rs421016"),"SAMPLE"]
case.lrrk2.ids <- case.tab[case.tab$rsID %in% c("rs34637584"),"SAMPLE"]

case.gba.ids[case.gba.ids %in% case.lrrk2.ids] ## carriers of mutations in gba+lrrk2

## exclude carrier rsIDs
#case.tab <- case.tab[!case.tab$rsID %in% rs_ids,]

case.gba <- data.frame(table(case.tab[case.tab$SAMPLE %in% case.gba.ids,"GENE"]))
colnames(case.gba) <- c("GENE", "gba.cases")
case.lrrk2 <- data.frame(table(case.tab[case.tab$SAMPLE %in% case.lrrk2.ids,"GENE"]))
colnames(case.lrrk2) <- c("GENE", "lrrk2.cases")

cases.tot <- merge(case.gba, case.lrrk2, by="GENE", all=TRUE)

## MGRB
mgrb_ids <- mgrb.tab$SAMPLE[duplicated(mgrb.tab$SAMPLE)]
mgrb.tab <- mgrb.tab[mgrb.tab$SAMPLE %in% mgrb_ids,]
mgrb.gba.ids <- mgrb.tab[mgrb.tab$rsID %in% c("rs76763715", "rs421016"),"SAMPLE"]
mgrb.lrrk2.ids <- mgrb.tab[mgrb.tab$rsID %in% c("rs34637584"),"SAMPLE"]

mgrb.gba.ids[mgrb.gba.ids %in% mgrb.lrrk2.ids]

## exclude carrier rsIDs
#case.tab <- case.tab[!case.tab$rsID %in% rs_ids,]

## get counts for lrrk2 and gba carriers
mgrb.gba <- data.frame(table(mgrb.tab[mgrb.tab$SAMPLE %in% mgrb.gba.ids,"GENE"]))
colnames(mgrb.gba) <- c("GENE", "gba.mgrb")
mgrb.lrrk2 <- data.frame(table(mgrb.tab[mgrb.tab$SAMPLE %in% mgrb.lrrk2.ids,"GENE"]))
colnames(mgrb.lrrk2) <- c("GENE", "lrrk2.mgrb")

mgrb.tot <- merge(mgrb.gba, mgrb.lrrk2, by="GENE", all=TRUE)

## merge
tab <- merge(cases.tot, mgrb.tot, by="GENE", all=TRUE, sort=FALSE)
tab[is.na(tab)]<-0
tab[-1] <- apply(tab[-1], 2, as.numeric)

tab <- tab[,c("GENE", "gba.cases", "gba.mgrb", "lrrk2.cases", "lrrk2.mgrb")]
rownames(tab) <- tab$GENE

##---------------------------
mat <- as.matrix(sapply(tab[,-1], as.numeric))
rownames(mat) <- tab$GENE
mat[,c("lrrk2.cases", "gba.cases")] <- mat[,c("lrrk2.cases", "gba.cases")]/n_cases
mat[,c("lrrk2.mgrb", "gba.mgrb")] <- mat[,c("lrrk2.mgrb", "gba.mgrb")]/n_mgrb

pheatmap(mat, show_rownames=TRUE, display_numbers=FALSE, cluster_rows=F, cluster_cols=F, scale="row")

# scale_rows <- function(x) {
#     m = apply(x, 1, mean, na.rm = T)
#     s = apply(x, 1, sd, na.rm = T)
#     return((x - m) / s)
# }

#mat <- t(apply(mat, 1, function(x) { x - mean(x, na.rm=T)})) #center
mat <- t(apply(mat, 1, function(x) { (x - mean(x, na.rm=T)) / sd(x, na.rm=T)})) #scale
pheatmap(mat, show_rownames=TRUE, display_numbers=FALSE, cluster_rows=F, cluster_cols=F, scale="none")
         
#pheatmap(mat, show_rownames=TRUE, display_numbers=FALSE,
#         scale="row", cluster_rows=F, cluster_cols=F,
#         col = colorRampPalette(rev(brewer.pal(5, "RdBu")))(255))


## manual heatamp
mat.melt <- melt(mat) # counts scaled by gene
tab.melt <- melt(tab) # absolute counts

## set gene order to match individual count heatmap

#mat.melt$Var1 <- factor(mat.melt$Var1, levels=c("GBA_L444P", "GBA_N370S", "GBA", "LRRK2_G2019S", "LRRK2", "ARFGAP3",
#                                                "ARHGEF1", "MAP2K3", "PKN2", "PTPRR", "PTPRS", "TEAD2"))

mat.melt$Var1 <- factor(mat.melt$Var1, levels=c("GBA_L444P", "GBA_N370S", "GBA", "LRRK2_G2019S", "LRRK2",
                                                "ARHGEF1", "MAP2K3", "PTPRR", "PTPRS", "TEAD2", "PKN2", "HKR1"))


## manual breaks
#quantile(mat.melt$value)
# breaks = seq(0, 1, length.out=5)
# hm.colors <- gplots::colorpanel(5, "royalblue2", "lightgoldenrod", "red3")
# gradient1 = colorpanel(sum(breaks[-1]<0.25), "deepskyblue3", "deepskyblue3")
# gradient2 = colorpanel(sum(breaks[-1]>=0.25 & breaks[-1]<0.75 ), "cadetblue1", "lightgoldenrod", "lightpink")
# gradient3 = colorpanel(sum(breaks[-1]>=0.75), "red", "red")
# hm.colors = c(gradient1,gradient2,gradient3)

#hm.colors=rev(brewer.pal(7,"YlGnBu"))
hm.colors=colorRampPalette(rev(brewer.pal(n=7, name = "RdYlBu")))(100)

ggplot(data = mat.melt, aes(Var2, Var1, fill = value)) + geom_tile(color="black") +
    guides(fill = guide_colourbar(barwidth = 0.5, barheight = 8)) +
    geom_text(label=tab.melt$value) +
    scale_fill_gradientn(limits=c(-1.5, 1.5), colours = hm.colors, na.value="white", name="") +
    theme_classic() + theme(axis.text.x = element_text(angle=45, vjust = 0.5, size = 10, color="black"),
                            axis.text.y = element_text(vjust = 0.5, size=12, color="black"),
                            axis.title=element_blank())

##-------------------------------------
## individual counts: rows=ID, columns=gene
dat <- rbind(case.tab, mgrb.tab)
dat <- dat[,c("SAMPLE", "GENE")]

#options(ztable.type="html")
#z.tab <- ztable(table(dat)) %>%
#    makeHeatmap(palette="YlOrRd",rows=c(1,3,4),margin=1)

## manual table
dat <- as.data.frame.matrix(table(dat))

## if showing only case/control info
#dat$group <- ifelse(rownames(dat) %in% case.tab$SAMPLE, "case", "control")

## replace sample name with Dx
dat$SAMPLE<-rownames(dat)
colnames(pd_info)[colnames(pd_info) =="sample_id"]<-"SAMPLE"
dat <- merge(dat, pd_info[,c("SAMPLE", "diagnosis")], by="SAMPLE", all.x=TRUE)

dat$diagnosis[is.na(dat$diagnosis)]<-"control"
dat$diagnosis[dat$diagnosis=="LBD_PD_dementia"]<-"LBD"
dat$diagnosis[dat$diagnosis=="LBD_dementia_with_Lewy_bodies"]<-"LBD"
dat$diagnosis[dat$diagnosis=="PD_G2019S"]<-"PD"
colnames(dat)[colnames(dat)=="diagnosis"]<-"group"

colnames(dat)
dat <- dat[,c("group", "GBA_L444P", "GBA_N370S", "LRRK2_G2019S", "GBA", "LRRK2", "ARHGEF1", "MAP2K3", "PTPRR", "PTPRS", "TEAD2", "PKN2", "HKR1")]

#dat <- dat[order(dat$group, decreasing=F),]
#dat <- dat[order(dat$GBA, decreasing=F),]
## number cases/controls to prevent grouping by Dx
length(dat$group)
dat$group <- paste0(dat$group, "_", seq(1:length(dat$group)))
dat$group <- factor(dat$group, levels=c("LBD_1", "LBD_3", "PD_10", "PD_15",
                                        "LBD_2", "PD_18", "MSA_4", "PD_13", "LBD_5",
                                        "LBD_PD_6", "PD_19", "PD_17",
                                        "PD_14", "PD_16",
                                        "control_11", "control_12", "control_7", "control_9", "control_8"))
#new_labels <- gsub("\\_.*", "", dat$group)
#dput(dat$group)
new_labels <- c("LBD", "LBD", "PD", "PD",
                "LBD", "PD", "MSA", "PD", "LBD", 
                "LBD_PD", "PD", "PD", "PD", "PD",
                "control", "control", "control", "control", "control")

#write.table(dat, file=paste0(inPath, "case_mgbr_count_top_genes.txt"), quote=F, row.names=F)

dat.m <- melt(dat)

#ggplot(data = dat.m, aes(variable, fct_reorder(group, value), fill = value)) +
ggplot(data = dat.m, aes(variable, group, fill = value)) +
    geom_tile(color="black") + coord_flip() +
    scale_y_discrete(labels=new_labels) +
    guides(fill = guide_colourbar(barwidth = 0.5, barheight = 8)) +
    geom_text(label=dat.m$value, angle=0) +
    scale_fill_gradientn(limits=c(0, 1), colours = c("lightcyan", "salmon"), na.value="white", name="") +
    theme_classic() +
    theme(axis.text.x = element_text(angle=90, vjust=0, size=12, color="black"),
          axis.text.y = element_text(angle=0, vjust=0.5, size=12, color="black"),
          legend.position="none",
          axis.title=element_blank())

