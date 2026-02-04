
library(RColorBrewer)
library(ggplot2)

## mgrb phase2 only
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/sequencing/pca_mgrb_phase2/'
## predicted non-euro MGRB samples excluded
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/sequencing/pca_mgrb_euro/'

##-----------------
## PCA
##-----------------

## PDseq sample info
pd_info <- read.table("~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/sample_info/ALL/pdseq_sample_info_all.txt", header=TRUE)

kg_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/1kg_pops.csv"
pd_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/pdseq_pops.csv"
#mgrb_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/mgrb_pops.csv" ## 2572
mgrb_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/sample_info/MGRB/mgrb_phase2_ancestry.csv"
aj_pops_file="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/sequencing/bray_ids.csv"

kg_pops <- read.csv(kg_pops_file, header=TRUE)
pd_pops <- read.csv(pd_pops_file, header=TRUE)

mgrb_pops <- read.csv(mgrb_pops_file, header=TRUE)
colnames(mgrb_pops)[colnames(mgrb_pops)=="sampleID"] <- "ID"
mgrb_pops$POP="MGRB"
#mgrb_pops[which(mgrb_pops$predictedEurPop=="FIN"),"POP"]<-"MGRB_FIN" ##no outliers in predicted FINNs

aj_pops <- read.csv(aj_pops_file, header=FALSE)
colnames(aj_pops) <- c("POP", "ID")

#all_pops <- rbind(aj_pops, kg_pops, mgrb_pops, pd_pops)
all_pops <- rbind(kg_pops, mgrb_pops[,c("POP", "ID")], pd_pops)

## 1KG that overlap internal CEU controls samples to exclude from PCA
#ceu_exclude <- pd_pops[pd_pops$POP=="CEU_CTRL","ID"]
#write.table(data.frame(id=ceu_ctrls), file=paste0(inPath,'ceu_ctrl_ids.txt'), quote=F, row.names=F)

##----------------------------------
## PD, MGRB only
eval <- read.table(paste0(inPath, "pd_mgrb.eigenval"), header=F)
evec <- read.table(paste0(inPath, "pd_mgrb.eigenvec"), header=F, sep=' ')

## PD, MGRB, CEU controls
eval <- read.table(paste0(inPath, "jc.eigenval"), header=F)
evec <- read.table(paste0(inPath, "jc.eigenvec"), header=F, sep=' ')

## PD, CEU, MGRB (all or phase2), 1KG phase3
eval <- read.table(paste0(inPath, "jc_hapmap3.eigenval"), header=F)
evec <- read.table(paste0(inPath, "jc_hapmap3.eigenvec"), header=F, sep=' ')

## PD, CEU, MGRB (all or phase2), 1KG phase3, 471 AJ
#eval <- read.table(paste0(inPath, "jc_hapmap3_aj.eigenval"), header=F)
#evec <- read.table(paste0(inPath, "jc_hapmap3_aj.eigenvec"), header=F, sep=' ')

## PD, MGRB, AJ
#eval <- read.table(paste0(inPath, "pd_mgrb_aj.eigenval"), header=F)
#evec <- read.table(paste0(inPath, "pd_mgrb_aj.eigenvec"), header=F, sep=' ')

## if all MGRB samples
#all_pops <- rbind(kg_pops, pd_pops)
#mgrb_ids <- evec[!evec[,1] %in% all_pops[,2],][,1]
#mgrb_pops <- data.frame(POP=rep("MGRB", length(mgrb_ids)), ID=mgrb_ids)
#all_pops <- rbind(kg_pops, pd_pops, mgrb_pops)

##----------------------------------
evec <- evec[,1:7]
names(evec) <- c("FID","ID","PC1","PC2","PC3","PC4","PC5")

nrow(kg_pops[kg_pops$ID %in% evec$ID,]) #1722 hapmap
nrow(mgrb_pops[mgrb_pops$ID %in% evec$ID,]) #2518

## variance explained by PCs
## sum of squared factor loadings
## sum of eigenvalues should equal total variance
names(eval)<-"eval"
eval.df <- data.frame(eval=eval, PC=as.character(paste0("PC",seq_along(1:nrow(eval)))))
total_var=sum(eval.df$eval)
eval.df$pct <- eval.df$eval/total_var*100
## plot first 10 PCs
eval.df <- eval.df[1:10,]
barplot(eval.df$eval, names.arg=eval.df$PC, ylab="eigen value", cex.names=1.1, cex.axis=1.1,
        main="Variance explained", border="steelblue4", col="whitesmoke")
barplot(eval.df$pct, names.arg=eval.df$PC, ylim=c(0,50), ylab="percent", 
        main="Variance explained", border="steelblue4", col="whitesmoke")

## add pop labels
#evec.ids$POP<-apply(ev.ids, 1, function(x) if( is.na(x[8]) == TRUE ) { return("PD") } else { return(x[8]) } )
evec.ids <- merge(evec, all_pops, by="ID", all.x=TRUE)
table(evec.ids$POP)

## add PD sequencing round (PD/MGRB plot)
#seq_round <- pd_info[,c("sample_id", "seq_round")]
#colnames(seq_round) <- c("ID", "round")
#evec.ids <- merge(evec.ids, seq_round, by="ID", all.x=TRUE)
#evec.ids$round[is.na(evec.ids$round)] <- "garvan"
#table(evec.ids$round)

## unkown pops
evec.ids[is.na(evec.ids$POP),]
unique(evec.ids$POP)

#keep <- c("ID", "POP","PC1","PC2","PC3","PC4","PC5")
#evec.ids <- evec.ids[,keep]

##-------------
## reduced pops
#pop.keep <- c("PD_CASE", "MGRB", "CEU_CTRL", "CEU", "TSI", "CHB", "JPT", "CHS", "YRI", "LWK", "ASW")

pop.keep <- c("PD_CASE", "MGRB", "CEU_CTRL",
              "CEU", "TSI", "GBR", "IBS", 
              "CHB", "JPT", "CHS", "CDX", 
              "ASW", "LWK", "YRI")
#AMR: "PUR", "MXL", "CLM", "PEL"
#pop.keep <- c("AJ", pop.keep)
              
evec.ids <- evec.ids[evec.ids$POP %in% pop.keep,]
table(factor(evec.ids$POP))

evec.ids$POP <- factor(evec.ids$POP, levels=c("ASW", "CDX", "CEU", "CEU_CTRL", "CHB", "CHS", "GBR", "IBS", "JPT", 
                                              "LWK", "MGRB", "PD_CASE", "TSI", "YRI"))

##------------------------------------------
## Plot PCA
##------------------------------------------
#ids <- factor(evec.ids$round) ## for pd/mgrb labeled by sequencing round
ids <- factor(evec.ids$POP)

## get distinct colors
#qual_col_pals = brewer.pal.info[brewer.pal.info$category == 'qual',]
#col_vector = unlist(mapply(brewer.pal, qual_col_pals$maxcolors, rownames(qual_col_pals)))
#pie(rep(1,length(levels(factor(ids)))), col=sample(col_vector, length(levels(factor(ids)))))
#sample(col_vector, length(levels(factor(ids))))

#col_vector<-rainbow(length(levels(ids)))
levels(factor(ids))
length(levels(factor(ids)))

## pd/hapmap/mgrb
col_vector <- c("paleturquoise", "slategray", "dodgerblue")
## pd/hapmap/mgrb/1kg EU
col_vector <- c("cyan", "paleturquoise", "slategray", "dodgerblue")
## pd/mgrb/AJ
col_vector <- c("gold", "dodgerblue", "blue3")
## pd/mgrb
col_vector <- c("slategray", "dodgerblue")

## pd/mgrb sequencing round
#col_vector=c("orangered", "turquoise", "blue1", "purple3")
#col_vector=c("#d1495b", "#E69F00", "#0072B2", "mediumpurple4")
col_vector=c("#d1495b", "#E69F00", "turquoise", "mediumpurple4")

##-------------
## pdseq + mgrb + 1kg
col_vector=c("purple", "orangered", "paleturquoise", "cyan", "sienna", "orange", "steelblue", 
             "blue3", "firebrick", "darkviolet", "slategray", "dodgerblue", "turquoise", "mediumpurple")
col_vector=c("whitesmoke", "whitesmoke", "paleturquoise", "cyan", "whitesmoke", "whitesmoke", "whitesmoke", 
             "whitesmoke", "whitesmoke", "whitesmoke", "slategray", "dodgerblue", "turquoise", "whitesmoke")

#col_vector=c("purple", "orangered", "paleturquoise", "cyan", "sienna", "orange", "dodgerblue", 
#             "navy", "firebrick", "darkviolet", "blue3", "springgreen", "turquoise", "mediumpurple")
#col_vector=c("whitesmoke", "whitesmoke", "paleturquoise", "cyan", "whitesmoke", "whitesmoke", "whitesmoke", 
#             "whitesmoke", "whitesmoke", "whitesmoke", "blue3", "springgreen", "turquoise", "whitesmoke")

##-------------
## pdseq + mgrb + 1kg + AJ
col_vector=c("gold", "purple", "orangered", "paleturquoise", "cyan", "sienna", "orange", "dodgerblue", 
             "navy", "firebrick", "darkviolet", "blue3", "springgreen", "turquoise", "mediumpurple")

col_vector=c("gold", "whitesmoke", "whitesmoke", "paleturquoise", "cyan", "whitesmoke", "whitesmoke", "whitesmoke", 
             "whitesmoke", "whitesmoke", "whitesmoke", "blue3", "springgreen", "turquoise", "whitesmoke")

##-------------
## check color pairing
paste(levels(factor(ids)), col_vector)

##-------------
## plot mean for MGRB/PDseq only
gp<-ggplot(evec.ids, aes(x=PC1, y=PC2)) + 
    xlab(paste("PC1: ", round(eval.df[eval.df$PC=="PC1","pct"],2), "% of variance")) +
    ylab(paste("PC2: ", round(eval.df[eval.df$PC=="PC2","pct"],2), "% of variance"))

gp<-ggplot(evec.ids, aes(x=PC2, y=PC3)) + 
    xlab(paste("PC2: ", round(eval.df[eval.df$PC=="PC2","pct"],2), "% of variance")) +
    ylab(paste("PC3: ", round(eval.df[eval.df$PC=="PC3","pct"],2), "% of variance"))
    
gp + 
    geom_point(aes(fill=POP), pch=21, colour="azure4", size=3, alpha=0.6) +
    #geom_point(aes(fill=round), pch=21, colour="azure4", size=3, alpha=0.6) +
    scale_fill_manual(values=col_vector) +
    #coord_cartesian(xlim=c(-0.04, 0.025), ylim=c(-0.06, 0.04)) +
    #geom_vline(xintercept=mean(evec$PC1), linetype="dashed") + 
    #geom_hline(yintercept=mean(evec$PC2), linetype="dashed") +
    theme(panel.grid.major=element_blank(), 
          panel.grid.minor=element_line(color="gray"),
          panel.background=element_blank(), axis.line=element_line(colour="white"),
          legend.title=element_blank(),
          legend.text=element_text(size=14),
          axis.text=element_text(size=14),
          axis.title.x=element_text(size=14,face="bold"), 
          axis.title.y=element_text(size=14, face="bold"), 
          panel.border=element_rect(colour="black", fill=NA, size=1))

palette(col_vector)
plot(evec.ids$PC1, evec.ids$PC2, col=ids, pch=19, xlab="PC1", ylab="PC2", main="")
legend("bottomright", legend=levels(factor(ids)), pch=19, pt.lwd=2, lty=NULL, cex=0.4, col=seq_along(levels(factor(ids))))

plot(evec.ids$PC2, evec.ids$PC3, col=ids, pch=19, xlab="PC2", ylab="PC3", main="")
legend("bottomright", legend=levels(factor(ids)), pch=19, pt.lwd=2, lty=NULL, cex=0.4, col=seq_along(levels(factor(ids))))

tab<-evec.ids[evec.ids$POP=="PD_CASE",]
tab[tab$PC1>0.025,]

evec.ids[evec.ids$POP=="PD_CASE" & evec.ids$PC1>0.009,]

##------------------------
## outlier samples (>6 SD from mean) for PC1 and PC2 (based on PD/HapMap + MGRB only)
## pd cases + MGRB phase2 only
outliers <- apply(evec[,3:7], 2, function(x) which( abs(x - mean(x)) > (6 * sd(x))) )
#outliers <- apply(evec[,3:7], 2, function(x) which( abs(x - median(x)) > (3 * sd(x)) ))

evec[outliers[[1]],"ID"] #PC1
evec[outliers[[2]],"ID"] #PC2

