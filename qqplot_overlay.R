## custom qqplot with 2 overlaid dsitributions
library(ggplot2)

## fisher
## jointcalling
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/shared_variants/fisher/'
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/all_maf_1/fisher/'

## summary data ie allele counts
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/association/all_reads/'
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/association/downsampling_3/'

#dist1 <- read.table(paste0(inPath, "top_vars.garvan.no_fe.txt"), header=TRUE)
dist1 <- read.table(paste0(inPath, "top_vars.fe.garvan.txt"), header=TRUE)
dist2 <- read.table(paste0(inPath, "top_vars.fe.garvan.no_clinvar.txt"), header=TRUE)
d1.pvals <- dist1$pval  
d2.pvals <- dist2$pval
e1.pvals=ppoints(length(d1.pvals))
e2.pvals=ppoints(length(d2.pvals))

## pval permutation
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_MARCH_2020/joint_calling/association/MGRB/fdr_adjust/fisher/'
#dist1 <- read.table(paste0(inPath, "top_vars.garvan.no_fe.sim10000.txt"), header=TRUE)
#dist2 <- read.table(paste0(inPath, "top_vars.garvan.no_clinvar.sim10000.txt"), header=TRUE)
#d1.pvals <- dist1$fe.p  
#d2.pvals <- dist2$fe.p
#e1.pvals <- dist1$sim_p
#e2.pvals <- dist2$sim_p

##------------
hist(d1.pvals)
hist(e1.pvals)
hist(d2.pvals)
hist(e2.pvals)

hist(d1.pvals, col="steelblue", xlab="pval", main="")

lambda1 <- round(QQperm::estlambda2(d1.pvals, e1.pvals, plot=FALSE)$estimate, 2)
lambda2 <- round(QQperm::estlambda2(d2.pvals, e2.pvals, plot=FALSE)$estimate, 2)

lambda1 #clinvar
lambda2 #no clinvar

ggplot() + xlab("-log10(expected p values)") + ylab("-log10(observed p values)") +
    scale_y_continuous(breaks=c(0, 1, 2, 3, 4, 5)) +
    #coord_equal(xlim=c(0,4), ylim=c(0,5)) +
    geom_point(aes(x = -log10(e1.pvals), y = -log10(d1.pvals)), size=4, colour="lightsteelblue") +
    geom_point(aes(x = -log10(e2.pvals), y = -log10(d2.pvals)), size=4, colour="midnightblue") +
    geom_abline(slope = 1, intercept = 0, size=1) +
    annotate(geom="text", x=2.2, y=5.2, label=bquote(~lambda==.(lambda1)), color="lightsteelblue4", size=5) +
    annotate(geom="text", x=2.9, y=3.9, label=bquote(~lambda==.(lambda2)), color="midnightblue", size=5) +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text.x=element_text(color="black", size=14, angle=0),
          axis.text.y=element_text(color="black", size=14, angle=0),
          axis.title.x=element_text(size=14, color="black"), 
          axis.title.y=element_text(size=14, color="black", margin=margin(r=10)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))
