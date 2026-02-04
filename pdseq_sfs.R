## site frequency spectrum in cases and controls: all quality filtered variants
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_MARCH_2020/joint_calling/tables_and_variants/'

number_ticks <- function(n) {function(limits) pretty(limits, n)}

## all quality filtered autosomal SNVs MAF <= 0.10 in cases and mgrb per sample

##-----------
## PD cases
cases_all <- read.table(paste0(inPath, "cases.all.samp_ids.txt"),
                        header=TRUE, stringsAsFactors = FALSE, sep='\t')
cases.af <- cases_all[,c("CHROM", "POS", "AC", "AN")]
cases.af <- unique(cases.af)
cases.af$AF <- cases.af$AC/cases.af$AN

cases.sfs <- data.frame(table(cases.af$AF))

##-----------
## MGRB controls
mgrb_all <- read.table(paste0(inPath, "mgrb.all.samp_ids.txt"),
                       header=TRUE, stringsAsFactors = FALSE)

mgrb.af <- mgrb_all[,c("CHROM", "POS", "AC", "AN")]
mgrb.af <- unique(mgrb.af)
mgrb.af$AF <- mgrb.af$AC/mgrb.af$AN

mgrb.sfs <- data.frame(table(mgrb.af$AF))

## MAF v. % of variants

## cases
tab <- cases.af

maf.df<-c(nrow(tab[tab$AF < 0.1,])/nrow(tab),
          nrow(tab[tab$AF < 0.05,])/nrow(tab),
          nrow(tab[tab$AF < 0.02,])/nrow(tab),
          nrow(tab[tab$AF < 0.01,])/nrow(tab),
          nrow(tab[tab$AF < 0.005,])/nrow(tab),
          nrow(tab[tab$AF < 0.002,])/nrow(tab),
          nrow(tab[tab$AF < 0.001,])/nrow(tab),
          nrow(tab[tab$AF < 0.0005,])/nrow(tab))

cases.df <- data.frame(pct=maf.df)
cases.df$maf <- c(0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001, 0.0005)
cases.df$group <- rep("cases", nrow(cases.df))

## controls
tab <- mgrb.af

maf.df<-c(nrow(tab[tab$AF < 0.1,])/nrow(tab),
          nrow(tab[tab$AF < 0.05,])/nrow(tab),
          nrow(tab[tab$AF < 0.02,])/nrow(tab),
          nrow(tab[tab$AF < 0.01,])/nrow(tab),
          nrow(tab[tab$AF < 0.005,])/nrow(tab),
          nrow(tab[tab$AF < 0.002,])/nrow(tab),
          nrow(tab[tab$AF < 0.001,])/nrow(tab),
          nrow(tab[tab$AF < 0.0005,])/nrow(tab))

mgrb.df <- data.frame(pct=maf.df)
mgrb.df$maf <- c(0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001, 0.0005)
mgrb.df$group <- rep("mgrb", nrow(mgrb.df))

## overlay
dat <- rbind(cases.df, mgrb.df)

ggplot(dat, aes(x=maf, y=pct, fill=group, color=group)) + geom_point(size=2) +
    xlab("MAF") + ylab("% of variants") +
    scale_color_npg() + scale_fill_npg() +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12), 
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=14, margin=margin(t=15)), 
          axis.title.y=element_text(size=14, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))

## SFS
cases.tmp <- cases.af$AF
cases.tmp <- data.frame(AF=cases.tmp)
cases.tmp$group <- "cases"

mgrb.tmp <- mgrb.af$AF
mgrb.tmp <- data.frame(AF=mgrb.tmp)
mgrb.tmp$group <- "mgrb"

dat <- rbind(cases.tmp, mgrb.tmp)

## histogram + density
#dat[dat$group=="mgrb",]

ggplot(dat, aes(x=AF, color=group, fill=group)) +
    scale_color_npg() + scale_fill_npg() +
    xlab("MAF") +
    geom_histogram(aes(y=..density..), alpha=0.1,  breaks=seq(0, 0.1, 0.01), position="identity") +
    #geom_density(alpha=.2) + xlab("total variants") +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=12), 
          axis.text.x=element_text(face="bold", size=10, angle=0),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.title.x=element_text(size=11, margin=margin(t=15)), 
          axis.title.y=element_text(size=11, margin=margin(r=15)), 
          panel.border=element_rect(colour="black", fill=NA, size=1))



    