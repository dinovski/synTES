library(ggplot2)
library(ggrepel)
library(dplyr)

## p_type = fdr or adjusted fdr
# NOTE: some PD gene names dont correspond with gene bed
geneBedFile="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/annotation_files/gencode.v19.gene.bed"
#geneBedFile="~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/annotation_files/adpd_genelist.bed"

mPlot_genes <- function(tophits_file, p_type, padj_threshold) {
    
    tophits <- read.table(tophits_file, header=TRUE, check.names=FALSE, stringsAsFactors=FALSE)
    hist(tophits$pval, main="", col="steelblue", xlab="pval")
    
    #tophits <- subset(tophits, select=c("gene", "fe.p", p_type))
    tophits <- subset(tophits, select=c("gene", "pval", p_type))
    names(tophits) <- c('GENE', 'P', 'PADJ')
    
    ## add gene coordinates (adpd bed includes different aliases (eg. ARHGEF28 instead of RGNEF))
    #geneBed[grep("ZBTB25", geneBed$GENE),] ## multiple aliases confirmed in ADPD bed file
    tophits$GENE[tophits$GENE=="OGG1/CAMK1"]<-"OGG1"
    tophits$GENE[tophits$GENE=="ZBTB25/AKAP5"]<-"AKAP5"
    tophits$GENE[tophits$GENE=="SH3BP5/SH3BP5-AS1"]<-"SH3BP5"
    tophits$GENE[tophits$GENE=="BCL6/LOC100131635"]<-"BCL6"
    tophits$GENE[tophits$GENE=="PTPRG/PTPRG-AS1"]<-"PTPRG"
    tophits$GENE[tophits$GENE=="MEA1/PPP2R5D"]<-"PPP2R5D"
    tophits$GENE[tophits$GENE=="TGIF2/TGIF2-C20orf24"]<-"TGIF2"
    tophits$GENE[tophits$GENE=="TXNDC5/BLOC1S5-TXNDC5"]<-"TXNDC5"
    tophits$GENE[tophits$GENE=="MAP2K1/SNAPC5"]<-"MAP2K1"
    
    geneBed <-  read.table(geneBedFile)
    geneBed <- geneBed[,-(5:6)]
    colnames(geneBed) <- c("CHR", "START", "END", "GENE")
    geneBed$CHR <- gsub("chr", "", geneBed$CHR)
    geneBed <- geneBed[,c("CHR", "END", "GENE")]
    geneBed <- geneBed[!geneBed$CHR %in% c("X", "Y", "M"),]
    
    tab <- merge(geneBed, tophits, by="GENE", all.y=TRUE, sort=FALSE)
    tab <- subset(tab, select=c("CHR","END","P","PADJ", "GENE"))
    tab <- tab[order(tab$P, decreasing=F),]
    
    if (any(is.na(tab$CHR))) {
        cat("Skipped genes:\n")
        print(data.frame(tab[which(is.na(tab$CHR)),c("P", "GENE")]))
    } else {
        print("All genes are present in the BED file")
    }
    
    cat("Genes to be labeled:\n")
    print(tab[tab$PADJ<padj_threshold,])
    
    dat <- na.omit(tab)
    
    ## extract the largest base pair position; cumulative sum of chrom/pos
    nCHR <- length(unique(dat$CHR))
    dat$BPcum <- NA
    s <- 0.1
    nbp <- c()
    for (i in 1:nCHR){
        nbp[i] <- max(dat[dat$CHR == i,]$END)
        dat[dat$CHR == i,"BPcum"] <- dat[dat$CHR == i,"END"] + s
        s <- s + nbp[i]
    }
    
    ## center chromosomes: difference between the maximum and minimum cumulative base pair position for each chromosome dividedd by two 
    axis.set <- dat %>% group_by(CHR) %>% 
        dplyr::summarise(center = (max(BPcum) + min(BPcum)) / 2)
    
    ylim.1 <- abs(floor(log10(min(dat$PADJ)))) + 0.5
    ylim.2 <- abs(floor(log10(min(dat$P)))) + 0.5
    
    sig = padj_threshold
    #bonf_threshold = sig/nrow(dat)
    bonf_threshold = 0.05/nrow(dat)
   
    ## plot adjusted p-values with single threshold
    bonf_proxy = max(dat[dat$P<bonf_threshold,"PADJ"]) ## set bonf threshold at max padj < threshold
    
    dat$chrom_color = as.factor(ifelse(as.numeric(dat$CHR) %% 2 == 0, "even", "odd"))
    
    mp1 <- ggplot(dat, aes(x = BPcum, y = -log10(PADJ), color=chrom_color, size=0.8)) +
        geom_point(alpha=0.7, size=4) +
        scale_x_continuous(label=axis.set$CHR, breaks=axis.set$center) +
        scale_y_continuous(expand = c(0,0), limits = c(0, ylim.1)) +
        scale_color_manual(values = rep(c("darkblue", "royalblue"), nCHR)) +
        geom_text_repel(data=dat[dat$PADJ<sig,], aes(label=GENE), size=4, hjust=0.7, vjust="top") +
        #scale_size_continuous(range = c(0.5, 3)) +
        geom_hline(yintercept = -log10(bonf_proxy), color="grey40", linetype="dashed") +
        geom_hline(yintercept = -log10(sig), color="grey40", linetype="dashed") +
        labs(x="chromosome", y = paste0("-log10(", p_type, ")")) + 
        theme_minimal() +
        theme(legend.position = "none",
            panel.background = element_rect(colour = "grey40", size=1),
            panel.grid.major.x = element_blank(),
            panel.grid.minor.x = element_blank(),
            axis.title.x=element_text(size=14, colour="black", margin=margin(t=10)), 
          	axis.title.y=element_text(size=14, colour="black", margin=margin(r=10)),
            axis.text.y=element_text(size=14, colour="black"),
            axis.text.x=element_text(size=14, colour="black", angle=45, vjust=0.5))
    
    ## jitter plot (simpler improvement)
    dat$CHR <- factor(dat$CHR, levels=c("1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11",
                                        "12", "13", "14", "15", "16", "17", "18", "19", "20", "21", "22"))
    mp2 <- ggplot(dat, aes(x=CHR, y=-log10(PADJ), color=chrom_color)) + 
        geom_jitter(width=0.7, alpha=0.9, size=3.5) +
        scale_color_manual(values = rep(c("darkblue", "royalblue"), length(unique(dat$CHR)))) +
        geom_hline(yintercept = -log10(bonf_proxy), color="grey40", linetype="dashed") +
        geom_hline(yintercept = -log10(sig), color="grey40", linetype="dashed") +
        geom_text_repel(data=dat[dat$PADJ<sig,], aes(label=GENE), size=4, hjust=0.7, vjust="top") +
        labs(x="chromosome", y = paste0("-log10(", p_type, ")")) +
        theme_minimal() +
        theme(legend.position = "none",
              panel.background = element_rect(colour = "grey40", size=1),
              panel.grid.major.x = element_blank(),
              panel.grid.minor.x = element_blank(),
              axis.title.x=element_text(size=14, colour="black", margin=margin(t=10)), 
              axis.title.y=element_text(size=14, colour="black", margin=margin(r=10)),
              axis.text.y=element_text(size=14, colour="black"),
              axis.text.x=element_text(size=14, colour="black", angle=0, vjust=0.5))
    
    ## no gene labels
    mp3 <- ggplot(dat, aes(x=CHR, y=-log10(PADJ), color=as.factor(chrom_color))) + 
        geom_jitter(width=0.7, alpha=0.9, size=4) +
        scale_color_manual(values = rep(c("darkblue", "royalblue"), length(unique(dat$CHR)))) +
        geom_hline(yintercept = -log10(bonf_proxy), color="grey40", linetype="dashed") +
        geom_hline(yintercept = -log10(sig), color="grey40", linetype="dashed") +
        labs(x="chromosome", y = paste0("-log10(", p_type, ")")) +
        theme_minimal() +
        theme(legend.position = "none",
              panel.background = element_rect(colour = "grey40", size=1),
              panel.grid.major.x = element_blank(),
              panel.grid.minor.x = element_blank(),
              axis.title.x=element_text(size=14, colour="black", margin=margin(t=10)), 
              axis.title.y=element_text(size=14, colour="black", margin=margin(r=10)),
              axis.text.y=element_text(size=14, colour="black"),
              axis.text.x=element_text(size=14, colour="black", angle=0, vjust=0.5))

    ## plot unadjusted p-values with dual threshold
    fdr_proxy = max(dat[dat$PADJ<sig,"P"]) ## set FDR threshold at max pval < threshold
    
    mp4 <- ggplot(dat, aes(x = BPcum, y = -log10(P), color = as.factor(CHR), size = 0.8)) +
        geom_point(alpha = 0.7, size=4) +
        scale_x_continuous(labels = axis.set$CHR, breaks = axis.set$center) +
        scale_y_continuous(expand = c(0,0), limits = c(0, ylim.2)) +
        scale_color_manual(values = rep(c("darkblue", "royalblue"), nCHR)) +
        scale_size_continuous(range = c(0.5,3)) +
        geom_text_repel(data=dat[dat$PADJ<sig,], aes(label=GENE), size=4, hjust=0.7, vjust="top") +
        geom_hline(yintercept = -log10(bonf_threshold), color = "grey40", linetype = "dashed") +
        geom_hline(yintercept = -log10(fdr_proxy), color = "grey40", linetype = "dashed") +
        labs(x="chromosome", y = "-log10(p)") + 
        theme_minimal() +
        theme(legend.position = "none",
              panel.background = element_rect(colour = "grey40", size=1),
              panel.grid.major.x = element_blank(),
              panel.grid.minor.x = element_blank(),
              axis.ticks.x=element_line(size=2),
              axis.title.x=element_text(size=14, colour="black", margin=margin(t=10)), 
              axis.title.y=element_text(size=14, colour="black", margin=margin(r=10)),
              axis.text.y = element_text(size=14, colour="black"),
              axis.text.x = element_text(size=14, colour="black", angle = 45, vjust = 0.5))
    
    return(list(mp2, mp3))
    
}