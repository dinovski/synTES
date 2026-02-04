library(ggplot2)
library(ggrepel)
library(dplyr)

## import unadjusted and FDR corrected p-values (ie. to handle nonuniform FDR adjusted pvals)
## plot p-values and display bonferroni and FDR thresholds (use max unadjusted p value for which adjusted p-value is below the FDR threshold)
# padj_type = fe.bh, qadj

mPlot_variants <- function(tophits_file, padj_type, padj_threshold) {
    
    tophits <- read.table(tophits_file, header=TRUE, check.names=FALSE, stringsAsFactors=FALSE)
    hist(tophits[,c("pval")], main="", col="steelblue", xlab="pval")
    
    dat <- subset(tophits, select=c("CHROM","POS", "pval", padj_type,"GENE"))
    names(dat) <- c('CHR','BP','P', 'PADJ', 'GENE')
    dat <- dat[!dat$CHR %in% c("X", "Y", "M", "MT"),]
    
    ## extract the largest base pair position; cumulative sum of chrom/pos
    nCHR <- length(unique(dat$CHR))
    dat$BPcum <- NA
    s <- 0
    nbp <- c()
    for (i in 1:nCHR){
        nbp[i] <- max(dat[dat$CHR == i,]$BP)
        dat[dat$CHR == i,"BPcum"] <- dat[dat$CHR == i,"BP"] + s
        s <- s + nbp[i]
    }

    ## center chromosomes: difference between the maximum and minimum cumulative base pair position for each chromosome divided by 2
    axis.set <- dat %>% 
        group_by(CHR) %>% 
        dplyr::summarise(center = (max(BPcum) + min(BPcum)) / 2)

    ylim.1 <- abs(floor(log10(min(dat$PADJ))))
    ylim.2 <- abs(floor(log10(min(dat$P)))) + 0.5

    #scale point by pval: size=-log10(P)
    sig = padj_threshold
    bonf_threshold = 0.05/nrow(dat)
        
    ## plot adjusted p-values with single threshold (ie. FDR adjusted + FDR cutoff)
    bonf_proxy = max(dat[dat$P<bonf_threshold,"PADJ"]) ## set bonf threshold at max padj < threshold
    
    dat$chrom_color = as.factor(ifelse(as.numeric(dat$CHR) %% 2 == 0, "even", "odd"))
    
    mp1 <- ggplot(dat, aes(x = BPcum, y=-log10(PADJ), color=chrom_color, size=0.8)) +
        geom_point(alpha=0.7, size=4) +
        geom_text_repel(data=dat[dat$PADJ<sig,], aes(label=GENE), size=4, hjust=0.5, vjust="top") +
        geom_hline(yintercept = -log10(sig), color="grey40", linetype="dashed") +
        geom_hline(yintercept = -log10(bonf_proxy), color="grey40", linetype="dashed") +
        scale_x_continuous(label = axis.set$CHR, breaks = axis.set$center) +
        scale_y_continuous(expand = c(0,0), limits = c(0, ylim.1)) +
        scale_color_manual(values = rep(c("darkblue", "royalblue"), nCHR)) +
        scale_size_continuous(range = c(0.5,3)) +
        labs(x = "chromosome", y = paste0("-log10(", padj_type, ")")) + 
        theme_minimal() +
        theme(legend.position = "none",
            panel.background = element_rect(colour = "grey40", size=1),
            panel.grid.major.x = element_blank(),
            panel.grid.minor.x = element_blank(),
            axis.title.y=element_text(size=16, colour="black"),
            axis.title.x=element_text(size=16, colour="black"),
            axis.text.y=element_text(size=14, colour="black"),
            axis.text.x=element_text(size=14, colour="black", vjust = 0.5, angle=45))
    
    ## jitter plot (simpler improvement)
    dat$CHR <- factor(dat$CHR, levels=c("1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11",
                                        "12", "13", "14", "15", "16", "17", "18", "19", "20", "21", "22"))
    
    ## plot unadjusted p-values with dual threshold
    fdr_proxy = max(dat[dat$PADJ<sig,"P"]) ## set FDR threshold at max pval < threshold
    
    mp2 <- ggplot(dat, aes(x=CHR, y=-log10(P), color=chrom_color, size=0.8)) + 
        geom_jitter(width=0.4, alpha=0.9) +
        scale_color_manual(values = rep(c("darkblue", "royalblue"), length(unique(dat$CHR)))) +
        geom_hline(yintercept = -log10(sig), color="grey40", linetype="dashed") +
        geom_hline(yintercept = -log10(bonf_proxy), color="grey40", linetype="dashed") +
        geom_text_repel(data=dat[dat$PADJ<sig,], aes(label=GENE), size=4, hjust=0.7, vjust="top") +
        labs(x="chromosome", y = paste0("-log10(p)")) +
        theme_minimal() +
        theme(legend.position = "none",
              panel.background = element_rect(colour = "grey40", size=1),
              panel.grid.major.x = element_blank(),
              panel.grid.minor.x = element_blank(),
              axis.title.x=element_text(size=14, colour="black", margin=margin(t=10)), 
              axis.title.y=element_text(size=14, colour="black", margin=margin(r=10)),
              axis.text.y=element_text(size=14, colour="black"),
              axis.text.x=element_text(size=14, colour="black", angle=0, vjust=0.5))
    
    mp3 <- ggplot(dat, aes(x=CHR, y=-log10(PADJ), color=chrom_color, size=0.8)) + 
        geom_jitter(width=0.4, alpha=0.8) +
        scale_color_manual(values = rep(c("darkblue", "royalblue"), length(unique(dat$CHR)))) +
        geom_hline(yintercept = -log10(sig), color="grey40", linetype="dashed") +
        geom_hline(yintercept = -log10(bonf_proxy), color="grey40", linetype="dashed") +
        geom_text_repel(data=dat[dat$PADJ<sig,], aes(label=GENE), size=4, hjust=0.8, vjust="top") +
        labs(x="chromosome", y = paste0("-log10(", padj_type, ")")) +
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
    mp4 <- ggplot(dat, aes(x=CHR, y=-log10(PADJ), color=chrom_color, size=0.8)) + 
        geom_jitter(width=0.4, alpha=0.9) +
        scale_color_manual(values = rep(c("darkblue", "royalblue"), length(unique(dat$CHR)))) +
        geom_hline(yintercept = -log10(sig), color="grey40", linetype="dashed") +
        #geom_hline(yintercept = -log10(bonf_proxy), color="grey40", linetype="dashed") +
        labs(x="chromosome", y = paste0("-log10(", padj_type, ")")) +
        theme_minimal() +
        theme(legend.position = "none",
              panel.background = element_rect(colour = "grey40", size=1),
              panel.grid.major.x = element_blank(),
              panel.grid.minor.x = element_blank(),
              axis.title.x=element_text(size=14, colour="black", margin=margin(t=10)), 
              axis.title.y=element_text(size=14, colour="black", margin=margin(r=10)),
              axis.text.y=element_text(size=14, colour="black"),
              axis.text.x=element_text(size=14, colour="black", angle=0, vjust=0.5))

    return(list(mp2, mp3, mp4))
    
}

