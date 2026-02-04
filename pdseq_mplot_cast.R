library(ggplot2)
library(ggrepel)
library(dplyr)

## import corrected p-values (ie. to handle nonuniform FDR adjusted pvals)
## p_type = fdr or adjusted fdr

mPlot_cast <- function(tophits_file, padj_type, padj_threshold) {
    
    tophits <- read.table(tophits_file, header=TRUE, check.names=FALSE, stringsAsFactors=FALSE)
    hist(tophits$pval, main="", col="steelblue", xlab="pval")
    
    ## split chr/pos to separate columns
    tab.pos <- data.frame(do.call('rbind', strsplit(as.character(tophits$var),':',fixed=TRUE)))[,1:2]
    dat <- cbind(tab.pos, tophits[,c("gene", "pval", p_type)])
    colnames(dat) <- c('CHR','BP','GENE','P', 'PADJ')
    dat <- dat[!dat$CHR %in% c("X", "Y", "M", "MT"),]
    
    dat[,c("CHR", "BP", "P", "PADJ")] <- lapply(dat[,c("CHR", "BP", "P", "PADJ")], function(x) as.numeric(as.character(x)))
    
    #scale point by pval: size=-log10(P)
    sig = padj_threshold
    bonf_threshold = 0.05/nrow(dat)
    
    ## plot adjusted p-values with dual threshold (Bonferroni + FDR cutoffs)
    bonf_proxy = max(dat[dat$P<bonf_threshold,"PADJ"]) ## set bonf threshold at max padj < threshold
    
    dat$chrom_color = as.factor(ifelse(as.numeric(dat$CHR) %% 2 == 0, "even", "odd"))
    
    dat$CHR <- factor(dat$CHR, levels=c("1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11",
                                        "12", "13", "14", "15", "16", "17", "18", "19", "20", "21", "22"))
    
    ## adjust y axis
    ylim.1 <- abs(max(-log10(dat$PADJ))) + 0.3
    
    mp1 <- ggplot(dat, aes(x=CHR, y=-log10(PADJ), color=chrom_color, size=0.8)) + 
        geom_jitter(width=0.4, alpha=0.9) +
        scale_color_manual(values = rep(c("darkblue", "royalblue"), length(unique(dat$CHR)))) +
        geom_hline(yintercept = -log10(sig), color="grey40", linetype="dashed") +
        geom_hline(yintercept = -log10(bonf_proxy), color="grey40", linetype="dashed") +
        scale_y_continuous(expand = c(0,0), limits = c(0, ylim.1)) +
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
    mp2 <- ggplot(dat, aes(x=CHR, y=-log10(PADJ), color=chrom_color, size=0.8)) + 
        geom_jitter(width=0.4, alpha=0.9) +
        scale_color_manual(values = rep(c("darkblue", "royalblue"), length(unique(dat$CHR)))) +
        geom_hline(yintercept = -log10(sig), color="grey40", linetype="dashed") +
        geom_hline(yintercept = -log10(bonf_proxy), color="grey40", linetype="dashed") +
        scale_y_continuous(expand = c(0,0), limits = c(0, ylim.1)) +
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

    return(list(mp1, mp2))
    
}

