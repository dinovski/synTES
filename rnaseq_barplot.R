library(ggsci)
library(ggplot2)

df <- read.csv('~/Downloads/Barres_FPKM_brain.csv', header=T)
dat <- df[grep("PTPR", df$gene),]
dat <- dat[dat$gene!="PTPRZ1",]

dat$sum <- apply(dat[,-1], 1, function(x) { sum(x) })
dat <- dat[order(dat$sum, decreasing=FALSE), c("gene", "fetal_astro", "mature_astro", "neurons", "oligodendroctyes", "microglia", "endothelial", "cortex", "sum")]
dat$gene <- factor(dat$gene, levels = dat$gene)
## scale sum FPKM
dat$sum_scale <- (dat$sum-min(dat$sum))/(max(dat$sum)-min(dat$sum))  ## scale FPKM to match relative proportion bound between 0 and 1

dat.m <- reshape2::melt(dat, id.vars="gene")

## position="stack"
## position="fill" shows relative proportions at each x by stacking and then standardising each bar to have the same height
ggplot() +
    geom_bar(dat=dat.m[!dat.m$variable %in% c("sum", "sum_scale"),], stat="identity", position = "fill", alpha=1, width=0.9, aes(x=gene, y=value, fill=variable)) +
    #geom_bar(dat=dat.m[dat.m$variable=="sum",], stat="identity", position = "stack", alpha=0.2, width=0.9, aes(x=gene, y=value)) + 
    geom_point(data=dat, aes(x=gene, y=sum_scale), shape=18, size=3, color="darkorange3") + scale_shape_identity() +
    scale_y_continuous("relative proportions", sec.axis = sec_axis(~. *max(dat$sum), name = "FPKM")) +
    coord_flip() +
    #scale_fill_npg() +
    #scale_fill_aaas() +
    scale_fill_brewer(palette="PuBuGn") +
    #scale_fill_brewer(palette="GnBu") +
    theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"), 
          axis.text=element_text(size=10),
          legend.title=element_blank(),
          axis.text.y=element_text(face="bold", size=10, angle=0),
          axis.text.x=element_text(face="bold", size=10, angle=270),
          axis.text.x.top=element_text(color="darkorange3"),
          axis.title.x=element_text(size=12),
          axis.title.x.top=element_text(size=12, color="darkorange3"),
          axis.title.y=element_blank(), 
          panel.border=element_rect(colour="black", fill=NA, size=1))


