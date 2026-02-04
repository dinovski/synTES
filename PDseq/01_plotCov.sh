#!/bin/bash

## plot total lib size versus avg coverage over target region

DIR=/data2/dina/ADPD/PDSEQ/results/all_reads/QC/

R --no-save
require(ggplot2)

dp<-read.table('/data2/dina/ADPD/PDSEQ/results/all_reads/QC/avg_depth.txt')
colnames(dp)<-c("sample","coverage")

tot<-read.table('/data2/dina/ADPD/PDSEQ/results/all_reads/QC/tot_reads_all.txt')
colnames(tot)<-c("sample","tot_reads","round")
tot$round<-NULL
tot$sample<-gsub("\\.bam", "", tot$sample)

tab<-merge(dp, tot, by="sample")

ggplot(data=tab, aes(x=tot_reads, y=coverage)) + geom_point() +
    xlab("total reads") + ylab("mean coverage") +
    #ggtitle("Mean coverage (target region) v. total downsampled reads") +
    geom_point(shape = 21, colour = "black", fill = "steelblue", size=3) +
    geom_vline(xintercept=median(tab$tot_reads), colour="firebrick", linetype="dashed") +
    #geom_vline(xintercept=2e6, colour="slategray", linetype="dashed") +
    theme(panel.grid.major=element_line(color="gray96", size=0.5), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="white"),
          axis.text=element_text(size=12),
          axis.text.x=element_text(face="bold", size=12, angle=0),
          axis.text.y=element_text(face="bold", size=12, angle=0),
          axis.title.x=element_text(size=12, margin=margin(t=15)),
          axis.title.y=element_text(size=12, margin=margin(r=15)),
          panel.border=element_rect(colour="black", fill=NA, size=1))

ggsave("lib_v_coverage_downsampled.pdf", plot=last_plot(), device="pdf", width=5, height=7, units=c("in"))
q()
