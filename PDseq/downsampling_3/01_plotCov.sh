#!/bin/bash

## plot total downsampled lib size versus avg coverage over target region
R=/data2/dina/resources/R/R-3.6.2/bin/R

DIR=/data2/dina/ADPD/PDSEQ/analysis/scripts/downsampling_3/

${R} --no-save
library(ggplot2)

## average depth after downsampling
dp<-read.table('/data2/dina/ADPD/PDSEQ/results/downsampling_3/QC/avg_depth.txt')
colnames(dp)<-c("sample","coverage")

## total reads after downsampling
tot<-read.table('/data2/dina/ADPD/PDSEQ/results/downsampling_3/QC/downsampled_all.txt')
colnames(tot)<-c("sample","tot_reads","round")
tot$round<-NULL
tot$sample <- gsub("\\.bam", "", tot$sample)

tab<-merge(dp, tot, by="sample")

gp<-ggplot(tab, aes(x=tab$tot_reads, y=tab$coverage)) + geom_point() +
      xlab("total reads") + ylab("mean coverage") +
      ggtitle("Mean coverage (target region) v. total downsampled reads") +
      geom_point(shape = 21, colour = "black", fill = "slategray", size=3) +
      geom_vline(xintercept=median(tab$tot_reads), colour="firebrick", linetype="dashed") +
      #geom_vline(xintercept=2e6, colour="slategray", linetype="dashed") +
      theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="black"),
          axis.text=element_text(size=14),
          axis.title.x=element_text(size=14),
          axis.title.y=element_text(size=14), panel.border=element_rect(colour="black", fill=NA, size=1))

ggsave("lib_v_coverage_downsample_1million.pdf", plot=last_plot(), device="pdf", width=5, height=7, units=c("in"))
q()
