#!/bin/bash

## plot total downsampled lib size versus avg coverage over target region

DIR=/data2/dina/ADPD/PDSEQ/results/downsampling_2/QC/

R --no-save --no-restore
require(ggplot2)

dp<-read.table('/data2/dina/ADPD/PDSEQ/results/downsampling_2/QC/avg_depth.txt')
colnames(dp)<-c("sample","coverage")
tot<-read.table('/data2/dina/ADPD/PDSEQ/results/downsampling_2/QC/downsampled_all.txt')

colnames(tot)<-c("sample","tot_reads","round")
tot$round<-NULL
tot$sample<-gsub("\\.bam", "", tot$sample)

tab<-merge(dp, tot, by="sample")

gp<-ggplot(tab, aes(x=tab$tot_reads, y=tab$coverage)) + geom_point() +
      xlab("total reads") + ylab("mean coverage") +
      ggtitle("Mean coverage (target region) v. total reads after downsampling") +
      geom_point(shape = 21, colour = "black", fill = "slategray", size=3) +
      geom_vline(xintercept=median(tab$tot_reads), colour="firebrick", linetype="dashed") +
      #geom_vline(xintercept=2e6, colour="slategray", linetype="dashed") +
      theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
          panel.background=element_blank(), axis.line=element_line(colour="black"),
          axis.text=element_text(size=14),
          axis.title.x=element_text(size=14),
          axis.title.y=element_text(size=14), panel.border=element_rect(colour="black", fill=NA, size=1))

ggsave("lib_v_coverage_downsample_2million.pdf", plot=last_plot(), device="pdf", width=5, height=7, units=c("in"))
q()
