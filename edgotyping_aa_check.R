library(DescTools)

orf <- read.csv('~/Downloads/fwdcontrolsforedgotyping/orf_mapping_detail.csv', stringsAsFactors=FALSE)
pd <- read.csv('~/Downloads/fwdcontrolsforedgotyping/all_variant_mapped.csv', stringsAsFactors=FALSE)

orf <- orf[,c("CHROM", "POS", "REF", "AACHG", "ALT", "obs_AA_REF", "mut_AA")]
orf$aa_seq<-NULL
orf$cds <-NULL
colnames(orf) <- c("CHROM", "POS", "REF", "AACHG", "ALT", "ORF_REF", "ORF_MUT")
    
pd$PD_REF <- StrLeft(pd$AACHG, 3)
pd$PD_MUT <- StrRight(pd$AACHG, 3)
pd <- pd[,c("CHROM", "POS", "REF", "ALT", "AACHG", "PD_REF", "PD_MUT")]

dat <- merge(orf, pd, by=c("CHROM", "POS", "REF", "ALT", "AACHG"), all.x=TRUE)   

dat[dat$ORF_REF != dat$PD_REF,]

write.table(dat, file='~/Downloads/fwdcontrolsforedgotyping/aa_check.txt', quote=F, row.names=F, sep='\t')  
             