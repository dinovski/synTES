library(qqman)

# NOTE: some PD gene names dont correspond with gene bed

mPlot_genes <- function(tophits_file, p_threshold) {

	f.tab <- read.table(tophits_file, header=TRUE)
	f.tab <- f.tab[,c("fe.bonf", "GENE")]
	colnames(f.tab) <- c("P", "SNP")
    
	## add gene coordinates            
	geneBed <-  read.table("~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/annotation_files/gencode.v19.gene.bed")
	geneBed <- geneBed[,-(5:6)]
	colnames(geneBed) <- c("CHR", "start", "BP", "SNP")
	geneBed$CHR <- gsub("chr", "", geneBed$CHR)
	geneBed <- geneBed[,c("CHR", "BP", "SNP")]
	geneBed <- geneBed[!geneBed$CHR %in% c("X", "Y", "M"),]

	tab <- merge(geneBed, f.tab, by="SNP", all.y=TRUE)
	tab <- subset(tab, select=c("CHR","BP","P","SNP"))
	tab$CHR <- as.numeric(tab$CHR)
	tab <- na.omit(tab)

	my.cols<-c("darkblue", "dodgerblue")
	manhattan(tab, cex.axis = .9, suggestiveline=-log10(0.05), annotatePval=0.05,
          genomewideline=FALSE, col=my.cols, main="bonferroni")
}