library(tidyverse)
library(dplyr)

inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/VIDAL_COLLABORATION/variants_for_functional_validation/control/'

## constrained coding regions: https://s3.us-east-2.amazonaws.com/ccrs/ccr.html
ccrs_bed <- read.table("~/Downloads/ccrs.autosomes.90orhigher.v2.20180420.bed")

#dat <- read.table(paste0(inPath, "gnomad_common_controls.txt"), header=TRUE, sep='\t', stringsAsFactors = F, strip.white = T)
dat <- read.table(paste0(inPath, "clinvar_pathogenic_controls.txt"), header=TRUE, sep='\t', stringsAsFactors = F, strip.white = T, na.strings=c("","NA"))

var_cols=c("CHROM", "POS",  "REF", "ALT")
dat$VAR <- apply(dat[var_cols], 1, function(x) paste(x, collapse = ":"))
dat$VAR <- gsub(" ", "", dat$VAR)

## extract all genes with excess variants
vars_per_gene <- data.frame(table(dat$GENE))
genes_trim <- as.character(vars_per_gene[vars_per_gene$Freq>=50,"Var1"])
genes_keep <- as.character(vars_per_gene[vars_per_gene$Freq<50,"Var1"]) ##genes with less than 10 vars

## apply  more stringent filters to genes with excess variants
## first select missense only
dat_trim <- dat[dat$GENE %in% genes_trim,]
dat_trim <- dat_trim[dat_trim$SNPEFF_ANN=="missense_variant",]

dat_keep <- dat[dat$GENE %in% genes_keep,]

table(dat_trim$GENE)

filt_genes <- names(which(table(dat_trim$GENE)>50))

tab <- dat_trim[dat_trim$GENE %in% filt_genes,]
tab <- tab[tab$CLNSIG=="Pathogenic",] ## strictly pathogenic only

table(tab$GENE)

dat_trim <- dat_trim[!dat_trim$GENE %in% filt_genes,] ## exclude 3rd subset from 2nd

dat_trimmed <- rbind(dat_keep, dat_trim, tab)

length(table(dat$GENE))
length(table(dat_trimmed$GENE))
table(dat_trimmed$GENE)

dat_trimmed <- dat_trimmed[dat_trimmed$SNPEFF_ANN=="missense_variant",]
write.table(dat_trimmed, file=paste0(inPath, "clinvar_pathogenic_controls_trimmed.txt"), quote=F, row.names=F, sep='\t')
