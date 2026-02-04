## output amino acid changes for missense variants

## all autosomal missense SNVs MAF<=1% & AC>0 | or all QVs in top genes
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_MARCH_2020/joint_calling/tables_and_variants/'

## envision protein predictions for top genes
## https://envision.gs.washington.edu/shiny/envision_new/
envision <- read.csv(paste0(inPath, 'interactome/envision_adpd.csv'), header=T)

## gencode coding gene ids/symbols
gene_ids <- read.table('~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/gene_info/gencode.v19.annotation.gene_ids.txt', stringsAsFactors=FALSE, header=FALSE)
colnames(gene_ids) <- c("EnsemblID", "symbol")
gene_ids$ID <- gsub("\\..*", "",  gene_ids$EnsemblID)

## output missense vars in sig genes only
skato_genes <- c("TEAD2","PKN2","PTPRS","ARHGEF1","PTPRR","MAP2K3", "LRRK2",
                 "ARFGAP3","GBA","CR1","HKR1","CD33","SEC31A","PASK",
                 "G3BP1","XRN1","KCNK18","PTPN18","PRKCD","KLF14","PDIA2")

## PD clinvar pathogenic
clinvar <- read.table(paste0(inPath, 'clinvar_pathogenic_snv_pd.bed'), header=FALSE, stringsAsFactors=FALSE)
clinvar$'CHR:POS' <- paste(clinvar$V1, clinvar$V3, sep=":")

tab <- read.table(paste0(inPath,'jointcall.txt'), header=TRUE, stringsAsFactors=FALSE)
tab$'CHR:POS' <- paste(tab$CHROM, tab$POS, sep=":")
tab[,c("AC", "AN", "AC_nfe_controls", "AN_nfe_controls", "AC_hex",  "AN_hex")] <- NULL
tab <- tab[tab$CHROM != "X",] ## autosomes only
tab <- tab[(nchar(tab$REF)==1 & nchar(tab$ALT)==1),] ## SNPs only
#tab[tab$`CHR:POS` %in% clinvar$`CHR:POS`,] ## in clinvar
tab <- tab[tab$AC_cases>1,] ## variants in cases
#tab[tab$`CHR:POS` %in% clinvar$`CHR:POS`,] ## in clinvar
tab <- tab[rowSums(tab[grep("AC_", colnames(tab))])/rowSums(tab[grep("AN_", colnames(tab))]) <= 0.01,] ## maf<=1%

nrow(tab)
table(tab$VEP)
hist(as.numeric(tab$REVEL))
hist(as.numeric(tab$PH))

## missense according to VEP
#tab.ms <- tab[with(tab, grepl("missense", paste(FG, VEP))),]
tab.ms <- tab[tab$VEP=="missense_variant",]
nrow(tab.ms)
table(tab.ms$VEP)

## missense in clinvar
#tab.ms[tab.ms$`CHR:POS` %in% clinvar$`CHR:POS`,]

## PH benign<0.15, possibly damaging, >0.85 damaging
tab.ms[tab.ms$PH>0.6 & tab.ms$REVEL>0.6,]

##--------------------
## for input to varmap: 476 missense variants
## https://www.ebi.ac.uk/thornton-srv/databases/cgi-bin/VarSite/GetPage.pl?uniprot_acc=NONE&template=VarMap.html
write.table(tab.ms[,c("CHROM", "POS", "REF", "ALT")],
            file=paste0(inPath, "/interactome/missense_variants_for_varmap.txt"), row.names=F, quote=F, sep='\t', col.names=F)

## varmap output:
# https://www.ebi.ac.uk/thornton-srv/databases/cgi-bin/VarSite/GetPage.pl?uniprot_acc=n/a&template=documentation_VarMap.html
varmap <- read.table(paste0(inPath, "/interactome/missense_variants_varmap.tsv"), header=TRUE, sep='\t', stringsAsFactors=FALSE)

#PTPRR_HUMAN
#F8VVE9_HUMAN 
##------------
## missense variants in top genes only
skato_ensids <- gene_ids[gene_ids$symbol %in% skato_genes,"ID"]
skato_ensids[!skato_ensids %in% varmap$GENE_ACC]
skato_ensids <- c(skato_ensids, "ENSG00000268041")#arhgef1=ENSG00000268041
varmap <- varmap[varmap$GENE_ACC %in% skato_ensids,]
nrow(varmap)
##------------

## output for interactome
#VEP_AA:Reference amino acid containing the variant base
#UNIPROT_AA:canonical aa
#AA_CHANGE:aa change caused by variant
#USER_BASE should match VEP_CODING_BASE & ENSEMBL_BASE
#SEQ_NO:aa position in the UniProt canonical isoform sequence
table(varmap$HAVE_PDB)
table(varmap$PDB_UNIPROT_MATCH)
table(varmap$SYNONYMOUS) ## TRUE=synonymous amino acid change
table(varmap$CHANGE_TYPE)

varmap <- varmap[,c("CHROMOSOME", "COORDS", "GENE_ACC",
                    "USER_BASE", "USER_VARIANT", "VEP_CODING_BASE", "ENSEMBL_BASE", 
                    "PROTEIN_NAME", "UNIPROT_ACCESSION", "RES_NUM", "SEQ_NO",
                    "UNIPROT_AA", "VEP_AA", "AA_CHANGE")]

#USER_BASE should match VEP_CODING_BASE | ENSEMBL_BASE
varmap[(varmap$USER_BASE==varmap$VEP_CODING_BASE | varmap$USER_BASE==varmap$ENSEMBL_BASE),]

varmap <- varmap[,c("UNIPROT_ACCESSION", "SEQ_NO", "VEP_AA", "AA_CHANGE")]

varmap <- tidyr::separate(data = varmap, col = AA_CHANGE, into = c("AA_1", "AA_2"), sep = "\\/")
#varmap <- within(varmap, AA_CHANGE<-data.frame(do.call('rbind', strsplit(as.character(AA_CHANGE), '/', fixed=TRUE))))

all(varmap$VEP_AA==varmap$AA_1)

##  uniprot accessions are missing for some
varmap <- varmap[,c("UNIPROT_ACCESSION", "SEQ_NO", "AA_1", "AA_2")]
varmap <- varmap[varmap$SEQ_NO!="-",] ## 72 variants with no AA info
varmap <- varmap[varmap$UNIPROT_ACCESSION!="-",] ## 104 no uniprot accession
#varmap$UNIPROT_ACCESSION <- gsub("\\_HUMAN", "", varmap$UNIPROT_ACCESSION)

## uniprot accessions to uniProtKB from:https://www.uniprot.org/uploadlists/
#write.table(unique(varmap$UNIPROT_ACCESSION), file="~/Downloads/uniprot_accession.txt", row.names=F, quote=F, sep='\t', col.names=F)

## sed 1d uniprot_ids.tab | cut -f 1,2 > uniprot_acc_ids.tab
up_ids <- read.table(paste0(inPath, "interactome/uniprot_acc_ids.tab"), sep='\t', header=FALSE)
colnames(up_ids) <- c("UNIPROT_ACCESSION", "uniProtKB")

varmap <- merge(varmap, up_ids, by="UNIPROT_ACCESSION")
varmap <- varmap[,c("uniProtKB", "SEQ_NO", "AA_1", "AA_2")]
colnames(varmap) <- c("Uniprot", "position", "AA1", "AA2")

## envision
#envision[,c("Uniprot", "position", "AA1", "AA2")]

var.env <- merge(varmap, envision, by=c("Uniprot", "position", "AA1", "AA2"), all=F)
write.table(var.env, file=paste0(inPath, "envision_predictions_top_missense.txt"), quote=F, row.names=F, sep='\t')

## for input to interactome INSIDER
## http://interactomeinsider.yulab.org/mutations.html
## 430 variants in 233 genes for all missense vars
## 53/58 missense vars in top skato genes
#write.table(varmap, file=paste0(inPath, "missense_varmap_for_interactome.txt"), row.names=F, quote=F, sep='\t', col.names=F)
write.table(varmap, file=paste0(inPath, "/interactome/missense_varmap_skato_for_interactome.txt"), row.names=F, quote=F, sep='\t', col.names=F)

##---------
## output from INSIDER (sent from Yu lab)
pred_het <- read.table(paste0(inPath, "/interactome/enrichment_pred_het.txt"), header=TRUE, sep='\t', stringsAsFactors=FALSE, na.strings=c("","NA"))
pred_het <- pred_het[,grep("SE_", colnames(pred_het), invert=T)]
## remove rows with all NA
pred_het <- pred_het[apply(pred_het[,-(1:6)], 1, function(x) { !all(is.na(x)) }),]
pred_het <- pred_het[order(pred_het$Res_AB_VeryHigh, decreasing=TRUE),]

up_ids <- read.table(paste0(inPath, "/interactome/uniprot_acc_ids.tab"), sep='\t', header=FALSE)
colnames(up_ids) <- c("UNIPROT_ACCESSION", "uniProtKB")

## replace uniprot ids with gene names
pred_het$Protein_A <- up_ids$UNIPROT_ACCESSION[match(pred_het$Protein_A, up_ids$uniProtKB)]
pred_het$Protein_B <- up_ids$UNIPROT_ACCESSION[match(pred_het$Protein_B, up_ids$uniProtKB)]


