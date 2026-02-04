#!/bin/bash

## filter variants for association tests: MAF<1%
## variant based: AC>0 in cases and AN>0 controls
## gene based: AC>0 in cases OR controls

BCFTOOLS=/data2/dina/resources/bcftools/bcftools
BEDTOOLS=/usr/local/bin/bedtools

DIR=/data2/dina/ADPD/MSA/results/

CLINVAR=/data2/dina/ADPD/pd_files/clinvar/clinvar_pathogenic_snv_pd.bed
VCF=/data2/dina/ADPD/MSA/results/msa_jmorp.ss138.snpeff.vep.annot.vcf.gz

## $6 & 7 = ac/an cases
## $8 & 9 = ac/an controls
## $10 & 11 = ac/an JMorp controls
## $12 & 13 = ac/an gnomad_eas_jpn_non_neuro

IN_FILE=${DIR}/msa_jmorp.txt
max_maf=0.01

## clinvar pathogenic
${BEDTOOLS} intersect -u -f 1 -r -a ${VCF} -b ${CLINVAR} | cut -f 1-5,8 | cut -d';' -f 1-3 | grep -v "AC=0" | cut -f 3 | grep -v "\\." > ${DIR}/clinvar.rsids
#grep -f ${DIR}/clinvar.rsids ${IN_FILE} > ${DIR}/clinvar.keep

## autosomal SNVs MAF < 1% cases, controls, JMorp
cat ${IN_FILE} | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk -v max=$max_maf '(($6+$8+$10)/($7+$9+$11) <= max)' > ${DIR}/msa_jmorp.filt.txt

FILE=${DIR}/msa_jmorp.filt.txt

##---------------
## cases v. internal controls
awk '($6 > 0 || $9 > 0)' ${FILE} |\
awk '$21 ~ "frameshift|missense|splice-|splice_|stop|start|NMD"' | grep -v "synonymous" |\
awk '{ if($21~"missense" && $16>=10 && $17>=0.5 || $21~"missense" && $16>=10 && $17=="?" || \
$21~"missense" && $16=="?" && $17>=0.5 || $21~"missense" && $16=="?" && $17=="?") print $0; else if($21 !~ "missense") print $0;}' |\
sort | uniq | cat <(head -n1 ${IN_FILE}) - > ${DIR}/variants.annot.filt.nonsynon.controls.txt

## no functional effect filter
awk '($6 > 0 && $9 > 0)' ${FILE} |\
awk '$21 ~ "frameshift|missense|splice-|splice_|stop|start|NMD"' | grep -v "synonymous" |\
sort | uniq | cat <(head -n1 ${IN_FILE}) - > ${DIR}/variants.annot.filt.nonsynon.no_fe.controls.txt

## missense only
awk '($6 > 0 && $9 > 0)' ${FILE} |\
awk '($21=="missense_variant")' |\
sort | uniq | cat <(head -n1 ${IN_FILE}) - > ${DIR}/variants.annot.filt.missense.controls.txt

## lof
awk '($6 > 0 && $9 > 0)' ${FILE} |\
awk '$21 ~ "frameshift|splice-|splice_|stop|start|NMD"' | awk '$21!~"synonymous_variant"' | awk '$21!~"missense_variant"' |\
awk '$21!="5_prime_UTR_variant"' | awk '$21!="3_prime_UTR_variant"' | awk '$21!="downstream_gene_variant"' | awk '$21!~"intron_variant"' |\
sort | uniq | cat <(head -n1 ${IN_FILE}) - > ${DIR}/variants.annot.filt.lof.controls.txt

## synonymous only: only 1 MAF 1%
awk '($6 > 0 && $9 > 0)' ${FILE} |\
egrep -v "frameshift|missense|splice-|splice_|stop|start|NMD" |\
sort | uniq | cat <(head -n1 ${IN_FILE}) - > ${DIR}/variants.annot.filt.synon.controls.txt

##---------------
## cases v. jmorp
awk '($6 > 0 && $11 > 0)' ${FILE} |\
awk '$21 ~ "frameshift|missense|splice-|splice_|stop|start|NMD"' | grep -v "synonymous" |\
awk '{ if($21~"missense" && $16>=10 && $17>=0.5 || $21~"missense" && $16>=10 && $17=="?" || \
$21~"missense" && $16=="?" && $17>=0.5 || $21~"missense" && $16=="?" && $17=="?") print $0; else if($21 !~ "missense") print $0;}' |\
sort | uniq | cat <(head -n1 ${IN_FILE}) - > ${DIR}/variants.annot.filt.nonsynon.jmorp.txt

## no functional effect filter
awk '($6 > 0 && $11 > 0)' ${FILE} |\
awk '$21 ~ "frameshift|missense|splice-|splice_|stop|start|NMD"' | grep -v "synonymous" |\
sort | uniq | cat <(head -n1 ${IN_FILE}) - > ${DIR}/variants.annot.filt.nonsynon.no_fe.jmorp.txt

## missense only
awk '($6 > 0 && $11 > 0)' ${FILE} |\
awk '($21=="missense_variant")' |\
sort | uniq | cat <(head -n1 ${IN_FILE}) - > ${DIR}/variants.annot.filt.missense.jmorp.txt

## lof
awk '($6 > 0 && $11 > 0)' ${FILE} |\
awk '$21 ~ "frameshift|splice-|splice_|stop|start|NMD"' | awk '$21!~"synonymous_variant"' | awk '$21!~"missense_variant"' |\
awk '$21!="5_prime_UTR_variant"' | awk '$21!="3_prime_UTR_variant"' | awk '$21!="downstream_gene_variant"' | awk '$21!~"intron_variant"' |\
sort | uniq | cat <(head -n1 ${IN_FILE}) - > ${DIR}/variants.annot.filt.lof.jmorp.txt

## synonymous only
awk '($6 > 0 && 11 > 0)' ${FILE} |\
egrep -v "frameshift|missense|splice-|splice_|stop|start|NMD" |\
sort | uniq | cat <(head -n1 ${IN_FILE}) - > ${DIR}/variants.annot.filt.synon.jmorp.txt

##-----------------
## collapse by gene for burden test: total allele count per gene
## gene,  cases_count, cases_tot, controls_count, controls_tot, jmorp_count, jmorp_tot

##--------
## internal controls
awk '($6 > 0 || $8 > 0)' ${FILE} |\
awk '$21 ~ "frameshift|missense|splice-|splice_|stop|start|NMD"' | grep -v "synonymous" |\
awk '{ if($21~"missense" && $16>=10 && $17>=0.5 || $21~"missense" && $16>=10 && $17=="?" || \
$21~"missense" && $16=="?" && $17>=0.5 || $21~"missense" && $16=="?" && $17=="?") print $0; else if($21 !~ "missense") print $0;}' |\
cut -f 5-11 | datamash -s -g 1 sum 2,4,6 max 3,5,7 |\
awk -v OFS='\t' 'BEGIN{print "gene","c_cases","n_cases","c_controls","n_controls","c_jmorp","n_jmorp"};{print $1,$2,$5,$3,$6,$4,$7}' |\
awk '($3 > 0 && $5 > 0)' > ${DIR}/genes.annot.filt.nonsynon.controls.txt

awk '($6 > 0 || $8 > 0)' ${FILE} |\
awk '$21 ~ "frameshift|missense|splice-|splice_|stop|start|NMD"' | grep -v "synonymous" |\
cut -f 5-11 | datamash -s -g 1 sum 2,4,6 max 3,5,7 |\
awk -v OFS='\t' 'BEGIN{print "gene","c_cases","n_cases","c_controls","n_controls","c_jmorp","n_jmorp"};{print $1,$2,$5,$3,$6,$4,$7}' |\
awk '($3 > 0 && $5 > 0)' > ${DIR}/genes.annot.filt.nonsynon.no_fe.controls.txt

awk '($6 > 0 || $8 > 0)' ${FILE} |\
awk '($21=="missense_variant")' |\
cut -f 5-11 | datamash -s -g 1 sum 2,4,6 max 3,5,7 |\
awk -v OFS='\t' 'BEGIN{print "gene","c_cases","n_cases","c_controls","n_controls","c_jmorp","n_jmorp"};{print $1,$2,$5,$3,$6,$4,$7}' |\
awk '($3 > 0 && $5 > 0)' > ${DIR}/genes.annot.filt.missense.controls.txt

awk '($6 > 0 || $8 > 0)' ${FILE} |\
awk '$21 ~ "frameshift|splice-|splice_|stop|start|NMD"' | awk '$21!~"synonymous_variant"' | awk '$21!~"missense_variant"' |\
awk '$21!="5_prime_UTR_variant"' | awk '$21!="3_prime_UTR_variant"' | awk '$21!="downstream_gene_variant"' | awk '$21!~"intron_variant"' |\
cut -f 5-11 | datamash -s -g 1 sum 2,4,6 max 3,5,7 |\
awk -v OFS='\t' 'BEGIN{print "gene","c_cases","n_cases","c_controls","n_controls","c_jmorp","n_jmorp"};{print $1,$2,$5,$3,$6,$4,$7}' |\
awk '($3 > 0 && $5 > 0)' > ${DIR}/genes.annot.filt.lof.controls.txt

##--------
## jmorp
awk '($6 > 0 || $10 > 0)' ${FILE} |\
awk '$21 ~ "frameshift|missense|splice-|splice_|stop|start|NMD"' | grep -v "synonymous" |\
awk '{ if($21~"missense" && $16>=10 && $17>=0.5 || $21~"missense" && $16>=10 && $17=="?" || \
$21~"missense" && $16=="?" && $17>=0.5 || $21~"missense" && $16=="?" && $17=="?") print $0; else if($21 !~ "missense") print $0;}' |\
cut -f 5-11 | datamash -s -g 1 sum 2,4,6 max 3,5,7 |\
awk -v OFS='\t' 'BEGIN{print "gene","c_cases","n_cases","c_controls","n_controls","c_jmorp","n_jmorp"};{print $1,$2,$5,$3,$6,$4,$7}' |\
awk '($3 > 0 && $7 > 0)' > ${DIR}/genes.annot.filt.nonsynon.jmorp.txt

awk '($6 > 0 || $10 > 0)' ${FILE} |\
awk '$21 ~ "frameshift|missense|splice-|splice_|stop|start|NMD"' | grep -v "synonymous" |\
cut -f 5-11 | datamash -s -g 1 sum 2,4,6 max 3,5,7 |\
awk -v OFS='\t' 'BEGIN{print "gene","c_cases","n_cases","c_controls","n_controls","c_jmorp","n_jmorp"};{print $1,$2,$5,$3,$6,$4,$7}' |\
awk '($3 > 0 && $7 > 0)' > ${DIR}/genes.annot.filt.nonsynon.no_fe.jmorp.txt

awk '($6 > 0 || $10 > 0)' ${FILE} |\
awk '($21=="missense_variant")' |\
cut -f 5-11 | datamash -s -g 1 sum 2,4,6 max 3,5,7 |\
awk -v OFS='\t' 'BEGIN{print "gene","c_cases","n_cases","c_controls","n_controls","c_jmorp","n_jmorp"};{print $1,$2,$5,$3,$6,$4,$7}' |\
awk '($3 > 0 && $7 > 0)' > ${DIR}/genes.annot.filt.missense.jmorp.txt

awk '($6 > 0 || $10 > 0)' ${FILE} |\
awk '$21 ~ "frameshift|splice-|splice_|stop|start|NMD"' | awk '$21!~"synonymous_variant"' | awk '$21!~"missense_variant"' |\
awk '$21!="5_prime_UTR_variant"' | awk '$21!="3_prime_UTR_variant"' | awk '$21!="downstream_gene_variant"' | awk '$21!~"intron_variant"' |\
cut -f 5-11 | datamash -s -g 1 sum 2,4,6 max 3,5,7 |\
awk -v OFS='\t' 'BEGIN{print "gene","c_cases","n_cases","c_controls","n_controls","c_jmorp","n_jmorp"};{print $1,$2,$5,$3,$6,$4,$7}' |\
awk '($3 > 0 && $7 > 0)' > ${DIR}/genes.annot.filt.lof.jmorp.txt

wc -l ${DIR}/*annot.filt*

