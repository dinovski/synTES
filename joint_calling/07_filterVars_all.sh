#!/bin/bash

## output qualifying variants for gene-based collapsing association tests using individual level genotypes
## cases > 0 AND controls > 0 OR cases > 1 OR controls > 1 (ie. no singletons)

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
BEDTOOLS=/usr/local/bin/bedtools
SNPEFF=/data2/dina/resources/snpEff/SnpSift_4.3t/snpEff/
FASTA=/data2/dina/dbase/hg19/Homo_sapiens_assembly19.fasta

## pathogenic SNVs
CLINVAR=/data2/dina/ADPD/pd_files/clinvar/clinvar_pathogenic_snv_pd.bed

## individual/variant filtered, biallelic only; annotated cases and controls
VCF=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/3_filter/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.dbsnp150.no_pop_outliers.filt.annot.all.vcf.gz

DIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/burden/all_maf_1

FILE=/data2/dina/ADPD/PDSEQ/joint_calling/results/jointcall.txt

mkdir -p ${DIR}

## output qualifying variant lists: same criteria as in 05_filterVars_1.sh
min_maf=0
max_maf=0.01

##--------------------------
## clinvar pathogenic variants and associated genes, AC>1 in cases+controls
${BCFTOOLS} view ${VCF} --samples-file ids_keep_filt --min-ac=1 -T ${CLINVAR} |\
${BCFTOOLS} query -f '%ID\t%GL\t%AC_cases\t%AC_mgrb\n' | awk '($1~"rs")' |\
awk '($3+$4 > 0)' | cut -f 1,2 > ${DIR}/clinvar.rsids.genes

cut -f1 ${DIR}/clinvar.rsids.genes | sort | uniq > ${DIR}/clinvar.rsids
cut -f2 ${DIR}/clinvar.rsids.genes | sort | uniq > ${DIR}/clinvar.genes

##----------------------
## output genotype matrix for filtered variants
## bcftools query (any tag in info column) `%INFO/TAG`

##----------
## nonsynonymous
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 && $10 > 0 || $8 > 1 || $10 > 1)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '$26 ~ "frameshift|missense|splice_|stop|start|NMD"' | grep -v "synonymous" |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${DIR}/nonsynonymous.bed

${BCFTOOLS} view ${VCF} --samples-file ids_keep_filt -T ${DIR}/nonsynonymous.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%GL[\t%GT]\n' - |\
sed 's/0\/0/0/g' | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' |\
sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${DIR}/nonsynon.GT.tmp

# output clean header and recode genotypes
${BCFTOOLS} query -l ${VCF} | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "ID", "REF", "ALT", "GENE", $0}' |\
cat - ${DIR}/nonsynon.GT.tmp | awk -v OFS='\t' '{print $1":"$2":"$4":"$5,$0}' | cut -f 1,7- > ${DIR}/nonsynon.GT

##-----------
## no genes with clinvar pathogenic
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
grep -f ${DIR}/clinvar.genes -v - |\
awk '($8 > 0 && $10 > 0 || $8 > 1 || $10 > 1)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)'|\
awk '$26 ~ "frameshift|missense|splice_|stop|start|NMD"' | grep -v "synonymous" |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${DIR}/nonsynonymous_no_clinvar.bed

${BCFTOOLS} view ${VCF} --samples-file ids_keep_filt -T ${DIR}/nonsynonymous_no_clinvar.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%GL[\t%GT]\n' - |\
sed 's/0\/0/0/g' | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' |\
sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${DIR}/nonsynon_no_clinvar.GT.tmp

# output clean header and recode genotypes
${BCFTOOLS} query -l ${VCF} | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "ID", "REF", "ALT", "GENE", $0}' |\
cat - ${DIR}/nonsynon_no_clinvar.GT.tmp | awk -v OFS='\t' '{print $1":"$2":"$4":"$5,$0}' |\
cut -f 1,7- > ${DIR}/nonsynon_no_clinvar.GT

##-----------
## damaging: cadd>15 and PH>0.85; too stringent
## functional effect prediction cutoff (can also use score to weight burden analysis)
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 && $10 > 0 || $8 > 1 || $10 > 1)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '$26 ~ "frameshift|missense|splice_|stop|start|NMD"' | grep -v "synonymous" |\
awk '{ if($26~"missense" && $20>=10 && $21>=0.5 || $26~"missense" && $20>=10 && $21=="?" || \
$26~"missense" && $20=="?" && $21>=0.5 || $26~"missense" && $20=="?" && $21=="?") print $0; else if($26 !~ "missense") print $0;}' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${DIR}/nonsynonymous_fe.bed

${BCFTOOLS} view ${VCF} --samples-file ids_keep_filt -T ${DIR}/nonsynonymous_fe.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%GL[\t%GT]\n' - |\
sed 's/0\/0/0/g' | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' |\
sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${DIR}/nonsynon_fe.GT.tmp

# output clean header and recode genotypes
${BCFTOOLS} query -l ${VCF} | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "ID", "REF", "ALT", "GENE", $0}' |\
cat - ${DIR}/nonsynon_fe.GT.tmp | awk -v OFS='\t' '{print $1":"$2":"$4":"$5,$0}' |\
cut -f 1,7- > ${DIR}/nonsynon_fe.GT

##-----------
## synonymous (VEP)
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 && $10 > 0 || $8 > 1 || $10 > 1)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '$26 == "synonymous_variant"' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${DIR}/synonymous.bed

${BCFTOOLS} view ${VCF} --samples-file ids_keep_filt -T ${DIR}/synonymous.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%GL[\t%GT]\n' - |\
sed 's/0\/0/0/g' | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' |\
sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${DIR}/synon.GT.tmp

${BCFTOOLS} query -l ${VCF} | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "ID", "REF", "ALT", "GENE", $0}' |\
cat - ${DIR}/synon.GT.tmp | awk -v OFS='\t' '{print $1":"$2":"$4":"$5,$0}' | cut -f 1,7- > ${DIR}/synon.GT

##-----------
## benign: synonymous, CADD<5, PH<0.15, revel<0.4
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 && $10 > 0 || $8 > 1 || $10 > 1)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && \
($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '($26 == "synonymous_variant")' |\
awk '($20<5 && $21<0.15 && $25<0.4 || $20=="?" && $21<0.15 && $25<0.4 || $20<5 && $21=="?" && $25<0.4 || $20<5 && $21<0.15 && $25=="?")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${DIR}/benign.bed

${BCFTOOLS} view ${VCF} --samples-file ids_keep_filt -T ${DIR}/benign.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%GL[\t%GT]\n' - |\
sed 's/0\/0/0/g' | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' |\
sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${DIR}/benign.GT.tmp

${BCFTOOLS} query -l ${VCF} | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "ID", "REF", "ALT", "GENE", $0}' |\
cat - ${DIR}/benign.GT.tmp | awk -v OFS='\t' '{print $1":"$2":"$4":"$5,$0}' | cut -f 1,7- > ${DIR}/benign.GT

##-----------
## missense only
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 && $10 > 0 || $8 > 1 || $10 > 1)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '$26 == "missense_variant"' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${DIR}/missense.bed

${BCFTOOLS} view ${VCF} --samples-file ids_keep_filt -T ${DIR}/missense.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%GL[\t%GT]\n' - |\
sed 's/0\/0/0/g' | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' |\
sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${DIR}/missense.GT.tmp

# output header
${BCFTOOLS} query -l ${VCF} | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "ID", "REF", "ALT", "GENE", $0}' |\
cat - ${DIR}/missense.GT.tmp | awk -v OFS='\t' '{print $1":"$2":"$4":"$5,$0}' | cut -f 1,7- > ${DIR}/missense.GT

##-----------
## damaging missense (revel score>0.6)
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 && $10 > 0 || $8 > 1 || $10 > 1)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '$26 == "missense_variant"' | awk '$25 > 0.6' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${DIR}/missense_revel.bed

${BCFTOOLS} view ${VCF} --samples-file ids_keep_filt -T ${DIR}/missense_revel.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%GL[\t%GT]\n' - |\
sed 's/0\/0/0/g' | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' |\
sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${DIR}/missense_revel.GT.tmp

# output header
${BCFTOOLS} query -l ${VCF} | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "ID", "REF", "ALT", "GENE", $0}' |\
cat - ${DIR}/missense_revel.GT.tmp | awk -v OFS='\t' '{print $1":"$2":"$4":"$5,$0}' | cut -f 1,7- > ${DIR}/missense_revel.GT

##-----------
## VEP MOD/HIGH:https://m.ensembl.org/info/genome/variation/prediction/predicted_data.html
${BCFTOOLS} view -t ^X,Y,MT --exclude-types indels ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%AC_cases\t%AN_cases\t%AC_mgrb\t%AN_mgrb\t%AC_hapmap\t%AN_hapmap\t%non_neuro_AC_nfe\t%non_neuro_AN_nfe\t%CSQ\n' - |\
awk '($3 > 0 && $5 > 0 || $3 > 1 || $5 > 1)' |\
awk -v max=$max_maf '(($3+$5+$7+$9)/($4+$6+$8+$10) <= max)' |\
cut -d'|' -f1,3 | tr '|' '\t' | awk '($12=="HIGH" || $12=="MODERATE")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${DIR}/vep_mod_high.bed

${BCFTOOLS} view ${VCF} --samples-file ids_keep_filt --min-ac=1 -T ${DIR}/vep_mod_high.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%GL[\t%GT]\n' - |\
sed 's/0\/0/0/g' | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' |\
sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${DIR}/vep_mod_high.GT.tmp

# output header
${BCFTOOLS} query -l ${VCF} | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "ID", "REF", "ALT", "GENE", $0}' |\
cat - ${DIR}/vep_mod_high.GT.tmp | awk -v OFS='\t' '{print $1":"$2":"$4":"$5,$0}' | cut -f 1,7- > ${DIR}/vep_mod_high.GT

##-----------
## LoF
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 && $10 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '$26 ~ "frameshift|splice_acceptor|splice_donor|stop_gained|stop_lost|start_lost|NMD"' | awk '$26!~"synonymous_variant"' |\
awk '$26!~"missense_variant"' |\awk '$26!="5_prime_UTR_variant"' | awk '$26!="3_prime_UTR_variant"' | awk '$26!="downstream_gene_variant"' | awk '$26!~"intron_variant"' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${DIR}/lof.bed

${BCFTOOLS} view ${VCF} --samples-file ids_keep_filt -T ${DIR}/lof.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%GL[\t%GT]\n' - |\
sed 's/0\/0/0/g' | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' |\
sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${DIR}/lof.GT.tmp

# output header
${BCFTOOLS} query -l ${VCF} | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "ID", "REF", "ALT", "GENE", $0}' |\
cat - ${DIR}/lof.GT.tmp | awk -v OFS='\t' '{print $1":"$2":"$4":"$5,$0}' | cut -f 1,7- > ${DIR}/lof.GT

##-----------
## LoF + missense in intolerant regions
## see constraint/intolerant_exons.sh
${BEDTOOLS} intersect -a ${DIR}/missense.bed -b constraint/intolerant_exons.bed |\
cat - ${DIR}/lof.bed | sort -k1,1 -k2n,2 > ${DIR}/lof_missense_intolerant.bed

${BCFTOOLS} view ${VCF} --samples-file ids_keep_filt -T ${DIR}/lof_missense_intolerant.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%GL[\t%GT]\n' - |\
sed 's/0\/0/0/g' | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' |\
sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${DIR}/lof_missense_intolerant.GT.tmp

# output header
${BCFTOOLS} query -l ${VCF} | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "ID", "REF", "ALT", "GENE", $0}' |\
cat - ${DIR}/lof_missense_intolerant.GT.tmp | awk -v OFS='\t' '{print $1":"$2":"$4":"$5,$0}' |\
cut -f 1,7- > ${DIR}/lof_missense_intolerant.GT

## CCRS
## see constraint/intolerant_exons.sh
${BEDTOOLS} intersect -a ${DIR}/missense.bed -b constraint/ccrs90.bed |\
cat - ${DIR}/lof.bed | sort -k1,1 -k2n,2 > ${DIR}/lof_missense_ccrs90.bed

${BCFTOOLS} view ${VCF} --samples-file ids_keep_filt -T ${DIR}/lof_missense_ccrs90.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%GL[\t%GT]\n' - |\
sed 's/0\/0/0/g' | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' |\
sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${DIR}/lof_missense_ccrs90.GT.tmp

# output header
${BCFTOOLS} query -l ${VCF} | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "ID", "REF", "ALT", "GENE", $0}' |\
cat - ${DIR}/lof_missense_ccrs90.GT.tmp | awk -v OFS='\t' '{print $1":"$2":"$4":"$5,$0}' |\
cut -f 1,7- > ${DIR}/lof_missense_ccrs90.GT

##-----------
rm -rf ${DIR}/*tmp
ls -lh ${DIR}/*GT
