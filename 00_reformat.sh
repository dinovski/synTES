#!/bin/bash

## anntotate count data with seattleseq, snpeff, VEP, and gnomAD EAS non-neuro
VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
SNPEFF=/data2/dina/resources/snpEff/SnpSift_4.3t/snpEff/

VEP=/data2/dina/resources/ensembl-vep/vep
VEP_DB=/data2/genomes/homo_sapiens_vep_95_GRCh37

TARGET_BED=/data2/dina/ADPD/pd_files/adpd_targets.nochr.bed

DIR=/data2/dina/ADPD/MSA/
ODIR=/data2/dina/ADPD/MSA/results

## updated summary data
awk -v OFS='\t' '{print $1,$2,$11,$9,$10,$13,$3,$4,$5,$6,$7,$8,$12}' ${DIR}/data/msa_summary_data_20201020.txt \
> ${DIR}/data/msa_summary_data_20201020_reformat.txt

## PD genes not in MSA list
#grep -v -f msa_genes.txt pd_genes.txt

NAME=msa
FILE=${DIR}/data/msa_summary_data_20201020_reformat.txt
## IUPAC ambiguity updated according to dbSNP in msa_summary_data_20201020.txt
#rs12895000 14:39517925 T>C
#rs126405 6:10764727 A>G
#rs72508440 6:32489908 G>A

#NAME=501genes
#FILE=${DIR}/data/501genes.txt
## IUPAC ambiguity manually updated in 501genes.txt
#rs2275188 G>M = G>A
#rs300168 A>K = A>G
#rs6433711 C>K = C>G,T
#rs192618 A>K = A>G
#rs2293373 G>M = G>A
#rs192192 G>W = G>A
#rs126405 A>K = A>G
#rs2304329 A>K = A>G,T
#rs4546639 A>K = A>G
#rs3735803 G>M = G>A
#rs3824417 G>M = G>A
#rs1803621 T>S = T>A,C
#rs4784046 T>S = T>C
#rs887384 A>K = A>G
#rs593978 G>M = G>A
#rs2072549 G>M = G>A

## convert iupac alternate alleles
python ${DIR}/analysis/iupac_change.py <(sed 1d ${FILE}) ${ODIR}/${NAME}.allele.counts.info

## convert to VCF
sort -k1,1 -k2n,2 ${ODIR}/${NAME}.allele.counts.info |\
awk -v OFS='\t' '$3!~"rs"{$3="."}1' | sed 's/chr//' |\
awk -v OFS='\t' '{print $1,$2,$3,$4,$5,".",".",AC_cases="$7";AN_cases="$7+$8";AC_controls="$9";AN_controls="$9+$10"}' |\
awk -v OFS='\t' 'BEGIN{print "#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO"};{print $0}' > ${ODIR}/${NAME}.allele.counts.info.vcf.tmp
## 501genes:
#awk -v OFS='\t' '{print $1,$2,$3,$4,$5,".",".","AC_cases="$8";AN_cases="$8+$9";AC_controls="$10";AN_controls="$10+$11}' > ${ODIR}/${NAME}.allele.counts.info.vcf.tmp

echo '##fileformat=VCFv4.2
##INFO=<ID=AC_cases,Number=1,Type=Integer,Description="Allele count MSA cases">
##INFO=<ID=AN_cases,Number=A,Type=Integer,Description="Allele number MSA cases">
##INFO=<ID=AC_controls,Number=1,Type=Integer,Description="Allele count MSA controls">
##INFO=<ID=AN_controls,Number=A,Type=Integer,Description="Allele number MSA controls">' |\
cat - ${ODIR}/${NAME}.allele.counts.info.vcf.tmp > ${ODIR}/${NAME}.allele.counts.info.vcf

bgzip ${ODIR}/${NAME}.allele.counts.info.vcf
tabix -p vcf ${ODIR}/${NAME}.allele.counts.info.vcf.gz

## filter to include PDseq target regions
${BCFTOOLS} view -T ${TARGET_BED} ${ODIR}/${NAME}.allele.counts.info.vcf.gz -Oz -o ${ODIR}/${NAME}.allele.counts.info.pd_sites.vcf.gz

tabix -p vcf ${ODIR}/${NAME}.allele.counts.info.pd_sites.vcf.gz

## output case only counts
${BCFTOOLS} query -f '%CHROM\t%POS\t%REF\t%ALT\t%AC_cases\t%AN_cases\n' ${ODIR}/${NAME}.allele.counts.info.pd_sites.vcf.gz |\
bgzip -c > ${ODIR}/${NAME}.allele.counts.cases.pd_sites.tab.gz

tabix -s1 -b2 -e2 ${ODIR}/${NAME}.allele.counts.cases.pd_sites.tab.gz

echo '##INFO=<ID=AC_cases,Number=1,Type=Integer,Description="Allele count MSA cases">
##INFO=<ID=AN_cases,Number=A,Type=Integer,Description="Allele number MSA cases">' > ${ODIR}/${NAME}_cases.annots.hdr

## output control only counts
${BCFTOOLS} query -f '%CHROM\t%POS\t%REF\t%ALT\t%AC_controls\t%AN_controls\n' ${ODIR}/${NAME}.allele.counts.info.pd_sites.vcf.gz |\
bgzip -c > ${ODIR}/${NAME}.allele.counts.controls.pd_sites.tab.gz

tabix -s1 -b2 -e2 ${ODIR}/${NAME}.allele.counts.controls.pd_sites.tab.gz

echo '##INFO=<ID=AC_controls,Number=1,Type=Integer,Description="Allele count MSA controls">
##INFO=<ID=AN_controls,Number=A,Type=Integer,Description="Allele number MSA controls">' > ${ODIR}/${NAME}_controls.annots.hdr


rm -rf ${ODIR}/*tmp

