#!/bin/bash

## output VCF with missense in top significant genes
BEDTOOLS=/data2/dina/resources/bedtools/bedtools
VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
SNPEFF=/data2/dina/resources/snpEff/SnpSift_4.3t/snpEff/
FASTA=/data2/dina/dbase/hg19/Homo_sapiens_assembly19.fasta

DIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/
ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/

## individual/variant filtered, biallelic only; annotated
VCF=${DIR}/3_filter/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.dbsnp150.filt.annot.all.vcf.gz

FILE=/data2/dina/ADPD/PDSEQ/joint_calling/results/jointcall.txt

#awk '($8 > 0 && $10 > 0)' |\
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8>0)' |\
awk '(($8+$10+$12+$14)/($9+$11+$13+$15) <= 0.01)' |\
awk '$26 == "missense_variant"' |\
egrep -w "GBA|TEAD2|PKN2|PTPRS|LRRK2|ARHGEF1|PTPRR|MAP2K3|ARFGAP3" |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/top.missense.bed

${BCFTOOLS} view ${VCF} --samples-file ids_keep_filt -T ${ODIR}/top.missense.bed \
-Oz -o ${ODIR}/missense_top_genes.vcf.gz

rm ${ODIR}/top.missense.bed
