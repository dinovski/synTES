y#!/bin/bash

## basic variant filtering:
# target region only
# PASS all GATK filters
# GQ>20 and Q>50
# split multiallelic and left-align indels

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
BEDTOOLS=/usr/local/bin/bedtools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools

FASTA=/data2/dina/dbase/hg19/Homo_sapiens_assembly19.fasta
## overlapping sites combined
TARGET_BED=/data2/dina/ADPD/PDSEQ/joint_calling/garvan_data/adpd_targets.nochr.merged.bed

## hard filtered callset (ie. no VQSR)
DIR=/data2/dina/ADPD/PDSEQ/joint_calling/garvan_data
ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results

FULL_VCF=${DIR}/VCFs/preVQSR/harvard_jointcall.snps.indels.vcf.gz

mkdir -p ${ODIR}
mkdir -p ${ODIR}/VCFs

echo "joint called VCF: $(ls ${FULL_VCF})"
echo "total variants: $(zcat ${FULL_VCF} | grep -v "#" | wc -l)"

## rename PDseq samples to remove spaces
${BCFTOOLS} reheader --samples reheader_ids.txt ${FULL_VCF} -o ${ODIR}/VCFs/1_filter/harvard_jointcall.snps.indels.rename.vcf.gz

FULL_VCF_RENAME=${ODIR}/VCFs/1_filter/harvard_jointcall.snps.indels.rename.vcf.gz

##----------
zcat ${FULL_VCF_RENAME} | awk -F '\t' '{if($0 ~ /\#/) print; else if($7 == "PASS") print}' |\
intersectBed -u -a - -header -b ${TARGET_BED} | bgzip > ${ODIR}/VCFs/1_filter/harvard_jointcall.snps.indels.pass.target.vcf.gz

${VCFTOOLS} --gzvcf ${ODIR}/VCFs/1_filter/harvard_jointcall.snps.indels.pass.target.vcf.gz \
--minGQ 20 --minQ 50 --recode --recode-INFO-all \
--stdout | bgzip -c > ${ODIR}/VCFs/1_filter/harvard_jointcall.snps.indels.pass.target.qual.intersect.vcf.gz

##----------
## target region only, GQ>20 and Q>50
# ${BCFTOOLS} view -f 'PASS'
#zcat ${FULL_VCF_RENAME} | awk -F '\t' '{if($0 ~ /\#/) print; else if($7 == "PASS") print}' |\
${BCFTOOLS} view -f 'PASS' -T ${TARGET_BED} - | ${BCFTOOLS} filter -i 'QUAL>50 && FMT/GQ>20' - \
-Oz -o ${ODIR}/VCFs/1_filter/harvard_jointcall.snps.indels.pass.target.qual.vcf.gz


## off-target pass variants
#zcat ${FULL_VCF_RENAME} | awk -F '\t' '{if($0 ~ /\#/) print; else if($7 == "PASS") print}' |\
${BCFTOOLS} view -f 'PASS' -T ^${TARGET_BED} - \
-Oz -o ${ODIR}/VCFs/1_filter/harvard_jointcall.snps.indels.pass.off_target.qual.vcf.gz

## on-target pass variants
#zcat ${FULL_VCF_RENAME} | awk -F '\t' '{if($0 ~ /\#/) print; else if($7 == "PASS") print}' |\
#bgzip > ${ODIR}/VCFs/1_filter/harvard_jointcall.snps.indels.pass.all_vars.qual.vcf.gz

VCF=${ODIR}/VCFs/1_filter/harvard_jointcall.snps.indels.pass.target.qual.vcf.gz

## multiallelic sites
#${BCFTOOLS} view -m3 $VCF | grep -v "#" | wc -l

## normalize/left-align indels and split multiallelics
${BCFTOOLS} norm -m -any -f ${FASTA} ${VCF} --check w |\
${BCFTOOLS} view -m2 -v snps,indels -O z - -o ${ODIR}/VCFs/1_filter/$(basename $VCF ".vcf.gz").norm.vcf.gz

## output cases/hapmap for annotation with seattle seq (full callset too big)
${BCFTOOLS} view --samples-file ids_cases_hapmap ${ODIR}/VCFs/1_filter/$(basename $VCF ".vcf.gz").norm.vcf.gz \
-O z -o ${ODIR}/VCFs/1_filter/$(basename ${VCF} ".vcf.gz").norm.cases_hapmap.vcf.gz

## MGRB phase2 only (to combine with PDseq annotated VCF)
${BCFTOOLS} view --samples-file ids_mgrb_phase2 ${ODIR}/VCFs/1_filter/$(basename $VCF ".vcf.gz").norm.vcf.gz \
-O z -o ${ODIR}/VCFs/1_filter/$(basename ${VCF} ".vcf.gz").norm.mgrb_phase2.vcf.gz

echo "DONE"
