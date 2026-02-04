#!/bin/bash

## bcftools v. vcftools ts/tv

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq

DIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/3_filter/
ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/scripts/tmp

mkdir -p ${ODIR}

CASE_VCF=${DIR}/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.filt.annot.cases.vcf.gz

head -n1 ../ids_cases_filt > test1
sed -n 2p ../ids_cases_filt > test2

${BCFTOOLS} view --samples-file test1 --types snps --min-ac=1 ${CASE_VCF} |\
${VCFTOOLS} --vcf - --TsTv-summary --out ${ODIR}/test1.ind

${BCFTOOLS} view --samples-file test2 --types snps --min-ac=1 ${CASE_VCF} |\
${VCFTOOLS} --vcf - --TsTv-summary --out ${ODIR}/test2.ind

## compare to /data2/dina/ADPD/PDSEQ/joint_calling/results/QC/joint.psc.stats.txt
