#!/bin/bash

## add mgrb phase 2 to annotated case/hapmap VCF; update AC/AN
## full VCF was too large for seattle seq annotation
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
#export BCFTOOLS_PLUGINS=/data2/dina/resources/bcftools/plugins

DIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs
ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/2_annotate

PD_VCF=${DIR}/2_annotate/harvard_jointcall.snps.indels.pass.target.qual.norm.cases_hapmap.ss138.snpeff.vep.vcf.gz
MGRB_VCF=${DIR}/1_filter/harvard_jointcall.snps.indels.pass.target.qual.norm.mgrb_phase2.vcf.gz

tabix -p vcf $PD_VCF
tabix -p vcf $MGRB_VCF

#vcf-merge --collapse none $PD_VCF $MGRB_VCF | bgzip -c > ${ODIR}/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.vcf.gz
#zcat ${ODIR}/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.vcf.gz | fill-an-ac | bgzip -c > ${ODIR}/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.ac.an.vcf.gz

${BCFTOOLS} merge ${PD_VCF} ${MGRB_VCF} | bgzip -c > ${ODIR}.tmp.merge.vcf.gz

${BCFTOOLS} +fill-tags ${ODIR}.tmp.merge.vcf.gz \
-Oz -o ${ODIR}/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.vcf.gz -- -t AC,AN,AF

rm -rf ${ODIR}.tmp.merge.vcf.gz
