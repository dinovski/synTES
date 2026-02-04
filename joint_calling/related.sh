#!/bin/bash/

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools

VCF=/data2/dina/ADPD/Garvan/ind_data/phase_2/MGRB.phase2.SNPtier12.match.vqsr.minrep.WGStier12.unrelated.nocancer.over70.pd_sites.vcf.gz
${VCFTOOLS} --gzvcf ${VCF} --maf 0.005 --relatedness --out mgrb_phase2_wgs

## cases and hapmap only
DIR=/data2/dina/ADPD/PDSEQ/joint_calling/
PD_VCF=${DIR}/results/VCFs/1_filter/harvard_jointcall.snps.indels.pass.target.qual.norm.cases_hapmap.vcf.gz

${VCFTOOLS} --gzvcf ${PD_VCF} --maf 0.005 --relatedness --out pd_hapmap

sed 1d mgrb_phase2_wgs.relatedness | awk '($1 != $2)' | awk '($3 > 0.5)'
sed 1d pd_hapmap.relatedness | awk '($1 != $2)' | awk '($3 > 0.5)'
