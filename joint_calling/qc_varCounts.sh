#!/bin/bash

BCFTOOLS=/data2/dina/resources/bcftools/bcftools
TARGET_BED=/data2/dina/ADPD/PDSEQ/joint_calling/garvan_data/adpd_targets.nochr.merged.bed

## Total PASS|Q>50|GQ>20 variants for ind callsets (new and old gatk), downsampling, and joint callset; 499 cases/98 hapmap only

## joint callset sample IDs were renamed to remove whitespace, etc

##------------------
## variant calling with gatk-4.0.11.0
echo "individual callset:"
${BCFTOOLS} reheader --samples reheader_ids.txt /data2/dina/ADPD/PDSEQ/analysis/gatk_new/all_reads/gvcfs/all/pd_all.hc.snps.indels.vcf |\
${BCFTOOLS} view -f 'PASS' -T ${TARGET_BED} --samples-file ids_cases_hapmap --min-ac=1 - |\
${BCFTOOLS} filter -i 'QUAL>50 && FMT/GQ>20' - | grep -v "#" | wc -l

echo "downsampled to median library size:"
${BCFTOOLS} reheader --samples reheader_ids.txt /data2/dina/ADPD/PDSEQ/analysis/gatk_new/downsampling_1/gvcfs/pd_all.hc.snps.indels.vcf |\
${BCFTOOLS} view -f 'PASS' -T ${TARGET_BED} --samples-file ids_cases_hapmap --min-ac=1 - |\
${BCFTOOLS} filter -i 'QUAL>50 && FMT/GQ>20' - | grep -v "#" | wc -l

echo "downsampled to 1E6 reads:"
${BCFTOOLS} reheader --samples reheader_ids.txt /data2/dina/ADPD/PDSEQ/analysis/gatk_new/downsampling_3/gvcfs/pd_all.hc.snps.indels.vcf |\
${BCFTOOLS} view -f 'PASS' -T ${TARGET_BED} --samples-file ids_cases_hapmap --min-ac=1 - |\
${BCFTOOLS} filter -i 'QUAL>50 && FMT/GQ>20' - | grep -v "#" | wc -l

##------------------
## variant calling with gatk 3.4-0-g7e26428
echo "joint callset:"
${BCFTOOLS} view -f 'PASS' -T ${TARGET_BED} --samples-file ids_cases_hapmap --min-ac=1 \
/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/1_filter/harvard_jointcall.snps.indels.rename.vcf.gz |\
${BCFTOOLS} filter -i 'QUAL>50 && FMT/GQ>20' - | grep -v "#" | wc -l

echo "old ind callset:"
${BCFTOOLS} reheader --samples reheader_ids.txt /data2/dina/ADPD/PDSEQ/analysis/gatk_old/PD_ALL_combined_filtered.rename.vcf |\
${BCFTOOLS} view -f 'PASS' -T ${TARGET_BED} --samples-file ids_cases_hapmap --min-ac=1 - |\
${BCFTOOLS} filter -i 'QUAL>50 && FMT/GQ>20' - | grep -v "#" | wc -l

#individual callset:6714
#downsampled to median library size:6712
#downsampled to 1E6 reads:6711

#joint callset:6707
#old ind callset:6560
