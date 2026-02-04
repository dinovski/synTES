#!/bin/bash

## filter and annotate case VCF with control AC/AN

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
BCFTOOLS=/usr/local/bin/bcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
SNPEFF=/data2/dina/resources/snpEff/SnpSift_4.3t/snpEff

DIR=/data2/dina/ADPD/PDSEQ/analysis/gatk_new/all_reads/vcfs
ODIR=/data2/dina/ADPD/PDSEQ/results/all_reads

## variants to exclude
FILTER_BED=/data2/dina/ADPD/PDSEQ/results/all_reads/QC/pd.exclude.bed

VCF=/data2/dina/ADPD/PDSEQ/analysis/gatk_new/all_reads/vcfs/pd_all.hc.snps.indels.pass.target.ss138.snpeff.vep.biallelic.vcf.gz

## exclude samples (related, excessive het, high missing)
#grep -v "ND19\|200301\|101980\|WH_1063_1\|WH_1122_1\|WH_1058_1\|father_nd30" ids_cases > ids_cases_filt

##-------------------------------
## exclude individuals and filter variants
${BCFTOOLS} view --samples-file ids_cases_filt -T ^${FILTER_BED} ${VCF} \
-Oz -o ${DIR}/$(basename ${VCF} ".vcf.gz").cases.filt.vcf.gz

${BCFTOOLS} view --samples-file ids_hapmap -T ^${FILTER_BED} ${VCF} \
-Oz -o ${DIR}/$(basename ${VCF} ".vcf.gz").hapmap.filt.vcf.gz

##-------------------------------
## internal hapmap control counts
${VCFTOOLS} --gzvcf ${DIR}/$(basename ${VCF} ".vcf.gz").hapmap.filt.vcf.gz --get-INFO AC --get-INFO AN \
--stdout | sed 1d | bgzip -c > ${ODIR}/hapmap.sites.tab.gz && tabix -s1 -b2 -e2 ${ODIR}/hapmap.sites.tab.gz

echo "##INFO=<ID=AC_hapmap,Number=1,Type=Integer,Description="Allele count HapMap controls">
##INFO=<ID=AN_hapmap,Number=A,Type=Integer,Description="Allele number HapMap controls">" > ${ODIR}/hapmap.annots.hdr

##-------------------------------
## annotate filtered case VCF
## 98 hapmap ceu, MGRB healthy aged controls, healthy exomes, gnomad NFE controls, gnomad NFE non-neuro
CASE_VCF=${DIR}/$(basename ${VCF} ".vcf.gz").cases.filt.vcf.gz

bcftools annotate -a ${ODIR}/hapmap.sites.tab.gz \
-h ${ODIR}/hapmap.annots.hdr -c CHROM,POS,REF,ALT,AC_hapmap,AN_hapmap ${CASE_VCF} |\
bcftools annotate -a /data2/dina/ADPD/Garvan/results/mgrb_phase2.tab.gz \
-h /data2/dina/ADPD/Garvan/results/mgrb.annots.hdr -c CHROM,POS,REF,ALT,AC_mgrb,AN_mgrb - |\
bcftools annotate -a /data2/dina/ADPD/pd_files/HEX/hex.v1.v2.tab.gz \
-h /data2/dina/ADPD/pd_files/HEX/hex.annots.hdr -c CHROM,POS,REF,ALT,AC_hex,AN_hex - |\
bcftools annotate -a /data2/dina/ADPD/pd_files/gnomad/gnomad.exomes.r2.1.nfe_controls.adpd.tab.gz \
-h /data2/dina/ADPD/pd_files/gnomad/gnomad.nfe_controls.annots.hdr -c CHROM,POS,REF,ALT,controls_AC_nfe,controls_AN_nfe - |\
bcftools annotate -a /data2/dina/ADPD/pd_files/gnomad/gnomad.exomes.r2.1.nfe_noneuro.adpd.tab.gz \
-h /data2/dina/ADPD/pd_files/gnomad/gnomad.nfe_noneuro.annots.hdr -c CHROM,POS,REF,ALT,non_neuro_AC_nfe,non_neuro_AN_nfe - \
-Oz -o ${DIR}/$(basename ${VCF} ".vcf.gz").cases.filt.hapmap.hex.gnomad.mgrb.vcf.gz

ls ${DIR}/$(basename ${VCF} ".vcf.gz").cases.filt.hapmap.hex.gnomad.mgrb.vcf.gz


