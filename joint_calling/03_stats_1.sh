#!/bin/bash

## output variant list bed files for comparison of SNV distribution between cases and controls
## all QC variants AC>1 in cases/controls and AC>0 in cases AND MGRB

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq

DIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/3_filter/
ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/QC

mkdir -p ${ODIR}

## individual/variant filtered, biallelic only: cases, hapmap, mgrb
VCF=${DIR}/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.dbsnp150.no_pop_outliers.filt.annot.all.vcf.gz

CASE_VCF=${DIR}/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.dbsnp150.no_pop_outliers.filt.annot.cases.vcf.gz
MGRB_VCF=${DIR}/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.dbsnp150.no_pop_outliers.filt.annot.mgrb_phase2.vcf.gz

## output singletons and private doubletons
$VCFTOOLS --gzvcf ${VCF} --singletons --stdout | sed 1d | awk -v OFS='\t' '{print $1,$2-1,$2}' |\
sort -k1,1 -k2n,2 > ${ODIR}/joint_singletons.bed

##-----------------
## all qualifying SNVS, no singletons (NOTE: min-ac based on all samples in input VCF despite samples argument (ie. QC filtered cases, hapmap, mgrb)
#${BCFTOOLS} view --types snps $VCF -T ^${ODIR}/joint_singletons.bed |\

## if including hapmap controls in results
#${BCFTOOLS} view --types snps ${VCF} --min-ac=2 | ${BCFTOOLS} query -f '%CHROM\t%POS\n' |\
#awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/no_single_all.bed

## if excluding hapmap in AC cutoff
${BCFTOOLS} view -t ^X,Y,MT --types snps ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%AC_cases\t%AN_cases\t%AC_mgrb\t%AN_mgrb\n' |\
awk '($3 > 0 && $5 > 0 || $3 > 1 || $5 > 1)' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/no_single_all.bed
##---------

## nonsynonymous
#${BCFTOOLS} view --types snps $VCF -T ^${ODIR}/joint_singletons.bed |\
${BCFTOOLS} view -T ${ODIR}/no_single_all.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%CSQ\n' - |\
sed 1d | cut -d'|' -f1,2 | tr '|' '\t' |\
tr '&' '\t' | cut -f 1-7 | awk '($7 != "synonymous_variant")' |\
egrep -v "upstream|intron|non_coding|downstream|UTR" |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/nonsynonymous_all.bed

## missense
#${BCFTOOLS} view --types snps $VCF -T ^${ODIR}/joint_singletons.bed |\
${BCFTOOLS} view -T ${ODIR}/no_single_all.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%CSQ\n' - |\
sed 1d | cut -d'|' -f1,2 | tr '|' '\t' |\
tr '&' '\t' | cut -f 1-7 | awk '($7 == "missense_variant")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/missense_all.bed

## synonymous
#${BCFTOOLS} view --types snps $VCF -T ^${ODIR}/joint_singletons.bed |\
${BCFTOOLS} view -T ${ODIR}/no_single_all.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%CSQ\n' - |\
sed 1d | cut -d'|' -f1,2 | tr '|' '\t' |\
tr '&' '\t' | cut -f 1-7 | awk '($7 == "synonymous_variant")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/synonymous_all.bed

## benign ($6=cadd; $7=polyphen, $8=revel)
#${BCFTOOLS} view --types snps $VCF -T ^${ODIR}/joint_singletons.bed |\
${BCFTOOLS} view -T ${ODIR}/no_single_all.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%CADD\t%PH\t%REVEL_SCORE\t%CSQ\n' - |\
sed 1d | cut -d'|' -f1,2 | tr '|' '\t' |\
tr '&' '\t' | cut -f 1-10 | awk '($10 == "synonymous_variant")' |\
awk '($6<5 && $7<0.15 && $8<0.4 || $6<5 && $7=="." && $8<0.4 || $6<5 && $7=="." && $8=="." || $6<5 && $7<0.15 && $8==".")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/benign_all.bed

## VEP LOW
${BCFTOOLS} view -T ${ODIR}/no_single_all.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%CSQ\n' - |\
 sed 1d | cut -d'|' -f1,3 | tr '|' '\t' | cut -f 1,2,7 | awk '($3 =="LOW")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/vep_low_all.bed

## VEP HIGH
${BCFTOOLS} view -T ${ODIR}/no_single_all.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%CSQ\n' - |\
sed 1d | cut -d'|' -f1,3 | tr '|' '\t' | cut -f 1,2,7 | awk '($3 =="HIGH")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/vep_high_all.bed

## damaging
#${BCFTOOLS} view --types snps $VCF -T ^${ODIR}/joint_singletons.bed |\
${BCFTOOLS} view -T ${ODIR}/no_single_all.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%CADD\t%PH\t%REVEL_SCORE\t%CSQ\n' - |\
sed 1d | cut -d'|' -f1,2 | tr '|' '\t' |\
tr '&' '\t' | cut -f 1-10 | awk '($10 != "synonymous_variant")' |\
egrep -v "upstream|intron|non_coding|downstream|UTR|splice_region|stop_retained" |\
awk '($6>15 && $7>0.85 && $8<0.7 || $6>15 && $7=="." && $8>0.7 || $6>15 && $7=="." && $8=="." || $6>15 && $7>0.85 && $8==".")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/damaging_all.bed

##-----------------
## 'shared' autosomal SNVs (AC>0 in cases and MGRB)
${BCFTOOLS} view -t ^X,Y,MT --types snps ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%AC_cases\t%AN_cases\t%AC_mgrb\t%AN_mgrb\n' |\
awk '($3 > 0 && $5 > 0)' | awk -v OFS='\t' '{print $1,$2-1,$2}' > ${ODIR}/joint_shared.bed

## shared nonsynonymous
${BCFTOOLS} view -T ${ODIR}/joint_shared.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%CSQ\n' - |\
sed 1d | cut -d'|' -f1,2 | tr '|' '\t' |\
tr '&' '\t' | cut -f 1-7 | awk '($7 != "synonymous_variant")' |\
egrep -v "upstream|intron|non_coding|downstream|UTR" |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/nonsynonymous_shared.bed

## shared missense
${BCFTOOLS} view -T ${ODIR}/joint_shared.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%CSQ\n' - |\
sed 1d | cut -d'|' -f1,2 | tr '|' '\t' |\
tr '&' '\t' | cut -f 1-7 | awk '($7 == "missense_variant")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/missense_shared.bed

## shared synonymous
${BCFTOOLS} view -T ${ODIR}/joint_shared.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%CSQ\n' - |\
sed 1d | cut -d'|' -f1,2 | tr '|' '\t' |\
tr '&' '\t' | cut -f 1-7 | awk '($7 == "synonymous_variant")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/synonymous_shared.bed

## shared benign ($6=cadd; $7=polyphen, $8=revel)
${BCFTOOLS} view -T ${ODIR}/joint_shared.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%CADD\t%PH\t%REVEL_SCORE\t%CSQ\n' - |\
sed 1d | cut -d'|' -f1,2 | tr '|' '\t' |\
tr '&' '\t' | cut -f 1-10 | awk '($10 == "synonymous_variant")' |\
awk '($6<5 && $7<0.15 && $8<0.4 || $6<5 && $7=="." && $8<0.4 || $6<5 && $7=="." && $8=="." || $6<5 && $7<0.15 && $8==".")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/benign_shared.bed

## VEP LOW
${BCFTOOLS} view -T ${ODIR}/joint_shared.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%CSQ\n' - |\
sed 1d | cut -d'|' -f1,3 | tr '|' '\t' | cut -f 1,2,7 | awk '($3 =="LOW")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/vep_low_shared.bed

## VEP MODERATE/HIGH
${BCFTOOLS} view -T ${ODIR}/joint_shared.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%CSQ\n' - |\
sed 1d | cut -d'|' -f1,3 | tr '|' '\t' | cut -f 1,2,7 | awk '($3=="MODERATE" || $3=="HIGH")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/vep_high_shared.bed

## shared damaging
${BCFTOOLS} view -T ${ODIR}/joint_shared.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%CADD\t%PH\t%CSQ\n' - |\
sed 1d | cut -d'|' -f1,2 | tr '|' '\t' |\
tr '&' '\t' | cut -f 1-9 | awk '($9 != "synonymous_variant")' |\
egrep -v "upstream|intron|non_coding|downstream|UTR" |\
awk '($6>=15 && $7>=0.85 || $6>=15 && $7==".")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/damaging_shared.bed

ls -lh ${ODIR}/*bed
