#!/bin/bash

## filter VCFs and output separate cohort counts and VCFs
## all variant/sample filtering happens here

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools

FASTA=/data2/dina/dbase/hg19/Homo_sapiens_assembly19.fasta

## sites to exclude
FILTER_BED=/data2/dina/ADPD/PDSEQ/joint_calling/results/QC/jc.exclude.bed
DB_SNP=/data2/dbase/dbSNP/dbsnp150.hg19.no_chr.bed.gz
REVEL=/data2/dbase/revel/

DIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/
ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/3_filter/

mkdir -p ${ODIR}

## all samples; annotated
VCF_1=${DIR}/2_annotate/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.vcf.gz

# update rsIDs and add REVEL missense variant annotation
${BCFTOOLS} annotate -c CHROM,FROM,TO,ID -a ${DB_SNP} ${VCF_1} |\
${BCFTOOLS} annotate -a ${REVEL}/revel_hg19.sites.tab.gz \
-h ${REVEL}/revel.annots.hdr -c CHROM,POS,REF,ALT,REVEL_SCORE - \
-Oz -o ${DIR}/2_annotate/$(basename ${VCF_1} ".vcf.gz").dbsnp150.vcf.gz

VCF_2=${DIR}/2_annotate/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.dbsnp150.vcf.gz

## ids_keep_filt: cases, hampap, mgrb, excludes QC outliers (n=3113)
## exclude potential non-european MGRB samples
## NOTE: ZAAAA and ZAAAB are hapmap CEU (exclude)
awk '$2!="EUR"' /data2/dina/ADPD/Garvan/ind_data/mgrb_phase2_ancestry.tab | sed 1d | cut -f1 > ids_mgrb_non_euro

## all samp ids:cases, ceu, mgrb
#grep -v -f ids_mgrb_non_euro ids_keep_filt | egrep -v "ZAAAA|ZAAAB" > ids_keep_filt_non_euro
grep -v -f ids_mgrb_non_euro ids_keep_filt | egrep -v "ZAAAA|ZAAAB|B0091|102741|H1086" > ids_keep_filt_non_euro

## filter all pop outliers from full VCF
${BCFTOOLS} view ${VCF_2} --samples-file ids_keep_filt_non_euro \
-Oz -o ${ODIR}/$(basename ${VCF_2} ".vcf.gz").no_pop_outliers.vcf.gz

## MGRB sample IDs: exclude non-european samples
grep -v -f ids_mgrb_non_euro ids_mgrb_phase2_filt | grep -v "ZAAAA\|ZAAAB" > ids_mgrb_phase2_filt_non_euro

egrep -v "B0091|102741|H1086" ids_cases_filt > ids_cases_filt2

mgrb_samp_ids=ids_mgrb_phase2_filt_non_euro
case_samp_ids=ids_cases_filt2
all_samp_ids=ids_keep_filt_non_euro

VCF=${ODIR}/$(basename ${VCF_2} ".vcf.gz").no_pop_outliers.vcf.gz

## QC filtered multiallelic sites
#${BCFTOOLS} view --samples-file ids_keep_filt --min-ac=1 -T ^${FILTER_BED} ${VCF} | grep -v "#" | cut -f -1,2 | sort | uniq -d | $

##------------------
## filter and output AC/AN

##-------
## cases
${BCFTOOLS} view --samples-file ${case_samp_ids} -T ^${FILTER_BED} ${VCF} |\
${VCFTOOLS} --vcf - --get-INFO AC --get-INFO AN --stdout |\
sed 1d | bgzip -c > ${ODIR}/cases.sites.tab.gz && tabix -s1 -b2 -e2 ${ODIR}/cases.sites.tab.gz

#echo "##INFO=<ID=AC_cases,Number=1,Type=Integer,Description="Allele count cases">
###INFO=<ID=AN_cases,Number=A,Type=Integer,Description="Allele number cases">" > ${ODIR}/cases.annots.hdr

##-------
## internal HapMap
${BCFTOOLS} view --samples-file ids_hapmap -T ^${FILTER_BED} ${VCF} |\
${VCFTOOLS} --vcf - --get-INFO AC --get-INFO AN --stdout |\
sed 1d | bgzip -c > ${ODIR}/hapmap.sites.tab.gz && tabix -s1 -b2 -e2 ${ODIR}/hapmap.sites.tab.gz

#echo "##INFO=<ID=AC_hapmap,Number=1,Type=Integer,Description="Allele count HapMap controls">
###INFO=<ID=AN_hapmap,Number=A,Type=Integer,Description="Allele number HapMap controls">" > ${ODIR}/hapmap.annots.hdr

##-------
## mgrb
${BCFTOOLS} view --samples-file ${mgrb_samp_ids} -T ^${FILTER_BED} ${VCF} |\
${VCFTOOLS} --vcf - --get-INFO AC --get-INFO AN --stdout |\
sed 1d | bgzip -c > ${ODIR}/mgrb.sites.tab.gz && tabix -s1 -b2 -e2 ${ODIR}/mgrb.sites.tab.gz

#echo "##INFO=<ID=AC_mgrb,Number=1,Type=Integer,Description="Allele count MGRB controls">
###INFO=<ID=AN_mgrb,Number=A,Type=Integer,Description="Allele number MGRB controls">" > ${ODIR}/mgrb.annots.hdr

##------------------
## filter and add individual cohort counts
## annotate cases and MGRB VCFs w/ mgrb||cases & HapMap+HEX+gnomAD

## cases
${BCFTOOLS} view --samples-file ${case_samp_ids} --min-ac=1 -T ^${FILTER_BED} ${VCF} |\
${BCFTOOLS} norm -m +any -f ${FASTA} - --check-ref w |\
${BCFTOOLS} view -m2 -M2 -v snps,indels - |\
${BCFTOOLS} annotate -a ${ODIR}/mgrb.sites.tab.gz \
-h ${ODIR}/mgrb.annots.hdr -c CHROM,POS,REF,ALT,AC_mgrb,AN_mgrb - |\
${BCFTOOLS} annotate -a ${ODIR}/hapmap.sites.tab.gz \
-h ${ODIR}/hapmap.annots.hdr -c CHROM,POS,REF,ALT,AC_hapmap,AN_hapmap - |\
${BCFTOOLS} annotate -a /data2/dina/ADPD/pd_files/HEX/hex.v1.v2.tab.gz \
-h /data2/dina/ADPD/pd_files/HEX/hex.annots.hdr -c CHROM,POS,REF,ALT,AC_hex,AN_hex - |\
${BCFTOOLS} annotate -a /data2/dina/ADPD/pd_files/gnomad/gnomad.exomes.r2.1.nfe_controls.adpd.tab.gz \
-h /data2/dina/ADPD/pd_files/gnomad/gnomad.nfe_controls.annots.hdr -c CHROM,POS,REF,ALT,controls_AC_nfe,controls_AN_nfe - |\
${BCFTOOLS} annotate -a /data2/dina/ADPD/pd_files/gnomad/gnomad.exomes.r2.1.nfe_noneuro.adpd.tab.gz \
-h /data2/dina/ADPD/pd_files/gnomad/gnomad.nfe_noneuro.annots.hdr -c CHROM,POS,REF,ALT,non_neuro_AC_nfe,non_neuro_AN_nfe - \
-Oz -o ${ODIR}/$(basename ${VCF} ".vcf.gz").filt.annot.cases.vcf.gz

## mgrb
${BCFTOOLS} view --samples-file ${mgrb_samp_ids} --min-ac=1 -T ^${FILTER_BED} ${VCF} |\
${BCFTOOLS} norm -m +any -f ${FASTA} - --check-ref w |\
${BCFTOOLS} view -m2 -M2 -v snps,indels - |\
${BCFTOOLS} annotate -a ${ODIR}/cases.sites.tab.gz \
-h ${ODIR}/cases.annots.hdr -c CHROM,POS,REF,ALT,AC_cases,AN_cases - |\
${BCFTOOLS} annotate -a ${ODIR}/hapmap.sites.tab.gz \
-h ${ODIR}/hapmap.annots.hdr -c CHROM,POS,REF,ALT,AC_hapmap,AN_hapmap - |\
${BCFTOOLS} annotate -a /data2/dina/ADPD/pd_files/HEX/hex.v1.v2.tab.gz \
-h /data2/dina/ADPD/pd_files/HEX/hex.annots.hdr -c CHROM,POS,REF,ALT,AC_hex,AN_hex - |\
${BCFTOOLS} annotate -a /data2/dina/ADPD/pd_files/gnomad/gnomad.exomes.r2.1.nfe_controls.adpd.tab.gz \
-h /data2/dina/ADPD/pd_files/gnomad/gnomad.nfe_controls.annots.hdr -c CHROM,POS,REF,ALT,controls_AC_nfe,controls_AN_nfe - |\
${BCFTOOLS} annotate -a /data2/dina/ADPD/pd_files/gnomad/gnomad.exomes.r2.1.nfe_noneuro.adpd.tab.gz \
-h /data2/dina/ADPD/pd_files/gnomad/gnomad.nfe_noneuro.annots.hdr -c CHROM,POS,REF,ALT,non_neuro_AC_nfe,non_neuro_AN_nfe - \
-Oz -o ${ODIR}/$(basename ${VCF} ".vcf.gz").filt.annot.mgrb_phase2.vcf.gz

## *NOTE: input VCF should only have filtered samples*
${BCFTOOLS} view --min-ac=1 -T ^${FILTER_BED} ${VCF} |\
${BCFTOOLS} norm -m +any -f ${FASTA} - --check-ref w |\
${BCFTOOLS} view -m2 -M2 -v snps,indels - |\
${BCFTOOLS} annotate -a ${ODIR}/cases.sites.tab.gz \
-h ${ODIR}/cases.annots.hdr -c CHROM,POS,REF,ALT,AC_cases,AN_cases - |\
${BCFTOOLS} annotate -a ${ODIR}/mgrb.sites.tab.gz \
-h ${ODIR}/mgrb.annots.hdr -c CHROM,POS,REF,ALT,AC_mgrb,AN_mgrb - |\
${BCFTOOLS} annotate -a ${ODIR}/hapmap.sites.tab.gz \
-h ${ODIR}/hapmap.annots.hdr -c CHROM,POS,REF,ALT,AC_hapmap,AN_hapmap - |\
${BCFTOOLS} annotate -a /data2/dina/ADPD/pd_files/HEX/hex.v1.v2.tab.gz \
-h /data2/dina/ADPD/pd_files/HEX/hex.annots.hdr -c CHROM,POS,REF,ALT,AC_hex,AN_hex - |\
${BCFTOOLS} annotate -a /data2/dina/ADPD/pd_files/gnomad/gnomad.exomes.r2.1.nfe_controls.adpd.tab.gz \
-h /data2/dina/ADPD/pd_files/gnomad/gnomad.nfe_controls.annots.hdr -c CHROM,POS,REF,ALT,controls_AC_nfe,controls_AN_nfe - |\
${BCFTOOLS} annotate -a /data2/dina/ADPD/pd_files/gnomad/gnomad.exomes.r2.1.nfe_noneuro.adpd.tab.gz \
-h /data2/dina/ADPD/pd_files/gnomad/gnomad.nfe_noneuro.annots.hdr -c CHROM,POS,REF,ALT,non_neuro_AC_nfe,non_neuro_AN_nfe - \
-Oz -o ${ODIR}/$(basename ${VCF} ".vcf.gz").filt.annot.all.vcf.gz

tabix -p vcf ${ODIR}/$(basename ${VCF} ".vcf.gz").filt.annot.all.vcf.gz

echo "QC filtered joint VCF: $(ls -lh ${ODIR}/$(basename ${VCF} ".vcf.gz").filt.annot.all.vcf.gz)"

echo "dbnsfp annotated (@harvard) filtered VCF: $(ls -lh ${ODIR}/jointcall_dbnsfp.vcf.gz)"

## summary stats
VCF=${ODIR}/$(basename ${VCF} ".vcf.gz").filt.annot.all.vcf.gz

echo "heterozygosity: $(ls ${ODIR}/jc_filt.het)"
${VCFTOOLS} --gzvcf ${VCF} --het --out ${ODIR}/jc_filt
## 3SD from mean: mean(F) +/- 3*sd(F)
echo "heterozygosity >3SD from mean: $(awk '($5 < -0.23 || $5 > 0.23)' ${ODIR}/jc_filt.het)"

${VCFTOOLS} --gzvcf ${VCF} --missing-indv --out ${ODIR}/jc_filt
echo "ind missingness >20%: $(awk '($5>0.2)' ${ODIR}/jc_filt.imiss)"

echo "depth by indvidual"
${VCFTOOLS} --gzvcf ${VCF} --depth --out ${ODIR}/jc_filt
echo "DP<25: $(awk '$3<25' ${ODIR}/jc_filt.idepth)"

exit 0
