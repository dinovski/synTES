#!/bin/bash

## ind-level QC
## see also 01_pca.sh: no outliers >6 SD from mean

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
BEDTOOLS=/usr/local/bin/bedtools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
PLINK=/data2/dina/resources/plink/plink_1.9/plink2
KING=/data2/dina/resources/king/king_2.2.5/king

FASTA=/data2/dina/dbase/hg19/Homo_sapiens_assembly19.fasta
TARGET_BED=/data2/dina/ADPD/PDSEQ/joint_calling/garvan_data/adpd_targets.nochr.merged.bed

#tier 3 variants (low qual based on MGRB WGS)
TIER3=/data2/dina/ADPD/PDSEQ/joint_calling/garvan_data/tier3.bed.gz

DIR=/data2/dina/ADPD/PDSEQ/joint_calling/
ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/QC

mkdir -p ${ODIR}

## all samples: cases, hapmap, mgrb
FULL_VCF=${DIR}/results/VCFs/1_filter/harvard_jointcall.snps.indels.pass.target.qual.norm.vcf.gz

##----------------
## relatedness: related samples were removed from each pd/hapmap and mgrb_phase2
## NOTE: relatedness QC is not reliable; MGRB phase2 has no related samples according to WGS
## ajk stat
#${VCFTOOLS} --gzvcf ${FULL_VCF} --max-missing 0.90 --relatedness --out ${ODIR}/jc

${PLINK} --vcf ${FULL_VCF} --keep ids_keep_pca_filt --geno 0.05 --double-id --snps-only --biallelic-only --maf 0.01 --make-bed --recode --out ${ODIR}/jc

${KING} -b ${ODIR}/jc.bed --unrelated --degree 2 --prefix ${ODIR}/jc.king
${KING} -b ${ODIR}/jc.bed --related --degree 2 --prefix ${ODIR}/jc.rel.king

##---------------
## heterozygosity: see 01_pca.sh
#${VCFTOOLS} --gzvcf ${FULL_VCF} --max-missing 0.95 --MAF 0.002 --het --out ${ODIR}/jc

## ind missingness
${VCFTOOLS} --gzvcf ${FULL_VCF} --missing-indv --out ${ODIR}/jc

## depth by indvidual
${VCFTOOLS} --gzvcf ${FULL_VCF} --depth --out ${ODIR}/jc

## relatedness (cases filtered for relatedness in case-only callset; MGRB confirmed unrelated in WGS)
#awk '($1 != $2)' ${ODIR}/jc.relatedness | awk '$3>0.5'

echo "ind missingness>30%:"
sed 1d ${ODIR}/jc.imiss | awk '($5>0.3)'

echo "ind depth <=20"
sed 1d ${ODIR}/jc.idepth | awk '($3<=20)'

## cases, hapmap, MGRB phase2 samples only
sed 1d ${ODIR}/jc.relatedness | awk '($1 != $2)' | awk '($3 > 0.3)' | grep -f ids_keep -
sed 1d ${ODIR}/jc.imiss | awk '($5>0.20)' | grep -f ids_keep -

## test individual missingness after variant quality filtering due to targeted exome v. WGS

