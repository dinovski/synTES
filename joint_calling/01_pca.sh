#!/bin/bash

## PCA PDseq with controls (98 internal HapMap CEU, XX MGRB, 2504 1KG samples)
## NOTE: not very informative as most variants MAF < 1%: need to get monomorphic sites

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin
PLINK=/data2/dina/resources/plink/plink_1.9/plink2
KING=/data2/dina/resources/king_2.1.6/king
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
CLEAN_PLINK=/data2/dina/ADPD/PDSEQ/analysis/scripts/clean_plink.pl

DIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/

VCF=${DIR}/VCFs/1_filter/harvard_jointcall.snps.indels.pass.target.qual.norm.vcf.gz

## PDseq, HapMap, MGRB all
#ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/QC/PCA/mgrb_all
## PD, HapMap, MGRB phase2
#ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/QC/PCA/mgrb_phase2
## MGRB predicted non-euro excluded
ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/QC/PCA/mgrb_euro
# exclude 6 asian MGRB outliers
#ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/QC/PCA/mgrb_filt

## 1000 genomes data
KG_PLINK=/data2/dbase/1KG/phase3/plink/
## 471 AJ controls
AJ_PLINK=/data2/dbase/bray/

mkdir -p ${ODIR}

ulimit -n 3000
## --recode outputs ped/map files
## --mind: missingness per individual
## --geno: missingess per marker

## cases, hapmap, mgrb phase2 only
#awk -v OFS='\t' '{print $1,$1}' ids_keep > ids_keep_pca
#--mind 0.25

## set sample filter:
## mgrb_phase2: exclude samples failing QC to generate PC covariates
#grep -v "WH_1122_1\|BABGA" ids_keep_pca > ids_keep_pca_filt
## mgrb_euro: exclude all possible non-european mgrb samples
#grep -v -f mgrb_non_euro ids_keep_pca | grep -v "WH_1122_1\|BABGA" > ids_keep_pca_filt
## mgrb_filt: exclude only 6 asian outliers
#grep -v -f mgrb_asian_exclude ids_keep_pca | grep -v "WH_1122_1\|BABGA" > ids_keep_pca_filt

## exclude potential pop outliers
awk -v OFS='\t' '{print $1,$1}' ids_keep_filt_non_euro > ids_keep_pca_filt

## exclude internal CEU controls for PC covariates
grep -v -f ceu_ctrl_ids.txt ids_keep_pca_filt > ids_keep_pca_filt_no_ceu

## VCF to plink
${PLINK} --vcf ${VCF} --keep ids_keep_pca_filt --geno 0.05 --double-id --snps-only --biallelic-only --maf 0.01 --make-bed --recode --out ${ODIR}/jc

## convert rsIDs to chr:pos:ref:alt
mv ${ODIR}/jc.bim ${ODIR}/jc.tmp.bim
#awk -v OFS='\t' '{print $1,$1":"$4":"$5":"$6,$3,$4,$5,$6}' ${ODIR}/jc.tmp.bim > ${ODIR}/jc.bim
awk -v OFS='\t' '{print $1,$1":"$4,$3,$4,$5,$6}' ${ODIR}/jc.tmp.bim > ${ODIR}/jc.bim

## exclude internal CEU controls for PC covariates
${PLINK} --bfile ${ODIR}/jc --keep ids_keep_pca_filt_no_ceu --make-bed --out ${ODIR}/pd_mgrb

## output SNPs in LE (ie uncorrelated to avoid capturing too much variance of LD regions)
## --indep-pairwise window size step r^2
${PLINK} --bfile ${ODIR}/jc --indep-pairwise 50 5 0.2 --out ${ODIR}/jc
${PLINK} --bfile ${ODIR}/pd_mgrb --indep-pairwise 50 5 0.2 --out ${ODIR}/pd_mgrb

##----------------------------
## PCA
##----------------------------

##------------------
## jointcalling (PD,MGRB,CEU) only
## prune
${PLINK} --bfile ${ODIR}/jc --extract ${ODIR}/jc.prune.in --make-bed --out ${ODIR}/jc_prune

## output eigenvectors
${PLINK} --bfile ${ODIR}/jc_prune --pca --out ${ODIR}/jc

## heterozygosity
${PLINK} --bfile ${ODIR}/jc_prune --het --out ${ODIR}/jc_prune
sed 's/^ *//g' ${ODIR}/jc_prune.het > ${ODIR}/jc_prune.het.tab
#R het_outliers.R

##------------------
## PD,MGRB only
${PLINK} --bfile ${ODIR}/pd_mgrb --extract ${ODIR}/pd_mgrb.prune.in --make-bed --out ${ODIR}/pd_mgrb_prune

## output eigenvectors
${PLINK} --bfile ${ODIR}/pd_mgrb_prune --pca --out ${ODIR}/pd_mgrb

##--------------------
## merge jointcalling and 1KG
## exclude internal CEU controls from 1KG
grep -v -f ceu_ctrl_ids.txt ${KG_PLINK}/indep.fam | awk -v OFS='\t' '{print $1,$2}' > ${ODIR}/ids_1kg_ceu_keep
${PLINK} --bfile ${KG_PLINK}/indep --keep ${ODIR}/ids_1kg_ceu_keep --make-bed --out ${ODIR}/hapmap3

${PLINK} --bfile ${ODIR}/jc --bmerge ${ODIR}/hapmap3 --make-bed --out ${ODIR}/jc_hapmap3

## filter problem snps
${PLINK} --bfile ${ODIR}/jc --exclude ${ODIR}/jc_hapmap3-merge.missnp --make-bed --out ${ODIR}/jc_filtered
${PLINK} --bfile ${ODIR}/hapmap3 --exclude ${ODIR}/jc_hapmap3-merge.missnp --make-bed --out ${ODIR}/hapmap3_filtered
${PLINK} --bfile ${ODIR}/jc_filtered --bmerge ${ODIR}/hapmap3_filtered --make-bed --out ${ODIR}/jc_hapmap3

## exclude snps in LD
${PLINK} --bfile ${ODIR}/jc_hapmap3 --extract ${ODIR}/jc.prune.in --biallelic-only --maf 0.01 --make-bed --recode --out ${ODIR}/jc_hapmap3_prune

## output eigenvectors
${PLINK} --bfile ${ODIR}/jc_hapmap3_prune --pca --out ${ODIR}/jc_hapmap3

##--------------------
## merge jointcalling/1KG with AJ
${PLINK} --bfile ${ODIR}/jc_hapmap3 --bmerge ${AJ_PLINK}/AJ_471_hg19 --make-bed --out ${ODIR}/jc_hapmap3_aj

## flip/filter problem snps
${PLINK} --bfile ${AJ_PLINK}/AJ_471_hg19 --flip ${ODIR}/jc_hapmap3_aj-merge.missnp --make-bed --out ${ODIR}/AJ_471_hg19_flip
${PLINK} --bfile ${ODIR}/jc_hapmap3 --bmerge ${ODIR}/AJ_471_hg19_flip --make-bed --out ${ODIR}/jc_hapmap3_aj
${PLINK} --bfile ${ODIR}/AJ_471_hg19_flip --exclude ${ODIR}/jc_hapmap3_aj-merge.missnp --make-bed --out ${ODIR}/AJ_471_hg19_filt

${PLINK} --bfile ${ODIR}/jc_hapmap3 --bmerge ${ODIR}/AJ_471_hg19_filt --make-bed --out ${ODIR}/jc_hapmap3_aj

## prune
${PLINK} --bfile ${ODIR}/jc_hapmap3_aj --extract ${ODIR}/jc.prune.in --biallelic-only --maf 0.01 --make-bed --recode --out ${ODIR}/jc_hapmap3_aj_prune

## output eigenvectors
${PLINK} --bfile ${ODIR}/jc_hapmap3_aj_prune --pca --out ${ODIR}/jc_hapmap3_aj

##--------------------
## merge pd/mgrb with AJ
${PLINK} --bfile ${ODIR}/pd_mgrb --bmerge ${ODIR}/AJ_471_hg19_filt --make-bed --out ${ODIR}/pd_mgrb_aj

## filter problem snps
${PLINK} --bfile ${ODIR}/AJ_471_hg19_filt --exclude ${ODIR}/pd_mgrb_aj-merge.missnp --make-bed --out ${ODIR}/AJ_471_hg19_filt2
${PLINK} --bfile ${ODIR}/pd_mgrb --exclude ${ODIR}/pd_mgrb_aj-merge.missnp --make-bed --out ${ODIR}/pd_mgrb_filt

${PLINK} --bfile ${ODIR}/pd_mgrb_filt --bmerge ${ODIR}/AJ_471_hg19_filt2 --make-bed --out ${ODIR}/pd_mgrb_aj

## prune
${PLINK} --bfile ${ODIR}/pd_mgrb_aj --extract ${ODIR}/jc.prune.in --biallelic-only --maf 0.01 --make-bed --recode --out ${ODIR}/pd_mgrb_aj_prune

## output eigenvectors
${PLINK} --bfile ${ODIR}/pd_mgrb_aj_prune --pca --out ${ODIR}/pd_mgrb_aj


## plotPCA.R


