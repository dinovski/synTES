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
ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/QC/sex/

## 1000 genomes data
KG_PLINK=/data2/dbase/1KG/phase3/plink/

mkdir -p ${ODIR}

ulimit -n 3000
## --recode outputs ped/map files
## --mind: missingness per individual
## --geno: missingess per marker

## cases, hapmap, mgrb phase2 only
#awk -v OFS='\t' '{print $1,$1}' ids_keep > ids_keep_pca
#--mind 0.25

## exclude samples failing QC to generate PC covariates
grep -v "WH_1122_1\|BABGA" ids_keep_pca > ids_keep_pca_filt
${PLINK} --vcf ${VCF} --keep ids_keep_pca_filt --double-id --snps-only --make-bed --recode --out ${ODIR}/jc

## convert rsIDs to chr:pos:ref:alt
mv ${ODIR}/jc.bim ${ODIR}/jc.tmp.bim
cat ${ODIR}/jc.tmp.bim | awk -v OFS='\t' '{print $1,$1":"$4":"$5":"$6,$3,$4,$5,$6}' > ${ODIR}/jc.bim

##----------------------------
## sex/relatedness
##----------------------------

## RELATEDNESS
## only outputs related individuals (kinship coefficient >= 0.0884)
${KING} -b ${ODIR}/jc.bed  --related --degree 2 --prefix ${ODIR}/king.rel
## ${ODIR}/king.rel.kin0

## SEX
## --split-x takes the base-pair position boundaries of PAR and changes chr of all variants in the region to XY
${PLINK} --bfile ${ODIR}/jc --split-x b37 no-fail --make-bed --out ${ODIR}/jc_split

## prune snps to reduce LD
${PLINK} --bfile ${ODIR}/jc_split --indep-pairwise 50 10 0.35 --out ${ODIR}/sex --chr 23-24
${PLINK} --bfile ${ODIR}/jc_split --extract ${ODIR}/sex.prune.in --make-bed --out ${ODIR}/jc_pruned_xy

## Run --check-sex to see the distribution of F coefficients
## should get a clump of F coefficients near 1, and a bunch of dispersed values
## F estimates smaller than 0.2 yield female calls, and values larger than 0.8 yield male calls

${PLINK} --bfile ${ODIR}/jc_pruned_xy --check-sex --out ${ODIR}/jc
## output is ${ODIR}/jc.sexcheck

perl ${CLEAN_PLINK} ${ODIR}/jc.sexcheck tab
## plink.sexcheck.tab (1=male; 2=female)

## assign sex based on heterozygosity
##${PLINK} --bfile ${DIR}/QC/jansen_pruned_xy --impute-sex 0.8 0.8 --make-bed --out imputed_sex
## unsplit x does not work with no-fail
##${PLINK} --bfile ${DIR}/QC/jansen_pruned_xy -merge-x no-fail --make-bed --out ${DIR}/QC/jansen_pruned_mergex

## remove related individuals
#${PLINK} --file ${ODIR}/jc --remove ${ODIR}/king.rel.kin0 --make-bed --recode --out ${ODIR}/jc_norel

