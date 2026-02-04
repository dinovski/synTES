#!/bin/bash

## output QC metrics: sex, relatedness
## PCA PDseq with controls (98 internal HapMap CEU, 2572 MGRB, 2504 1KG samples)
## NOTE: not very informative as most variants MAF < 1%: need to get monomorphic sites; gatk is a mess...
## gvcf2vcf.sh

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin
PLINK=/data2/dina/resources/plink/plink_1.9/plink2
KING=/data2/dina/resources/king_2.1.6/king
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
CLEAN_PLINK=/data2/dina/ADPD/PDSEQ/analysis/scripts/clean_plink.pl

DIR=/data2/dina/ADPD/PDSEQ/results/QC

PD_VCF=/data2/dina/ADPD/PDSEQ/analysis/gatk_new/gvcfs/all/pd_all.hc.snps.indels.pass.target.vcf.gz
MGRB_VCF=/data2/dina/ADPD/Garvan/results/SeattleSeqAnnotation138.MGRB.phase2.SNPtier12.match.vqsr.minrep.WGStier12.unrelated.nocancer.over70.pd_sites.snpeff.vep.pdseq.biallelic.vcf.gz
KG_PLINK=/data2/dbase/1KG/plink/

mkdir -p ${DIR}
mkdir -p ${DIR}/pd
mkdir -p ${DIR}/hapmap
mkdir -p ${DIR}/mgrb

ulimit -n 3000
## --recode outputs ped/map files
## --mind: missingness per individual
## --geno: missingess per marker

## vcf to plink
${PLINK} --vcf ${PD_VCF} --double-id --snps-only --make-bed --out ${DIR}/pd/pd

## convert rsIDs to chr:pos:ref:alt
mv ${DIR}/pd/pd.bim ${DIR}/pd/pd.tmp.bim
cat ${DIR}/pd/pd.tmp.bim | awk -v OFS='\t' '{print $1,$1":"$4":"$5":"$6,$3,$4,$5,$6}' > ${DIR}/pd/pd.bim

## get SNPs in LD (ie uncorrelated to avoid capturing too much variance of LD regions)
## prune: --indep-pairwise window size step r^2
${PLINK} --bfile ${DIR}/pd/pd --indep-pairwise 50 5 0.2 --out ${DIR}/pd/pd

## MGRB
${PLINK} --vcf ${MGRB_VCF} --maf 0.01 --geno 0.1 --double-id --snps-only --make-bed --out ${DIR}/mgrb/mgrb
mv ${DIR}/mgrb/mgrb.bim $DIR/mgrb/mgrb.tmp.bim
cat ${DIR}/mgrb/mgrb.tmp.bim | awk -v OFS='\t' '{print $1,$1":"$4":"$5":"$6,$3,$4,$5,$6}' > ${DIR}/mgrb/mgrb.bim

## 1000 genomes
#${PLINK} --bcf ${KG_BCF} --snps-only --make-bed -allow-extra-chr --out ${DIR}/hapmap/hapmap3
#bcftools view -Oz ${KG_BCF} -R ${TARGET_BED} | > ${DIR}/hapmap/hapmap.keep
#${PLINK} --bfile ${DIR}/hapmap/hapmap3 --extract ${DIR}/pd/pd.prune.in --make-bed --out ${DIR}/hapmap/hapmap3_filt

##----------------------------
## PCA
##----------------------------
## PD cases/controls and 1kg phase 3
${PLINK} --bfile ${DIR}/pd/pd --bmerge ${KG_PLINK}/indep --make-bed --out ${DIR}/pd_hapmap3
## prune
${PLINK} --bfile ${DIR}/pd_hapmap3 --extract ${DIR}/pd/pd.prune.in --biallelic-only --maf 0.01 --make-bed --recode --out ${DIR}/pd_hapmap3_prune

## filter problem snps
#${PLINK} --bfile ${DIR}/hapmap/hapmap3.filtered --exclude ${DIR}/pd_hapmap3-merge.missnp --make-bed --out ${DIR}/hapmap3_filtered
#${PLINK} --bfile ${DIR}/pd --exclude ${DIR}/pd_hapmap3-merge.missnp --make-bed --out ${DIR}/pd_filtered
#${PLINK} --bfile ${DIR}/pd_filtered --bmerge ${DIR}/hapmap3_filtered --make-bed --out ${DIR}/pd_hapmap3

## output eigenvectors
${PLINK} --bfile ${DIR}/pd_hapmap3_prune --pca --out ${DIR}/pd_hapmap3

##---------------
## PD cases/controls, 1kg, and MGRB
${PLINK} --bfile ${DIR}/pd/pd --merge-list ${DIR}/allfiles.txt --make-bed --out ${DIR}/pd_mgrb_hapmap3
## prune
${PLINK} --bfile ${DIR}/pd_mgrb_hapmap3 --extract ${DIR}/pd/pd.prune.in --biallelic-only --maf 0.01 --make-bed --recode --out ${DIR}/pd_mgrb_hapmap3_prune
## output eigenvectors
${PLINK} --bfile ${DIR}/pd_mgrb_hapmap3_prune --pca --out ${DIR}/pd_mgrb_hapmap3

##---------------
## PD cases/controls, and MGRB
${PLINK} --bfile ${DIR}/pd/pd --bmerge ${DIR}/mgrb/mgrb --make-bed --out ${DIR}/pd_mgrb
## prune
${PLINK} --bfile ${DIR}/pd_mgrb --extract ${DIR}/pd/pd.prune.in --biallelic-only --maf 0.01 --make-bed --recode --out ${DIR}/pd_mgrb_prune
## output eigenvectors
${PLINK} --bfile ${DIR}/pd_mgrb_prune --pca --out ${DIR}/pd_mgrb

## plot PCA with plot.R

##----------------------------
## PD QC
##----------------------------

## RELATEDNESS
## only outputs related individuals (kinship coefficient >= 0.0884)
${KING} -b ${DIR}/pd/pd.bed  --related --degree 2 --prefix ${DIR}/pd/king.rel
## ${DIR}/king.rel.kin0

## SEX
## --split-x takes the base-pair position boundaries of PAR and changes chr of all variants in the region to XY
#${PLINK} --bfile ${DIR}/pd/pd --split-x b37 no-fail --make-bed --out ${DIR}/pd_split

## prune snps to reduce LD
${PLINK} --bfile ${DIR}/pd/pd_split --indep-pairwise 50 10 0.35 --out ${DIR}/pd/sex --chr 23-24
${PLINK} --bfile ${DIR}/pd/pd_split --extract ${DIR}/pd/sex.prune.in --make-bed --out ${DIR}/pd/pd_pruned_xy

## Run --check-sex to see just the distribution of F coefficients.
## should get a clump of F coefficients near 1, and a bunch of dispersed values
## F estimates smaller than 0.2 yield female calls, and values larger than 0.8 yield male calls

${PLINK} --bfile ${DIR}/pd/pd_pruned_xy --check-sex --out ${DIR}/pd/pd
## output is ${DIR}/pd/pd.sexcheck

perl ${CLEAN_PLINK} ${DIR}/pd/pd.sexcheck tab
## plink.sexcheck.tab (1=male; 2=female)

## assign sex based on heterozygosity
##${PLINK} --bfile ${DIR}/QC/jansen_pruned_xy --impute-sex 0.8 0.8 --make-bed --out imputed_sex
## unsplit x does not work with no-fail
##${PLINK} --bfile ${DIR}/QC/jansen_pruned_xy -merge-x no-fail --make-bed --out ${DIR}/QC/jansen_pruned_mergex

## remove related individuals
#${PLINK} --file ${ODIR}/pd/pd --remove ${DIR}/pd/king.rel.kin0 --make-bed --recode --out ${DIR}/pd/pd_norel

