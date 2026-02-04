#!/bin/bash

## variant-level QC: output bed file of variants to exclude from case/control VCF

## FILTERS
# exclude individuals with >25% individual missingness
# keep variants with >=10X coverage in at least 95% of samples
# exclude sites with >5% GT missingness
# exclude sites with HWE P<10E-6 in controls
# exclude with depth > 2x mean depth across all variants

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
BEDTOOLS=/usr/local/bin/bedtools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools

FASTA=/data2/dina/dbase/hg19/Homo_sapiens_assembly19.fasta
TARGET_BED=/data2/dina/ADPD/PDSEQ/joint_calling/garvan_data/adpd_targets.nochr.merged.bed

#tier 3 variants (low qual based on MGRB WGS)
TIER3=/data2/dina/ADPD/PDSEQ/joint_calling/garvan_data/tier3.bed.gz

DIR=/data2/dina/ADPD/PDSEQ/joint_calling/
ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/QC

mkdir -p ${ODIR}

## all samples
FULL_VCF=${DIR}/results/VCFs/1_filter/harvard_jointcall.snps.indels.pass.target.qual.norm.vcf.gz

##------------------
## filter individuals
## cases, hapmap, MGRB phase2 only
#cat ${DIR}/scripts/ids_cases ${DIR}/scripts/ids_hapmap ${DIR}/scripts/ids_mgrb_phase2 > ${DIR}/scripts/ids_keep
grep -v "WH_1122_1\|BABGA" ids_keep > ids_keep_filt

bcftools view --samples-file ids_keep_filt ${FULL_VCF} \
-O z -o ${DIR}/results/VCFs/1_filter/$(basename ${FULL_VCF} ".vcf.gz").cases_hapmap_mgrb_phase2.vcf.gz

VCF=${DIR}/results/VCFs/1_filter/$(basename ${FULL_VCF} ".vcf.gz").cases_hapmap_mgrb_phase2.vcf.gz

## MGRB phase2 only
grep -v "BABGA" ids_mgrb_phase2 > ids_mgrb_phase2_filt

bcftools view --samples-file ids_mgrb_phase2_filt ${VCF} \
-Oz -o ${DIR}/results/VCFs/1_filter/$(basename ${VCF} ".vcf.gz").mgrb_phase2.ind_filt.vcf.gz

MGRB_VCF=${DIR}/results/VCFs/1_filter/$(basename ${VCF} ".vcf.gz").mgrb_phase2.ind_filt.vcf.gz

## PD cases+hapmap only
grep -v "WH_1122_1" ids_cases > ids_cases_filt

bcftools view --samples-file ids_cases_filt ${VCF} \
-Oz -o ${DIR}/results/VCFs/1_filter/$(basename ${VCF} ".vcf.gz").cases.ind_filt.vcf.gz

PD_VCF=${DIR}/results/VCFs/1_filter/$(basename ${VCF} ".vcf.gz").cases.ind_filt.vcf.gz

## HapMap only
bcftools view --samples-file ids_hapmap ${VCF} \
-O z -o ${DIR}/results/VCFs/1_filter/$(basename ${VCF} ".vcf.gz").hapmap.vcf.gz

HAPMAP_VCF=${DIR}/results/VCFs/1_filter/$(basename ${VCF} ".vcf.gz").hapmap.vcf.gz

##------------
## joint calling QC
##------------
zcat ${VCF} | sed 's/VCFv4\.2/VCFv4\.1/' | ${PSEQ} - v-stats > ${ODIR}/jc_snps.indels.pass.target.qual.norm.vstats

## site missingness
${VCFTOOLS} --gzvcf ${VCF} --missing-site --out ${ODIR}/jc

## ind/site depth
${VCFTOOLS} --gzvcf ${VCF} --depth --out ${ODIR}/jc
${VCFTOOLS} --gzvcf ${VCF} --site-depth --out ${ODIR}/jc

## ind site quality
${VCFTOOLS} --gzvcf ${VCF} --site-quality --out ${ODIR}/jc

## depth per genotype
${VCFTOOLS} --gzvcf ${VCF} --geno-depth --out ${ODIR}/jc

FILE=${ODIR}/jc.gdepth
VARS=$(cat $FILE | wc -l)
SAMPS=$(head -n1 ${ODIR}/jc.gdepth | cut -f 1-2 --complement | awk '{print NF}')

## sites with >=10x and 15x
## output bcftools DP matrix
for line in $(seq 2 ${VARS});do
	DP_1=$(sed -n ${line}p $FILE | cut -f 1-2 --complement | tr '\t' '\n' | awk '($1 >= 10)' | wc -l);
	DP_2=$(sed -n ${line}p $FILE | cut -f 1-2 --complement | tr '\t' '\n' | awk '($1 >= 15)' | wc -l);
	sed -n ${line}p $FILE | awk -v samps=$SAMPS -v dp1=$DP_1 -v dp2=$DP_2 -v OFS='\t' '{print $1,$2,dp1/samps,dp2/samps}'
done > ${ODIR}/jc.fraction.depth

## Test independence of multiallelic variants for eventual inclusion
#${VCFTOOLS} --gzvcf ${DIR}/VCFs/harvard_jointcall.snps.indels.pass.target.no_tier3.multiallelic.vcf.gz --geno-chisq --out ${ODIR}/jc
## LD
#${VCFTOOLS} --gzvcf ${VCF} --geno-r2 --out ${ODIR}/jc
#awk '($5 != "-nan" && $5 > 0.8)' ${ODIR}/jc.geno.ld | wc -l

##------------
## hwe at sites with no missing GT
${VCFTOOLS} --gzvcf ${MGRB_VCF} --hardy --max-missing 1.0 --out ${ODIR}/mgrb

${VCFTOOLS} --gzvcf ${HAPMAP_VCF} --hardy --max-missing 1.0 --out ${ODIR}/hapmap

##------------
## QC PDseq (Cases + HapMap) and MGRB separately
##------------
echo "QC cases/hapmap: $(ls $PD_VCF)"

## site missingness
${VCFTOOLS} --gzvcf ${PD_VCF} --missing-site --out ${ODIR}/pd

## site depth
${VCFTOOLS} --gzvcf ${PD_VCF} --site-depth --out ${ODIR}/pd

## site quality
${VCFTOOLS} --gzvcf ${PD_VCF} --site-quality --out ${ODIR}/pd

## depth per genotype
${VCFTOOLS} --gzvcf ${PD_VCF} --geno-depth --out ${ODIR}/pd
FILE=${ODIR}/pd.gdepth
VARS=$(cat $FILE | wc -l)
SAMPS=$(head -n1 ${ODIR}/pd.gdepth | cut -f 1-2 --complement | awk '{print NF}')

for line in $(seq 2 ${VARS});do
        DP=$(sed -n ${line}p $FILE | cut -f 1-2 --complement | tr '\t' '\n' | awk '($1 >= 10)' | wc -l);
        sed -n ${line}p $FILE | awk -v samps=$SAMPS -v dp=$DP -v OFS='\t' '{print $1,$2,dp/samps}'
done > ${ODIR}/pd.fraction.depth

##------------
echo "QC MGRB: $(ls $MGRB_VCF)"

## ind/site missingness
${VCFTOOLS} --gzvcf ${MGRB_VCF} --missing-indv --out ${ODIR}/mgrb
${VCFTOOLS} --gzvcf ${MGRB_VCF} --missing-site --out ${ODIR}/mgrb

## ind/site depth
${VCFTOOLS} --gzvcf ${MGRB_VCF} --depth --out ${ODIR}/mgrb
${VCFTOOLS} --gzvcf ${MGRB_VCF} --site-depth --out ${ODIR}/mgrb

## ind site quality
${VCFTOOLS} --gzvcf ${MGRB_VCF} --site-quality --out ${ODIR}/mgrb

## depth per genotype
${VCFTOOLS} --gzvcf ${MGRB_VCF} --geno-depth --out ${ODIR}/mgrb
FILE=${ODIR}/mgrb.gdepth
VARS=$(cat $FILE | wc -l)
SAMPS=$(head -n1 ${ODIR}/mgrb.gdepth | cut -f 1-2 --complement | awk '{print NF}')

for line in $(seq 2 ${VARS});do
        DP=$(sed -n ${line}p $FILE | cut -f 1-2 --complement | tr '\t' '\n' | awk '($1 >= 10)' | wc -l);
        sed -n ${line}p $FILE | awk -v samps=$SAMPS -v dp=$DP -v OFS='\t' '{print $1,$2,dp/samps}'
done > ${ODIR}/mgrb.fraction.depth

##-----------------------

echo "site missingness >10%: $(sed 1d ${ODIR}/jc.lmiss | awk '($6>0.10)' | wc -l)"
echo "site missingness >5%: $(sed 1d ${ODIR}/jc.lmiss | awk '($6>0.05)' | wc -l)"

echo "site missingness >10%: $(sed 1d ${ODIR}/pd.lmiss | awk '($6>0.10)' | wc -l)"
echo "ind missingness >20%: $(sed 1d ${ODIR}/pd.imiss | awk '($5>0.20)')"

echo "site missingness >10%: $(sed 1d ${ODIR}/mgrb.lmiss | awk '($6>0.10)' | wc -l)"
echo "ind missingness >20%: $(sed 1d ${ODIR}/mgrb.imiss | awk '($5>0.20)')"

echo "tot sites w/ hwe p < 1E-6: $(awk '($6 < 0.000001)' ${ODIR}/mgrb.hwe | wc -l)"
echo "tot sites w/ hwe p < 1E-6: $(awk '($6 < 0.000001)' ${ODIR}/hapmap.hwe | wc -l)"

##-----------------------
## filtering based on jointly called pd, hapmap, mgrb phase2
## output sites to exclude:

## site depth: $3=% covered >=10x; $4=15x
awk '($3 < 0.95)' ${ODIR}/jc.fraction.depth | awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/jc.low_depth.bed

## sites w/ DP > 2x mean DP
MEAN=$(cat ${ODIR}/jc.ldepth | sed 1d | awk '{SUM+=$3}END{print SUM/NR}')
sed 1d ${ODIR}/jc.ldepth | awk -v mu=$MEAN '($3>(2*mu))' | awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/jc.high_depth.bed

#$BCFTOOLS view -T ${ODIR}/jc.high_depth.bed $FULL_VCF

## GT call rate < 95% across all samples
sed 1d ${ODIR}/jc.lmiss | awk '($6 > 0.05)' | awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/jc.missing.bed

## GT call rate < 95% in cases
sed 1d ${ODIR}/pd.lmiss | awk '($6 > 0.05)' | awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/pd.missing.bed

## GT call rate < 95% in mgrb
sed 1d ${ODIR}/mgrb.lmiss | awk '($6 > 0.05)' | awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/mgrb.missing.bed

#awk '($6 < 0.000001)' ${ODIR}/mgrb.hwe | awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/mgrb.hwe.bed
awk '($6 < 0.000001)' ${ODIR}/hapmap.hwe | awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/hapmap.hwe.bed

echo "sites to exclude:"
wc -l ${ODIR}/*.bed

cat ${ODIR}/jc.low_depth.bed ${ODIR}/jc.high_depth.bed ${ODIR}/jc.missing.bed ${ODIR}/pd.missing.bed ${ODIR}/mgrb.missing.bed ${ODIR}/hapmap.hwe.bed |\
sort -k1,1 -k2n,2 | uniq > ${ODIR}/jc.exclude.bed

echo "total variants excluded:"
wc -l ${ODIR}/jc.exclude.bed

## individual depth/missingness after excluding samples and variants
## ind missingness
${BCFTOOLS} view --samples-file ids_keep_filt -T ^${ODIR}/jc.exclude.bed ${FULL_VCF} |\
${VCFTOOLS} --vcf - --missing-indv --out ${ODIR}/jc_filt
sed 1d ${ODIR}/jc_filt.imiss | awk '($5>0.20)'

## ind depth
${BCFTOOLS} view --samples-file ids_keep_filt -T ^${ODIR}/jc.exclude.bed ${FULL_VCF} |\
${VCFTOOLS} --vcf - --depth --out ${ODIR}/jc_filt
sed 1d ${ODIR}/jc_filt.idepth | awk '($3<=20)'
## WH_1023 has <20x depth but missingness OK

rm -rf ${VCF}
rm -rf ${HAPMAP_VCF}
rm -rf ${PD_VCF}
rm -rf ${MGRB_VCF}
