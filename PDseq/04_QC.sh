#!/bin/bash

## variant-level QC: output bed file of variants to exclude

# exclude individuals with 20% individual missingness
# keep variants with >=15X coverage in at least 90% of samples
# exclude variants with depth > 2*mean depth
# exclude sites with >5% GT missingness
# HWE P < 10E-6 in controls

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
BEDTOOLS=/usr/local/bin/bedtools
BCFTOOLS=/usr/local/bin/bcftools

DIR=/data2/dina/ADPD/PDSEQ/analysis/gatk_new/all_reads/vcfs
ODIR=/data2/dina/ADPD/PDSEQ/results/all_reads/QC

## phase2, pd sites, snpeff, vep, seattleseq annotated tier1&2 variants (high quality)
MGRB_VCF=/data2/dina/ADPD/Garvan/results/SeattleSeqAnnotation138.MGRB.phase2.SNPtier12.match.vqsr.minrep.WGStier12.unrelated.nocancer.over70.pd_sites.snpeff.vep.pdseq.biallelic.vcf.gz

## qual filtered biallelic SNPs/indels
VCF=${DIR}/pd_all.hc.snps.indels.pass.target.ss138.snpeff.vep.biallelic.vcf.gz

OT_VCF=/data2/dina/ADPD/PDSEQ/analysis/gatk_new/all_reads/gvcfs/all/pd_all.hc.snps.indels.pass.off_target.vcf.gz

#zcat $VCF | grep "#CHR" | cut -f 1-9 --complement | transpose | grep -v "NA" > ids_cases
#zcat $VCF | grep "#CHR" | cut -f 1-9 --complement | transpose | grep "NA" > ids_hapmap

mkdir -p ${ODIR}

echo "input VCF: $(ls -lh ${VCF})"

##-------------
##individual QC
## NOTE: ND19 is a carrier of A53T, 200301 is not

## relatedness
## ajk stat
${VCFTOOLS} --gzvcf ${VCF} --relatedness --out ${ODIR}/pd

## king
${VCFTOOLS} --gzvcf ${VCF} --relatedness2 --out ${ODIR}/pd

## heterozygosity
${VCFTOOLS} --gzvcf ${VCF} --het --out ${ODIR}/pd

## missingness
${VCFTOOLS} --gzvcf ${VCF} --missing-indv --out ${ODIR}/pd

##-------------
## variant QC
## off target reads
zcat ${OT_VCF}

## on target
zcat ${VCF} | sed 's/VCFv4\.2/VCFv4\.1/' | ${PSEQ} - v-stats > ${ODIR}/pd_all.hc.snps.indels.pass.target.ss138.snpeff.vep.biallelic.vstats

## site missingness
${VCFTOOLS} --gzvcf ${VCF} --missing-site --out ${ODIR}/pd

## ind/site depth
${VCFTOOLS} --gzvcf ${VCF} --depth --out ${ODIR}/pd
${VCFTOOLS} --gzvcf ${VCF} --site-depth --out ${ODIR}/pd

## ind site quality
${VCFTOOLS} --gzvcf ${VCF} --site-quality --out ${ODIR}/pd

## depth per genotype
${VCFTOOLS} --gzvcf ${VCF} --geno-depth --out ${ODIR}/pd

FILE=${ODIR}/pd.gdepth
VARS=$(cat $FILE | wc -l)
SAMPS=$(head -n1 ${ODIR}/pd.gdepth | cut -f 1-2 --complement | awk '{print NF}')

## total samples with depth >= 10X
for line in $(seq 2 ${VARS});do
	DP=$(sed -n ${line}p $FILE | cut -f 1-2 --complement | tr '\t' '\n' | awk '($1 >= 10)' | wc -l);
	sed -n ${line}p $FILE | awk -v samps=$SAMPS -v dp=$DP -v OFS='\t' '{print $1,$2,dp/samps}'
done > ${ODIR}/pd.fraction.10x.depth

## total samples with depth >= 15X
for line in $(seq 2 ${VARS});do
        DP=$(sed -n ${line}p $FILE | cut -f 1-2 --complement | tr '\t' '\n' | awk '($1 >= 15)' | wc -l);
        sed -n ${line}p $FILE | awk -v samps=$SAMPS -v dp=$DP -v OFS='\t' '{print $1,$2,dp/samps}'
done > ${ODIR}/pd.fraction.15x.depth

## LD
#${VCFTOOLS} --gzvcf ${VCF} --geno-r2 --out ${ODIR}/pd
#awk '($5 != "-nan" && $5 > 0.8)' ${ODIR}/pd.geno.ld | wc -l

##------------
## HWE: hapmap and MGRB controls
bcftools view --samples-file ids_hapmap ${VCF} |\
${VCFTOOLS} --vcf - --hardy --max-missing 1.0 --out ${ODIR}/hapmap
echo "tot sites w/ hwe p < 1E-6: $(awk '($6 < 0.000001)' ${ODIR}/hapmap.hwe | wc -l)"

${VCFTOOLS} --gzvcf ${MGRB_VCF} --hardy --max-missing 1.0 --out ${ODIR}/mgrb
echo "tot sites w/ hwe p < 1E-6: $(awk '($6 < 0.000001)' ${ODIR}/mgrb.hwe | wc -l)"

##---------------------

echo "relatedness: $(awk '($1 != $2)' ${ODIR}/pd.relatedness | awk '($3 > 0.3)')"

echo "relatedness 2: $(awk '($1 != $2)' ${ODIR}/pd.relatedness2 | awk '($7 >= 0.0884)')"

echo "individuals w/ excessive heterozygosity:"
echo "hets: $(awk '($5 > 0.4 || $5 < -0.4)' ${ODIR}/pd.het)"
#sed 1d ${ODIR}/pd.het | awk -v OFS='\t' '{print $1,sqrt($5^2)}' | awk '($2>0.5)'

echo "ind missingness >20%: $(sed 1d ${ODIR}/pd.imiss | awk '($5>0.20)')"

##---------------------
## output sites to exclude

## exclude sites w/ DP > 2x mean DP
MEAN=$(cat ${ODIR}/pd.ldepth | sed 1d | awk '{SUM+=$3}END{print SUM/NR}')
sed 1d ${ODIR}/pd.ldepth | awk -v mu=$MEAN '($3>(2*mu))' | awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/pd.high_depth.bed

## keep sites covered >=15X in >=90% of samples
awk '($3 < 0.9)' ${ODIR}/pd.fraction.15x.depth | awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/pd.low_depth.bed

## exclude sites with GT call rate <95%
sed 1d ${ODIR}/pd.lmiss | awk '($6 > 0.05)' | awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/pd.missing.bed

## exclude sites failing HWE in controls
awk '($6 < 0.000001)' ${ODIR}/mgrb.hwe | awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/mgrb.hwe.bed
awk '($6 < 0.000001)' ${ODIR}/hapmap.hwe | awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/hapmap.hwe.bed

cat ${ODIR}/pd.low_depth.bed ${ODIR}/pd.high_depth.bed ${ODIR}/pd.missing.bed ${ODIR}/hapmap.hwe.bed ${ODIR}/mgrb.hwe.bed |\
sort -k1,1 -k2n,2 | uniq > ${ODIR}/pd.exclude.bed

wc -l ${ODIR}/pd.exclude.bed
