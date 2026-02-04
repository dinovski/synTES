#!/bin/bash

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq

DIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/3_filter/
ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/QC

mkdir -p ${ODIR}

## individual/variant filtered, biallelic only
## cases, hapmap, mgrb
VCF=${DIR}/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.filt.annot.all.vcf.gz

CASE_VCF=${DIR}/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.filt.annot.cases.vcf.gz
MGRB_VCF=${DIR}/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.filt.annot.mgrb_phase2.vcf.gz

## output singletons and private doubletons
$VCFTOOLS --gzvcf $VCF --singletons --stdout | sed 1d | awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/all.singletons.bed

min_ac=1

## expect higher Ts/Tv in known SNPs v. novel SNPs
echo "all ts/tv all:$(${BCFTOOLS} view --types snps ${VCF} --min-ac=${min_ac} | ${BCFTOOLS} stats | grep TSTV | grep -v "#" | cut -f5)"
echo "all ts/tv known:$(${BCFTOOLS} view --known --types snps --min-ac=${min_ac} ${VCF} | ${BCFTOOLS} stats | grep TSTV | grep -v "#" | cut -f5)"
echo "all ts/tv novel:$(${BCFTOOLS} view --novel --types snps --min-ac=${min_ac} ${VCF} | ${BCFTOOLS} stats | grep TSTV | grep -v "#" | cut -f5)"

echo "cases ts/tv all:$(${BCFTOOLS} view --types snps --min-ac=${min_ac} ${CASE_VCF} | ${BCFTOOLS} stats | grep TSTV | grep -v "#" | cut -f5)"
echo "cases ts/tv known:$(${BCFTOOLS} view --known --types snps --min-ac=${min_ac} ${CASE_VCF} | ${BCFTOOLS} stats | grep TSTV | grep -v "#" | cut -f5)"
echo "cases ts/tv novel:$(${BCFTOOLS} view --novel --types snps --min-ac=${min_ac} ${CASE_VCF} | ${BCFTOOLS} stats | grep TSTV | grep -v "#" | cut -f5)"

echo "mgrb ts/tv all:$(${BCFTOOLS} view --types snps --min-ac=${min_ac} ${MGRB_VCF} | ${BCFTOOLS} stats | grep TSTV | grep -v "#" | cut -f5)"
echo "mgrb ts/tv known:$(${BCFTOOLS} view --known --types snps --min-ac=${min_ac} ${MGRB_VCF} | ${BCFTOOLS} stats | grep TSTV | grep -v "#" | cut -f5)"
echo "mgrb ts/tv novel:$(${BCFTOOLS} view --novel --types snps --min-ac=${min_ac} ${MGRB_VCF} | ${BCFTOOLS} stats | grep TSTV | grep -v "#" | cut -f5)"

## synonymous v. nonsynonymous
#${BCFTOOLS} view --types snps $VCF -T ^${ODIR}/all.singletons.bed |\
${BCFTOOLS} view --types snps $VCF --min-ac=${min_ac} |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%CSQ\n' - |sed 1d | cut -d'|' -f1,2 | tr '|' '\t' |\
grep "frameshift\|missense\|splice-\|splice_\|stop\|start" | grep -wv "synonymous_variant" |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/nonsynonymous_all.bed

#${BCFTOOLS} view --types snps $VCF -T ^${ODIR}/all.singletons.bed |\
${BCFTOOLS} view --types snps $VCF --min-ac=${min_ac} |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%CSQ\n' - |sed 1d | cut -d'|' -f1,2 | tr '|' '\t' |\
grep -w "synonymous_variant" | egrep -v "splice|NMD" |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/synonymous_all.bed

NS_BED=${ODIR}/nonsynonymous_all.bed
S_BED=${ODIR}/synonymous_all.bed

echo "all nonsynonymous:$(${BCFTOOLS} view -T ${NS_BED} --types snps $VCF | ${BCFTOOLS} stats | grep TSTV | grep -v "#" | cut -f5)"
echo "all synonymous:$(${BCFTOOLS} view -T ${S_BED} --types snps --min-ac=${min_ac} $VCF | ${BCFTOOLS} stats | grep TSTV | grep -v "#" | cut -f5)"

echo "cases nonsynonymous:$(${BCFTOOLS} view -T ${NS_BED} --types snps $CASE_VCF | ${BCFTOOLS} stats | grep TSTV | grep -v "#" | cut -f5)"
echo "cases synonymous:$(${BCFTOOLS} view -T ${S_BED} --types snps --min-ac=${min_ac} $CASE_VCF | ${BCFTOOLS} stats | grep TSTV | grep -v "#" | cut -f5)"

echo "mgrb nonsynon:$(${BCFTOOLS} view -T ${NS_BED} --types snps $MGRB_VCF | ${BCFTOOLS} stats | grep TSTV | grep -v "#" | cut -f5)"
echo "mgrb synon:$(${BCFTOOLS} view -T ${S_BED} --types snps --min-ac=${min_ac} $MGRB_VCF | ${BCFTOOLS} stats | grep TSTV | grep -v "#" | cut -f5)"

