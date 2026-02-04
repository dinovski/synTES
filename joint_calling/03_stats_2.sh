#!/bin/bash

## output variants for comparison of SNV distribution between cases and controls

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq

IDIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/QC/
DIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/3_filter/

## individual/variant filtered, biallelic only: cases, hapmap, mgrb
VCF=${DIR}/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.dbsnp150.no_pop_outliers.filt.annot.all.vcf.gz

CASE_VCF=${DIR}/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.dbsnp150.no_pop_outliers.filt.annot.cases.vcf.gz
MGRB_VCF=${DIR}/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.dbsnp150.no_pop_outliers.filt.annot.mgrb_phase2.vcf.gz

## exclude hapmap controls from output
awk '$1 !~ /^NA/' ids_keep_filt_non_euro > ids_keep_filt_cases_mgrb
ids_keep=ids_keep_filt_cases_mgrb

## no singletons
#ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/QC/all
#ALL_BED=${IDIR}/no_single_all.bed
#NS_BED=${IDIR}/nonsynonymous_all.bed
#M_BED=${IDIR}/missense_all.bed
#S_BED=${IDIR}/synonymous_all.bed
#B_BED=${IDIR}/benign_all.bed
#LOW_BED=${IDIR}/vep_low_all.bed
#HIGH_BED=${IDIR}/vep_high_all.bed
#D_BED=${IDIR}/damaging_all.bed
#wc -l ${IDIR}/*all.bed

## shared autosomal SNVs (AC>0 in both cases and controls)
ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/QC/shared
ALL_BED=${IDIR}/joint_shared.bed
NS_BED=${IDIR}/nonsynonymous_shared.bed
M_BED=${IDIR}/missense_shared.bed
S_BED=${IDIR}/synonymous_shared.bed
LOW_BED=${IDIR}/vep_low_shared.bed
HIGH_BED=${IDIR}/vep_high_shared.bed
B_BED=${IDIR}/benign_shared.bed
D_BED=${IDIR}/damaging_shared.bed
wc -l ${IDIR}/*shared.bed

mkdir -p ${ODIR}

##------------------
## site level stats
#${BCFTOOLS} view --types snps --min-ac=${min_ac} ${VCF} | ${BCFTOOLS} stats - > ${ODIR}/joint.site.stats
#${BCFTOOLS} view --types snps --min-ac=${min_ac} ${CASE_VCF} | ${BCFTOOLS} stats - > ${ODIR}/cases.site.stats
#${BCFTOOLS} view --types snps --min-ac=${min_ac} ${MGRB_VCF} | ${BCFTOOLS} stats - > ${ODIR}/mgrb.site.stats

##------------------
## individual level stats

## output all qualifying SNVs
${BCFTOOLS} view --samples-file ${ids_keep} -T ${ALL_BED} ${VCF} | ${BCFTOOLS} stats -s - - > ${ODIR}/joint.stats

## output singletons only
${BCFTOOLS} view --samples-file ${ids_keep} -T ${IDIR}/joint_singletons.bed ${VCF} | ${BCFTOOLS} stats -s - - |\
grep "PSC" | grep -v "#" | cut -f 3- |\
awk -v OFS='\t' 'BEGIN{print "sample", "nRefHom", "nNonRefHom", "nHets", "nTransitions", "nTransversions",\
"nIndels", "average_depth", "nSingletons", "nHapRef", "nHapAlt", "nMissing"}; {print $0}' > ${ODIR}/joint.psc.singleton.stats.txt

## joint: cases, mgrb (&hapmap)
## sample metrics
grep "PSC" ${ODIR}/joint.stats | grep -v "#" | cut -f 3- |\
awk -v OFS='\t' 'BEGIN{print "sample", "nRefHom", "nNonRefHom", "nHets", "nTransitions", "nTransversions",\
"nIndels", "average_depth", "nSingletons", "nHapRef", "nHapAlt", "nMissing"}; {print $0}' > ${ODIR}/joint.psc.stats.txt

## site metrics
## AF
grep -w "AF" ${ODIR}/joint.stats | grep -v "#" | cut -f 3-6 |\
awk -v OFS='\t' 'BEGIN{print "AF", "nSNPs", "nTransitions", "nTransversions"}; {print $0}' > ${ODIR}/joint.af.stats.txt

## quality
grep -w "QUAL" ${ODIR}/joint.stats | grep -v "#" | cut -f 3-6 |\
awk -v OFS='\t' 'BEGIN{print "QUAL", "nSNPs", "nTransitions", "nTransversions"}; {print $0}' > ${ODIR}/joint.qual.stats.txt

## depth
grep -w "DP" ${ODIR}/joint.stats | grep -v "#" | cut -f 3-7 |\
awk -v OFS='\t' 'BEGIN{print "bin", "nGT", "fractionGT", "nSites", "fractionSites"}; {print $0}' > ${ODIR}/joint.dp.stats.txt

## sample, total variants, depth, n_missing
#awk -v OFS='\t' '{print $1,$2+$3+$4,$8,$12}' ${ODIR}/joint.psc.stats.txt | sort -k2n,2

##-------------------------------
## output per sample site depth and qual scores: all QC filtered variants, no singletons/private doubletons
${BCFTOOLS} query -l ${VCF} | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "GENE", $0}' > ${ODIR}/head.tmp

${BCFTOOLS} view --types snps $VCF |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%GL[\t%DP]\n' - | cat ${ODIR}/head.tmp - > ${ODIR}/joint.gdepth

${BCFTOOLS} view --types snps $VCF |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%GL[\t%QUAL]\n' - | cat ${ODIR}/head.tmp - > ${ODIR}/joint.qual

##-------------------------
## stats by functional classification
## nonsynonymous
${BCFTOOLS} view --types snps --samples-file ${ids_keep} -T ${NS_BED} ${VCF} | ${BCFTOOLS} stats -s - - |\
grep "PSC" | grep -v "#" | cut -f 3- |\
awk -v OFS='\t' 'BEGIN{print "sample", "nRefHom", "nNonRefHom", "nHets", "nTransitions", "nTransversions",\
"nIndels", "average_depth", "nSingletons", "nHapRef", "nHapAlt", "nMissing"}; {print $0}' > ${ODIR}/joint.psc.stats.nonsynon.txt

## missense
${BCFTOOLS} view --types snps --samples-file ${ids_keep} -T ${M_BED} ${VCF} | ${BCFTOOLS} stats -s - - |\
grep "PSC" | grep -v "#" | cut -f 3- |\
awk -v OFS='\t' 'BEGIN{print "sample", "nRefHom", "nNonRefHom", "nHets", "nTransitions", "nTransversions",\
"nIndels", "average_depth", "nSingletons", "nHapRef", "nHapAlt", "nMissing"}; {print $0}' > ${ODIR}/joint.psc.stats.missense.txt

## synonymous
${BCFTOOLS} view --types snps --samples-file ${ids_keep} -T ${S_BED} ${VCF} | ${BCFTOOLS} stats -s - - |\
grep "PSC" | grep -v "#" | cut -f 3- |\
awk -v OFS='\t' 'BEGIN{print "sample", "nRefHom", "nNonRefHom", "nHets", "nTransitions", "nTransversions",\
"nIndels", "average_depth", "nSingletons", "nHapRef", "nHapAlt", "nMissing"}; {print $0}' > ${ODIR}/joint.psc.stats.synon.txt

## benign
${BCFTOOLS} view --types snps --samples-file ${ids_keep} -T ${B_BED} ${VCF} | ${BCFTOOLS} stats -s - - |\
grep "PSC" | grep -v "#" | cut -f 3- |\
awk -v OFS='\t' 'BEGIN{print "sample", "nRefHom", "nNonRefHom", "nHets", "nTransitions", "nTransversions",\
"nIndels", "average_depth", "nSingletons", "nHapRef", "nHapAlt", "nMissing"}; {print $0}' > ${ODIR}/joint.psc.stats.benign.txt

## VEP LOW
${BCFTOOLS} view --types snps --samples-file ${ids_keep} -T ${LOW_BED} ${VCF} | ${BCFTOOLS} stats -s - - |\
grep "PSC" | grep -v "#" | cut -f 3- |\
awk -v OFS='\t' 'BEGIN{print "sample", "nRefHom", "nNonRefHom", "nHets", "nTransitions", "nTransversions",\
"nIndels", "average_depth", "nSingletons", "nHapRef", "nHapAlt", "nMissing"}; {print $0}' > ${ODIR}/joint.psc.stats.vep_low.txt

## VEP HIGH
${BCFTOOLS} view --types snps --samples-file ${ids_keep} -T ${HIGH_BED} ${VCF} | ${BCFTOOLS} stats -s - - |\
grep "PSC" | grep -v "#" | cut -f 3- |\
awk -v OFS='\t' 'BEGIN{print "sample", "nRefHom", "nNonRefHom", "nHets", "nTransitions", "nTransversions",\
"nIndels", "average_depth", "nSingletons", "nHapRef", "nHapAlt", "nMissing"}; {print $0}' > ${ODIR}/joint.psc.stats.vep_high.txt

## damaging
${BCFTOOLS} view --types snps --samples-file ${ids_keep} -T ${D_BED} ${VCF} | ${BCFTOOLS} stats -s - - |\
grep "PSC" | grep -v "#" | cut -f 3- |\
awk -v OFS='\t' 'BEGIN{print "sample", "nRefHom", "nNonRefHom", "nHets", "nTransitions", "nTransversions",\
"nIndels", "average_depth", "nSingletons", "nHapRef", "nHapAlt", "nMissing"}; {print $0}' > ${ODIR}/joint.psc.stats.damaging.txt

ls -lh ${ODIR}/joint.psc*txt

##----------------------
## cases or MGRB only
##----------------------
#${BCFTOOLS} view --types snps --min-ac=${min_ac} ${CASE_VCF} | ${BCFTOOLS} stats -s - - > ${ODIR}/cases.stats
#${BCFTOOLS} view --types snps --min-ac=${min_ac} ${MGRB_VCF} | ${BCFTOOLS} stats -s - - > ${ODIR}/mgrb.stats

##------
## cases
## AF
#grep -w "AF" ${ODIR}/cases.stats | grep -v "#" | cut -f 3-6 |\
#awk -v OFS='\t' 'BEGIN{print "AF", "nSNPs", "nTransitions", "nTransversions"}; {print $0}' > ${ODIR}/cases.af.stats.txt

## quality
#grep -w "QUAL" ${ODIR}/cases.stats | grep -v "#" | cut -f 3-6 |\
#awk -v OFS='\t' 'BEGIN{print "QUAL", "nSNPs", "nTransitions", "nTransversions"}; {print $0}' > ${ODIR}/cases.qual.stats.txt

## depth
#grep -w "DP" ${ODIR}/cases.stats | grep -v "#" | cut -f 3-7 |\
#awk -v OFS='\t' 'BEGIN{print "bin", "nGT", "fractionGT", "nSites", "fractionSites"}; {print $0}' > ${ODIR}/cases.dp.stats.txt

##------
## mgrb
## AF
#grep -w "AF" ${ODIR}/mgrb.stats | grep -v "#" | cut -f 3-6 |\
#awk -v OFS='\t' 'BEGIN{print "AF", "nSNPs", "nTransitions", "nTransversions"}; {print $0}' > ${ODIR}/mgrb.af.stats.txt

## quality
#grep -w "QUAL" ${ODIR}/mgrb.stats | grep -v "#" | cut -f 3-6 |\
#awk -v OFS='\t' 'BEGIN{print "QUAL", "nSNPs", "nTransitions", "nTransversions"}; {print $0}' > ${ODIR}/mgrb.qual.stats.txt

## depth
#grep -w "DP" ${ODIR}/mgrb.stats | grep -v "#" | cut -f 3-7 |\
#awk -v OFS='\t' 'BEGIN{print "bin", "nGT", "fractionGT", "nSites", "fractionSites"}; {print $0}' > ${ODIR}/mgrb.dp.stats.txt


## plinkseq: not maintained; just for comparison
#${BCFTOOLS} view --types snps --min-ac=1 ${VCF} | cat - | sed 's/VCFv4\.2/VCFv4\.1/' |\
#${PSEQ} - i-stats > ${ODIR}/joint.pseq.istats.txt

#${BCFTOOLS} view --types snps --min-ac=1 ${VCF} | cat - | sed 's/VCFv4\.2/VCFv4\.1/' |\
#${PSEQ} - i-stats > ${ODIR}/joint.pseq.vstats.txt

##---------------
#ts/tv ratio as a function of alternative allele count; biallelic snps only
#${VCFTOOLS} --gzvcf ${VCF} --TsTv-summary --out ${ODIR}/all
#${VCFTOOLS} --gzvcf ${VCF} --TsTv-by-count --out ${ODIR}/all
#ts/tv ratio as a function of snp quality threshold; biallelic snps only
#${VCFTOOLS} --gzvcf ${VCF} --TsTv-by-qual --out ${ODIR}/all
#${VCFTOOLS} --gzvcf ${VCF} --FILTER-summary --out ${ODIR}/all

## known snps in CpG v. non-CpG (shouldnt be any in target region)
#CPG_BED=/data2/dina/ADPD/pd_files/cpgIslands.bed
#zcat $VCF | awk '($3 != ".")' | ${BCFTOOLS} view - -T ${CPG_BED} | grep -v "#" | wc -l
#zcat $VCF | ${BCFTOOLS} view - -T ${CPG_BED} | grep -v "#" | wc -l



