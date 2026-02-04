#!/bin/bash

## output total counts in cases and MGRB for autosomal SNPs with AC=1|2|3 in cases + controls
## synonymous and missense variants, strictly based on VEP classification
## includes homozygous alt

BCFTOOLS=/data2/dina/resources/bcftools/bcftools

ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/QC

## individual/variant filtered, biallelic only; annotated
VCF=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/3_filter/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.filt.annot.all.vcf.gz

## same variants as jointcall.txt but includes gnomAD non-neuro NFE only
IN_FILE=/data2/dina/ADPD/PDSEQ/joint_calling/results/ind_gt/jointcall.non-neuro.txt

head -n1 $IN_FILE | datamash transpose | cat -n -

## output individual genotypes for qualifying variants
## NOTE: $6 includes hapmap control allele counts
##----------------
## synonymous
#grep "synonymous" | grep -v "NMD\|frameshift\|missense\|splice-\|splice_\|stop\|start\|intron" |\
awk '($1 != "X")' ${IN_FILE} | awk '(length($3)<2 && length($4)<2)' | awk '(($8+$10) == 1)' |\
awk '($25 == "synonymous_variant")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' > ${ODIR}/synon.singletons.bed

awk '($1 != "X")' ${IN_FILE} | awk '(length($3)<2 && length($4)<2)' | awk '(($8+$10) == 2)' |\
awk '($25 == "synonymous_variant")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' > ${ODIR}/synon.doubletons.bed

awk '($1 != "X")' ${IN_FILE} | awk '(length($3)<2 && length($4)<2)' | awk '(($8+$10) == 3)' |\
awk '($25 == "synonymous_variant")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' > ${ODIR}/synon.tripletons.bed

## counts
${BCFTOOLS} view --samples-file ids_cases_filt -T ${ODIR}/synon.singletons.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS[\t%GT]\n' | sed 's/0\/0/0/g' | sed 's/1\/0/1/g' |\
sed 's/0\/1/1/g' | sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${ODIR}/cases.synon.singleton.counts

${BCFTOOLS} view --samples-file ids_mgrb_phase2_filt -T ${ODIR}/synon.singletons.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS[\t%GT]\n' | sed 's/0\/0/0/g' | sed 's/1\/0/1/g' |\
sed 's/0\/1/1/g' | sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${ODIR}/mgrb.synon.singleton.counts

${BCFTOOLS} view --samples-file ids_cases_filt -T ${ODIR}/synon.doubletons.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS[\t%GT]\n' | sed 's/0\/0/0/g' | sed 's/1\/0/1/g' |\
sed 's/0\/1/1/g' | sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${ODIR}/cases.synon.doubleton.counts

${BCFTOOLS} view --samples-file ids_mgrb_phase2_filt -T ${ODIR}/synon.doubletons.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS[\t%GT]\n' | sed 's/0\/0/0/g' | sed 's/1\/0/1/g' |\
sed 's/0\/1/1/g' | sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${ODIR}/mgrb.synon.doubleton.counts

${BCFTOOLS} view --samples-file ids_cases_filt -T ${ODIR}/synon.tripletons.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS[\t%GT]\n' | sed 's/0\/0/0/g' | sed 's/1\/0/1/g' |\
sed 's/0\/1/1/g' | sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${ODIR}/cases.synon.tripleton.counts

${BCFTOOLS} view --samples-file ids_mgrb_phase2_filt -T ${ODIR}/synon.tripletons.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS[\t%GT]\n' | sed 's/0\/0/0/g' | sed 's/1\/0/1/g' |\
sed 's/0\/1/1/g' | sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${ODIR}/mgrb.synon.tripleton.counts

##----------------
## missense
awk '($1 != "X")' ${IN_FILE} | awk '(length($3)<2 && length($4)<2)' | awk '(($8+$10) == 1)' |\
awk '($25 == "missense_variant")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/nonsynon.singletons.bed

awk '($1 != "X")' ${IN_FILE} | awk '(length($3)<2 && length($4)<2)' | awk '(($8+$10) == 2)' |\
awk '($25 == "missense_variant")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/nonsynon.doubletons.bed

awk '($1 != "X")' ${IN_FILE} | awk '(length($3)<2 && length($4)<2)' | awk '(($8+$10) == 3)' |\
awk '($25 == "missense_variant")' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/nonsynon.tripletons.bed

## counts
${BCFTOOLS} view --samples-file ids_cases_filt -T ${ODIR}/nonsynon.singletons.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS[\t%GT]\n' | sed 's/0\/0/0/g' | sed 's/1\/0/1/g' |\
sed 's/0\/1/1/g' | sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${ODIR}/cases.nonsynon.singleton.counts

${BCFTOOLS} view --samples-file ids_mgrb_phase2_filt -T ${ODIR}/nonsynon.singletons.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS[\t%GT]\n' | sed 's/0\/0/0/g' | sed 's/1\/0/1/g' |\
sed 's/0\/1/1/g' | sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${ODIR}/mgrb.nonsynon.singleton.counts

${BCFTOOLS} view --samples-file ids_cases_filt -T ${ODIR}/nonsynon.doubletons.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS[\t%GT]\n' | sed 's/0\/0/0/g' | sed 's/1\/0/1/g' |\
sed 's/0\/1/1/g' | sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${ODIR}/cases.nonsynon.doubleton.counts

${BCFTOOLS} view --samples-file ids_mgrb_phase2_filt -T ${ODIR}/nonsynon.doubletons.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS[\t%GT]\n' | sed 's/0\/0/0/g' | sed 's/1\/0/1/g' |\
sed 's/0\/1/1/g' | sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${ODIR}/mgrb.nonsynon.doubleton.counts

${BCFTOOLS} view --samples-file ids_cases_filt -T ${ODIR}/nonsynon.tripletons.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS[\t%GT]\n' | sed 's/0\/0/0/g' | sed 's/1\/0/1/g' |\
sed 's/0\/1/1/g' | sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${ODIR}/cases.nonsynon.tripleton.counts

${BCFTOOLS} view --samples-file ids_mgrb_phase2_filt -T ${ODIR}/nonsynon.tripletons.bed ${VCF} |\
${BCFTOOLS} query -f '%CHROM\t%POS[\t%GT]\n' | sed 's/0\/0/0/g' | sed 's/1\/0/1/g' |\
sed 's/0\/1/1/g' | sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${ODIR}/mgrb.nonsynon.tripleton.counts

## compare distribution in cases v. controls
## varDist_test.R
