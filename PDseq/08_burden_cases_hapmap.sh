#!/bin/bash

## get individual level GT for cases and HapMap controls
## NOTE: HapMap controls included related samples
## both cohorts (ie. cases and HapMap) must be in the same VCF

INPUT='all'

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
BEDTOOLS=/usr/local/bin/bedtools
BCFTOOLS=/usr/local/bin/bcftools
DATAMASH=/usr/local/bin/datamash

DIR=/data2/dina/ADPD/PDSEQ/results/all
IDIR=/data2/dina/ADPD/PDSEQ/analysis/gatk_new/vcfs
ODIR=/data2/dina/ADPD/PDSEQ/results/aggregation

mkdir -p ${ODIR}

## HWE pval < 1E-6 in mgrb and hapmap
HWE_BED=/data2/dina/ADPD/PDSEQ/results/all/mgrb_hapmap.hwe.exclude.bed

## cases + hapmap
VCF=${IDIR}/pd_all.hc.snps.indels.pass.norel.target.ss138.snpeff.vep.hex.gnomad.mgrb.dp_filt.biallelic.cases_hapmap.vcf.gz

## keep rsIDs for annotation
zcat ${VCF} | grep -v "#" | cut -f 1-3 | sed 's/\t/--/' | LC_ALL=C sort -t $'\t' -k1,1 > ${ODIR}/rsids.all.sorted

## get variant table from case/control VCF
intersectBed -header -a ${VCF} -b ${HWE_BED} -v |\
${VCFTOOLS} --vcf - --get-INFO GL --get-INFO AC --get-INFO AN --get-INFO AC_hapmap --get-INFO AN_hapmap \
--get-INFO non_neuro_AC_nfe --get-INFO non_neuro_AN_nfe \
--get-INFO AC_mgrb --get-INFO AN_mgrb \
--get-INFO AC_hex --get-INFO AN_hex --get-INFO GESP --get-INFO HE \
--get-INFO CADD --get-INFO PH --get-INFO CG --get-INFO FG --get-INFO FD --get-INFO CSQ \
--stdout | sed 1d | cut -d'|' -f1,2 | tr '|' '\t' | cut -f23 --complement |\
sed 's/\t/--/' - | LC_ALL=C sort -t $'\t' -k1,1 | LC_ALL=C join -t $'\t' -o auto -e NA -j1 -a1 - ${ODIR}/rsids.all.sorted | sed 's/--/\t/' |\
awk -v OFS='\t' '$8=="?"{$8="0"}1' | awk -v OFS='\t' '$9=="?"{$9="0"}1' |\
awk -v OFS='\t' '$10=="?"{$10="0"}1' | awk -v OFS='\t' '$11=="?"{$11="0"}1' |\
awk -v OFS='\t' '$12=="?"{$12="0"}1' | awk -v OFS='\t' '$13=="?"{$13="0"}1' |\
awk -v OFS='\t' '$14=="?"{$14="0"}1' | awk -v OFS='\t' '$15=="?"{$15="0"}1' |\
awk -v OFS='\t' 'BEGIN{print "CHROM","POS","REF","ALT","GL","AC_pdseq","AN_pdseq","AC_hapmap","AN_hapmap","AC_nfe","AN_nfe","AC_mgrb","AN_mgrb","AC_hex","AN_hex","GESP","HE","CADD","PH","CG","FG","FD","VEP","rsID"};{print $0}' > ${ODIR}/cases_hapmap.txt

## nonsynonymous, biallelic, autosomal SNPs MAF<1%
cat ${ODIR}/cases_hapmap.txt | grep "frameshift\|splice-\|splice_\|stop\|start" |\
grep -v "synonymous" |\
awk '(length($3)<2 && length($4)<2)' |\
awk '($1 != "X")' |\
awk '(($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15) <= 0.01)' |\
sort | uniq | cat <(head -n1 ${ODIR}/cases_hapmap.txt) - > ${ODIR}/variants.annot.filtered.${INPUT}.txt

awk -v OFS='\t' '{print $1,$2-1,$2}' ${ODIR}/variants.annot.filtered.${INPUT}.txt | sed 1d | sort -k1,1 -k2n,2 | uniq > ${ODIR}/variants.filt.bed

IN_BED=${ODIR}/variants.filt.bed

## get individual GT for variants of interest
${BEDTOOLS} intersect -header -f 1 -r -u -a ${VCF} -b ${IN_BED} | ${VCFTOOLS} --vcf - --extract-FORMAT-info GT --stdout > ${ODIR}/cases_hapmap.${INPUT}.gt

GT_FILE=${ODIR}/cases_hapmap.${INPUT}.gt
TOT=$(head -n1 ${GT_FILE} | cut -f 1-2 --complement | awk '{print NF}')

## samp_id,genotype
for i in $(seq 1 ${TOT}); do
    n=$((i+2))
    name=$(head -n1 ${GT_FILE} | cut -f ${n})
    sed 1d ${GT_FILE} | cut -f 1,2,${n} | grep -v "0/0" | grep -v "\./\." | awk -v name=$name '{print name "\t" $0}'
done | awk -v OFS='\t' '{print $2,$3,$1,$4}' > ${ODIR}/ind_burden.${INPUT}.txt

## add variant annotations
sed 's/\t/--/' ${ODIR}/ind_burden.${INPUT}.txt | LC_ALL=C sort -t $'\t' -k1,1 |\
LC_ALL=C join -t $'\t' -o auto -j1 -a1 - <(sed 1d ${ODIR}/variants.annot.filtered.${INPUT}.txt |\
sed 's/\t/--/' | LC_ALL=C sort -t $'\t' -k1,1) | sed 's/--/\t/' | sort -k3,3 | awk -v OFS='\t' '{print $3,$4,$0}' | cut -f5,6 --complement |\
awk -v OFS='\t' 'BEGIN{print "SAMPLE","GT","CHROM","POS","REF","ALT","GL","AC_pdseq","AN_pdseq","AC_hapmap","AN_hapmap","AC_nfe","AN_nfe","AC_mgrb","AN_mgrb","AC_hex","AN_hex","GESP","HE","CADD","PH","CG","FG","FD","VEP","rsID"};{print $0}' > ${ODIR}/cases_hapmap.${INPUT}.samp_ids.txt

##-----------------------------
## synonymous, biallelic, autosomal SNPs MAF<1%
cat ${ODIR}/cases_hapmap.txt | grep "synonymous" | grep -v "frameshift\|splice-\|splice_\|stop\|start" |\
awk '(length($3)<2 && length($4)<2)' |\
awk '($1 != "X")' |\
awk '(($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15) <= 0.01)' |\
sort | uniq | cat <(head -n1 ${ODIR}/cases_hapmap.txt) - > ${ODIR}/synon.annot.filtered.${INPUT}.txt

awk -v OFS='\t' '{print $1,$2-1,$2}' ${ODIR}/synon.annot.filtered.${INPUT}.txt | sed 1d | sort -k1,1 -k2n,2 | uniq > ${ODIR}/synon.filt.bed

## get individual GT for variants of interest
${BEDTOOLS} intersect -header -f 1 -r -u -a ${VCF} -b ${ODIR}/synon.filt.bed | ${VCFTOOLS} --vcf - --extract-FORMAT-info GT --stdout > ${ODIR}/synon.cases_hapmap.${INPUT}.gt

GT_FILE=${ODIR}/synon.cases_hapmap.${INPUT}.gt
TOT=$(head -n1 ${GT_FILE} | cut -f 1-2 --complement | awk '{print NF}')

## samp_id,genotype
for i in $(seq 1 ${TOT}); do
    n=$((i+2))
    name=$(head -n1 ${GT_FILE} | cut -f ${n})
    sed 1d ${GT_FILE} | cut -f 1,2,${n} | grep -v "0/0" | grep -v "\./\." | awk -v name=$name '{print name "\t" $0}'
done | awk -v OFS='\t' '{print $2,$3,$1,$4}' > ${ODIR}/synon.ind_burden.${INPUT}.txt

## add variant annotations
sed 's/\t/--/' ${ODIR}/synon.ind_burden.${INPUT}.txt | LC_ALL=C sort -t $'\t' -k1,1 |\
LC_ALL=C join -t $'\t' -o auto -j1 -a1 - <(sed 1d ${ODIR}/synon.annot.filtered.${INPUT}.txt |\
sed 's/\t/--/' | LC_ALL=C sort -t $'\t' -k1,1) | sed 's/--/\t/' | sort -k3,3 | awk -v OFS='\t' '{print $3,$4,$0}' | cut -f5,6 --complement |\
awk -v OFS='\t' 'BEGIN{print "SAMPLE","GT","CHROM","POS","REF","ALT","GL","AC_pdseq","AN_pdseq","AC_hapmap","AN_hapmap","AC_nfe","AN_nfe","AC_mgrb","AN_mgrb","AC_hex","AN_hex","GESP","HE","CADD","PH","CG","FG","FD","VEP","rsID"};{print $0}' > ${ODIR}/cases_hapmap.synonymous.samp_ids.${INPUT}.txt

ls -lh ${ODIR}/cases_hapmap.*txt
