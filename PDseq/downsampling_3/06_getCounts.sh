#!/bin/bash

## output count table for association analysis

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
BEDTOOLS=/usr/local/bin/bedtools
BCFTOOLS=/usr/local/bin/bcftools

ODIR=/data2/dina/ADPD/PDSEQ/results/downsampling_3
DIR=/data2/dina/ADPD/PDSEQ/analysis/gatk_new/downsampling_3/vcfs

## filtered, annotated, cases VCF
VCF=${DIR}/pd_all.hc.snps.indels.pass.target.ss138.snpeff.vep.biallelic.cases.filt.hapmap.hex.gnomad.mgrb.vcf.gz

## keep rsIDs for final annotation
zcat ${VCF} | grep -v "#" | cut -f 1-3 | sed 's/\t/--/' | LC_ALL=C sort -t $'\t' -k1,1 > ${ODIR}/rsids.all.sorted

## extract INFO columns
## singletons: cases
${VCFTOOLS} --gzvcf ${VCF} --singletons --out ${ODIR}/QC/pd.cases

## autosomal snps only
awk '($3=="S")' ${ODIR}/QC/pd.cases.singletons | awk '($1!="X")' | awk '(length($4)<2)'|\
cut -f5 | sort | uniq -c | sed 's/^[ \t]*//' | sed 's/ /,/' > ${ODIR}/QC/pd.cases.singletons.counts

## amino acid info
## extract amino acid info (SnpEff)
${VCFTOOLS} --gzvcf ${VCF} --get-INFO GL --get-INFO ANN --get-INFO LOF --get-INFO NMD --stdout > ${ODIR}/cases.snpeff.txt

## cases VCF: add rsIDs, convert missing GT to 0 in order to sum ac/an
${VCFTOOLS} --gzvcf ${VCF} --max-missing 0.99 \
--get-INFO GL --get-INFO AC --get-INFO AN --get-INFO AC_hapmap --get-INFO AN_hapmap \
--get-INFO controls_AC_nfe --get-INFO controls_AN_nfe \
--get-INFO non_neuro_AC_nfe --get-INFO non_neuro_AN_nfe \
--get-INFO AC_mgrb --get-INFO AN_mgrb \
--get-INFO AC_hex --get-INFO AN_hex --get-INFO GESP --get-INFO HE \
--get-INFO CADD --get-INFO PH --get-INFO CG --get-INFO FG --get-INFO FD --get-INFO CSQ \
--stdout | sed 1d | cut -d'|' -f1,2 | tr '|' '\t' | cut -f25 --complement |\
sed 's/\t/--/' - | LC_ALL=C sort -t $'\t' -k1,1 | LC_ALL=C join -t $'\t' -o auto -e NA -j1 -a1 - ${ODIR}/rsids.all.sorted | sed 's/--/\t/' |\
awk -v OFS='\t' '$8=="?"{$8="0"}1' | awk -v OFS='\t' '$9=="?"{$9="0"}1' |\
awk -v OFS='\t' '$10=="?"{$10="0"}1' | awk -v OFS='\t' '$11=="?"{$11="0"}1' |\
awk -v OFS='\t' '$12=="?"{$12="0"}1' | awk -v OFS='\t' '$13=="?"{$13="0"}1' |\
awk -v OFS='\t' '$14=="?"{$14="0"}1' | awk -v OFS='\t' '$15=="?"{$15="0"}1' |\
awk -v OFS='\t' '$16=="?"{$16="0"}1' | awk -v OFS='\t' '$17=="?"{$17="0"}1' |\
awk -v OFS='\t' 'BEGIN{print "CHROM","POS","REF","ALT","GENE","AC_cases","AN_cases","AC_controls","AN_controls","AC_nfe_controls","AN_nfe_controls","AC_nfe_non_neuro","AN_nfe_non_neuro","AC_mgrb","AN_mgrb","AC_hex","AN_hex","GESP","HE","CADD","PH","CG","FG","FD","VEP","rsID"};{print $0}' > ${ODIR}/cases.txt

wc -l ${ODIR}/cases.txt




