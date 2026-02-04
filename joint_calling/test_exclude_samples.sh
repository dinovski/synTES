#!/bin/bash

## repeat burden test after excluding certain samples
BEDTOOLS=/data2/dina/resources/bedtools/bedtools
VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
SNPEFF=/data2/dina/resources/snpEff/SnpSift_4.3t/snpEff/
FASTA=/data2/dina/dbase/hg19/Homo_sapiens_assembly19.fasta

DIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/
#ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/test/
ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/test_exclude_all_asian

mkdir -p ${ODIR}

## individual/variant filtered, biallelic only; annotated
VCF=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/3_filter/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.dbsnp150.filt.annot.all.vcf.gz

## exclude samples with GT missingness >10%
#awk '($5>0.10)' /data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/3_filter/jc_filt.imiss | sed 1d | cut -f1 > ids_missingness

## NOTE: ZAAAA and ZAAAB are hapmap CEU used for QC
## ZAAAA is NA12878 / HG001 and ZAAAB is NA24385 / HG002

#grep -v -f ids_missingness ids_keep_filt > ids_keep_tmp

## exclude all possible non-european mgrb samples
grep -v -f mgrb_non_euro ids_keep_filt > ids_keep_filt_non_euro

## exclude asian+pca outliers
#grep -v -f mgrb_asian_exclude ids_keep_filt > ids_keep_tmp

## keep rsIDs for final annotation
$BCFTOOLS view --samples-file ids_keep_tmp ${VCF} | grep -v "#" | cut -f 1-3 | sed 's/\t/--/' | LC_ALL=C sort -t $'\t' -k1,1 > ${ODIR}/rsids.all.sorted

$BCFTOOLS view --samples-file ids_keep_tmp ${VCF} |\
${VCFTOOLS} --vcf - \
--get-INFO GL --get-INFO AC --get-INFO AN \
--get-INFO AC_cases --get-INFO AN_cases \
--get-INFO AC_mgrb --get-INFO AN_mgrb \
--get-INFO AC_hapmap --get-INFO AN_hapmap \
--get-INFO controls_AC_nfe --get-INFO controls_AN_nfe \
--get-INFO non_neuro_AC_nfe --get-INFO non_neuro_AN_nfe \
--get-INFO AC_hex --get-INFO AN_hex --get-INFO GESP --get-INFO HE \
--get-INFO CADD --get-INFO PH --get-INFO CG --get-INFO FG --get-INFO FD --get-INFO REVEL_SCORE \
--get-INFO CSQ --stdout | sed 1d | cut -d'|' -f1,2 | tr '|' '\t' | cut -f28 --complement |\
sed 's/\t/--/' - | LC_ALL=C sort -t $'\t' -k1,1 |\
LC_ALL=C join -t $'\t' -o auto -e NA -j1 -a1 - ${ODIR}/rsids.all.sorted | sed 's/--/\t/' |\
awk -v OFS='\t' '$6=="?"{$6="0"}1' | awk -v OFS='\t' '$7=="?"{$7="0"}1' |\
awk -v OFS='\t' '$8=="?"{$8="0"}1' | awk -v OFS='\t' '$9=="?"{$9="0"}1' |\
awk -v OFS='\t' '$10=="?"{$10="0"}1' | awk -v OFS='\t' '$11=="?"{$11="0"}1' |\
awk -v OFS='\t' '$12=="?"{$12="0"}1' | awk -v OFS='\t' '$13=="?"{$13="0"}1' |\
awk -v OFS='\t' '$14=="?"{$14="0"}1' | awk -v OFS='\t' '$15=="?"{$15="0"}1' |\
awk -v OFS='\t' '$16=="?"{$16="0"}1' | awk -v OFS='\t' '$17=="?"{$17="0"}1' |\
awk -v OFS='\t' '$18=="?"{$18="0"}1' | awk -v OFS='\t' '$19=="?"{$19="0"}1' |\
awk -v OFS='\t' 'BEGIN{print "CHROM","POS","REF","ALT","GENE","AC","AN","AC_cases","AN_cases","AC_mgrb","AN_mgrb",\
"AC_controls","AN_controls","AC_nfe_controls","AN_nfe_controls","AC_nfe_non_neuro","AN_nfe_non_neuro","AC_hex","AN_hex",\
"GESP","HE","CADD","PH","CG","FG","FD","REVEL","VEP","rsID"};{print $0}' > ${ODIR}/jointcall.txt

FILE=${ODIR}/jointcall.txt
max_maf=0.01

##-----------
## nonsynonymous
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 && $10 > 0)' |\
awk -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '$26 ~ "frameshift|missense|splice_|stop|start|NMD"' | grep -v "synonymous" |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/nonsynonymous.bed

${BCFTOOLS} view ${VCF} --samples-file ids_keep_tmp -T ${ODIR}/nonsynonymous.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%GL[\t%GT]\n' - |\
sed 's/0\/0/0/g' | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' |\
sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${ODIR}/nonsynon.GT.tmp

# output clean header and recode genotypes
${BCFTOOLS} view ${VCF} --samples-file ids_keep_tmp |\
${BCFTOOLS} query -l - | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "ID", "REF", "ALT", "GENE", $0}' |\
cat - ${ODIR}/nonsynon.GT.tmp | awk -v OFS='\t' '{print $1":"$2":"$4":"$5,$0}' | cut -f 1,7- > ${ODIR}/nonsynon.GT

##-----------
## synonymous (VEP)
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 && $10 > 0)' |\
awk -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '$26 == "synonymous_variant"' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${ODIR}/synonymous.bed

${BCFTOOLS} view ${VCF} -T ${ODIR}/synonymous.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%GL[\t%GT]\n' - |\
sed 's/0\/0/0/g' | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' |\
sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${ODIR}/synon.GT.tmp

${BCFTOOLS} query -l ${VCF} | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "ID", "REF", "ALT", "GENE", $0}' |\
cat - ${ODIR}/synon.GT.tmp | awk -v OFS='\t' '{print $1":"$2":"$4":"$5,$0}' | cut -f 1,7- > ${ODIR}/synon.GT

rm -rf ids_keep_tmp
