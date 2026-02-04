#!/bin/bash

## output variant table for filtering
BEDTOOLS=/data2/dina/resources/bedtools/bedtools
VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
SNPEFF=/data2/dina/resources/snpEff/SnpSift_4.3t/snpEff/
FASTA=/data2/dina/dbase/hg19/Homo_sapiens_assembly19.fasta

## pathogenic SNVs
CLINVAR=/data2/dina/ADPD/pd_files/clinvar/clinvar_pathogenic_snv_pd.bed

DIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/
ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/

## individual/variant filtered, biallelic only; annotated
## predicted non-euro mgrb samples excluded
VCF=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/3_filter/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.dbsnp150.no_pop_outliers.filt.annot.all.vcf.gz

## keep rsIDs for final annotation
zcat ${VCF} | grep -v "#" | cut -f 1-3 | sed 's/\t/--/' | LC_ALL=C sort -t $'\t' -k1,1 > ${ODIR}/rsids.all.sorted

## extract amino acid info
#${VCFTOOLS} --gzvcf ${VCF} --get-INFO GL --get-INFO ANN --get-INFO LOF --get-INFO NMD --stdout > ${ODIR}/jointcall.snpeff.txt

## exctract dbnsfp amino acid/protein predictions
#${BCFTOOLS} query -H -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%GL\t%dbNSFP_aaref\t%dbNSFP_aaalt\t%dbNSFP_aapos\t%dbNSFP_Interpro_domain\t%CSQ\n' \
#/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/3_filter/jointcall_dbnsfp.vcf.gz |cut -d'|' -f1,2 | tr '|' '\t' | cut -f 10 --complement |\
#awk '($11=="missense_variant")'

${VCFTOOLS} --gzvcf ${VCF} \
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

echo "total variants:"
sed 1d ${ODIR}/jointcall.txt | wc -l
echo "total variants MAF<1%:"
sed 1d  ${ODIR}/jointcall.txt | awk '(($8+$10+$12+$16)/($9+$11+$13+$17) < 0.01)' | wc -l

## clinvar pathogenic varaints in cases and controls:
${BEDTOOLS} intersect -u -f 1 -r -a ${VCF} -b ${CLINVAR} | cut -f 1-5,8 | cut -d';' -f 1-3 | grep -v "AC=0" | cut -f 3 | grep -v "\." > ${ODIR}/clinvar.pd.case.mgrb.rsids

grep -wf ${ODIR}/clinvar.pd.case.mgrb.rsids ${ODIR}/jointcall.txt |\
awk -v OFS='\t' 'BEGIN{print "CHROM","POS","REF","ALT","GENE","AC","AN","AC_cases","AN_cases","AC_mgrb","AN_mgrb",\
"AC_controls","AN_controls","AC_nfe_controls","AN_nfe_controls","AC_nfe_non_neuro","AN_nfe_non_neuro","AC_hex","AN_hex",\
"GESP","HE","CADD","PH","CG","FG","FD","VEP","rsID"};{print $0}' > ${ODIR}/clinvar.pathogenic.pd.case.mgrb.txt
