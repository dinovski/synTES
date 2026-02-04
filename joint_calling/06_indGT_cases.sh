#!/bin/bash

## get individual-level GT for filtered variants MAF < 5%: cases
## autosomal SNPs only

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
BEDTOOLS=/usr/local/bin/bedtools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
DATAMASH=/usr/local/bin/datamash

## pathogenic SNVs with no conflicting interpretations (PD only or AD+PD)
CLINVAR=/data2/dina/ADPD/pd_files/clinvar/clinvar_pathogenic_snv_pd.bed

INFO_FILE=pdseq_sample_info_all.txt
## remove mac carriage return
#sed -i 's/\r//g' ${INFO_FILE}

DIR=/data2/dina/ADPD/PDSEQ/joint_calling/results
ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/ind_gt

## case VCF
VCF=${DIR}/VCFs/3_filter/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.dbsnp150.no_pop_outliers.filt.annot.cases.vcf.gz

COUNT_FILE=${DIR}/jointcall.txt

mkdir -p ${ODIR}

## select either NFE 'controls' or NFE 'non-neuro'
GNOMAD="non-neuro"

if [[ $GNOMAD == "non-neuro" ]];then
    cat ${COUNT_FILE} | cut -f-13,16- > ${ODIR}/jointcall.${GNOMAD}.txt
    cat ${COUNT_FILE} | cut -f-13,16- | head -n1 > ${ODIR}/jointcall.${GNOMAD}.header
elif [[ $GNOMAD == "controls" ]];then
    cat ${COUNT_FILE} | cut -f-15,18- > ${ODIR}/jointcall.${GNOMAD}.txt
    cat ${COUNT_FILE} | cut -f-15,18- | head -n1 > ${ODIR}/jointcall.${GNOMAD}.header
else
    echo "incorrect gnomad subset"
fi

IN_FILE=${ODIR}/jointcall.${GNOMAD}.txt

## all quality filtered autosomal SNPs
## awk '($8 > 0 && $10 > 0 || $8 > 1 || $10 > 1)' |\
awk '($1 != "X")' ${IN_FILE} | awk '(length($3)<2 && length($4)<2)' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sed 1d | sort -k1,1 -k2n,2 > ${ODIR}/variants.annot.filtered.bed

IN_BED=${ODIR}/variants.annot.filtered.bed

## clinical variants
${BEDTOOLS} intersect -u -f 1 -r -a ${VCF} -b ${CLINVAR} | cut -f 1-5,8 | cut -d';' -f 1-3 | grep -v "AC=0" > ${ODIR}/jointcall.clinvar_pathogenic.txt
echo "total known pathogenic variants: $(${BEDTOOLS} intersect -f 1 -r -u -a ${VCF} -b ${CLINVAR} | grep -v "AC=0" | wc -l)"

## get individual genotypes for filtered variant list
${BCFTOOLS} view -T ${IN_BED} ${VCF} |\
${VCFTOOLS} --vcf - --extract-FORMAT-info GT --stdout > ${ODIR}/cases.gt

GT_FILE=${ODIR}/cases.gt
TOT=$(head -n1 ${GT_FILE} | cut -f 1-2 --complement | awk '{print NF}')

## samp_id,genotype all variants
for i in $(seq 1 ${TOT}); do
    n=$((i+2))
    name=$(head -n1 ${GT_FILE} | cut -f ${n})
    sed 1d ${GT_FILE} | cut -f 1,2,${n} | awk -v name=$name '{print name "\t" $0}'
done | awk -v OFS='\t' '{print $2,$3,$1,$4}' > ${ODIR}/cases_gt.txt

## tot_variants,samp_id
cut -f3 ${ODIR}/cases_gt.txt | sort | uniq -c | sed -e 's/^[ \t]*//' | sed 's/ /,/' > ${ODIR}/tot_cases_counts.txt

## add cohort info
grep -v "0/0" ${ODIR}/cases_gt.txt | grep -v "\./\." |\
LC_ALL=C sort -t $'\t' -k3,3 | LC_ALL=C join -t $'\t' -o auto -a1 -1 3 -2 1 - \
<(sed 1d ${INFO_FILE} | LC_ALL=C sort -t $'\t' -k1,1) |\
awk -v OFS='\t' '{print $2,$3,$1,$4,$5,$6,$7,$8,$9,$10}' > ${ODIR}/cases_gt.cohort.txt

## add variant annotations
## all variants MAF<=10% in cases and MGRB (for SFS plot)
sed 's/\t/--/' ${ODIR}/cases_gt.cohort.txt | LC_ALL=C sort -t $'\t' -k1,1 |\
LC_ALL=C join -t $'\t' -o auto -j1 -a1 - <(sed 1d ${IN_FILE} |\
sed 's/\t/--/' | LC_ALL=C sort -t $'\t' -k1,1) | sed 's/--/\t/' | sort -k3,3 |\
awk -v OFS='\t' '{print $3,$4,$5,$6,$7,$8,$9,$10,$0}' | cut -f 11-18 --complement |\
awk '($16+$18)/($17+$19) <= 0.10' |\
awk -v OFS='\t' 'BEGIN{print "SAMPLE","GT","COHORT","Dx","AGE","SEX","SOURCE","SEQ_ROUND",\
"CHROM","POS","REF","ALT","GENE","AC","AN","AC_cases","AN_cases","AC_mgrb","AN_mgrb",\
"AC_hapmap","AN_hapmap","AC_nfe","AN_nfe","AC_hex","AN_hex",\
"GESP","HE","CADD","PH","CG","FG","FD","REVEL","VEP","rsID"};{print $0}' > ${ODIR}/cases.all.samp_ids.txt

## nonsynonymous variants MAF<1%
awk '($34 ~ "frameshift|inframe_insertion|inframe_deletion|missense|splice_|stop_gained|stop_lost|start_lost|NMD")'
${ODIR}/cases.all.samp_ids.txt |\
awk '($16+$18+$20+$22)/($17+$19+$21+$23) <= 0.01' |\
grep -v "synonymous" | cat <(head -n1 ${ODIR}/cases.all.samp_ids.txt) - > ${ODIR}/cases.nonsynonymous.samp_ids.txt

## synonymous variants MAF<1%
awk '($34 == "synonymous_variant")' ${ODIR}/cases.all.samp_ids.txt |\
awk '($16+$18+$20+$22)/($17+$19+$21+$23) <= 0.01' |\
cat <(head -n1 ${ODIR}/cases.all.samp_ids.txt) - > ${ODIR}/cases.synonymous.samp_ids.txt

echo "private NS variants for sanger validation in clinvar:"
sed 1d ${ODIR}/cases.nonsynonymous.samp_ids.txt |\
awk '(($16>0 && $18==0 && $20==0 && $22==0))' |\
awk -v OFS='\t' '{print $9,$10-1,$10}' | intersectBed -a - -b ${CLINVAR}

sed 1d ${ODIR}/cases.nonsynonymous.samp_ids.txt |\
awk '(($16>0 && $18==0 && $20==0 && $22==0))' |\
cat <(head -n1 ${ODIR}/cases.nonsynonymous.samp_ids.txt) - > ${ODIR}/cases.nonsynonymous.private.samp_ids.txt

ls -lh ${ODIR}/cases.all.samp_ids.txt
ls -lh ${ODIR}/cases.nonsynonymous.samp_ids.txt
ls -lh ${ODIR}/cases.nonsynonymous.private.samp_ids.txt
ls -lh ${ODIR}/cases.synonymous.samp_ids.txt
