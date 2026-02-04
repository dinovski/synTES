#!/bin/bash

## get individual-level GT for qual filtered variants

## select either NFE 'controls' or NFE 'non-neuro'
GNOMAD="non-neuro"

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
BEDTOOLS=/usr/local/bin/bedtools
BCFTOOLS=/usr/local/bin/bcftools
DATAMASH=/usr/local/bin/datamash

DIR=/data2/dina/ADPD/PDSEQ/results/all_reads
IDIR=/data2/dina/ADPD/PDSEQ/analysis/gatk_new/all_reads/vcfs
ODIR=/data2/dina/ADPD/PDSEQ/results/all_reads/burden/${GNOMAD}

COHORT_FILE=/data2/dina/ADPD/PDSEQ/data/sample_info_all.tab
CLINVAR=/data2/dina/ADPD/pd_files/clinvar/clinvar_pathogenic_snv.vcf
VCF=${IDIR}/pd_all.hc.snps.indels.pass.target.ss138.snpeff.vep.biallelic.cases.filt.hapmap.hex.gnomad.mgrb.vcf.gz

mkdir -p ${ODIR}

if [[ $GNOMAD == "non-neuro" ]];then
    cat ${DIR}/cases.txt | cut -f-9,12- > ${ODIR}/cases.${GNOMAD}.txt
    cat ${DIR}/cases.txt | cut -f-9,12- | head -n1 > ${ODIR}/cases.${GNOMAD}.header
elif [[ $GNOMAD == "controls" ]];then
    cat ${DIR}/cases.txt | cut -f-11,14- > ${ODIR}/cases.${GNOMAD}.txt
    cat ${DIR}/cases.txt | cut -f-11,14- | head -n1 > ${ODIR}/cases.${GNOMAD}.header
else
    echo "incorrect gnomad subset"
fi

IN_FILE=${ODIR}/cases.${GNOMAD}.txt

## all quality filtered variants
awk -v OFS='\t' '{print $1,$2-1,$2}' ${IN_FILE} | sed 1d | sort -k1,1 -k2n,2 > ${ODIR}/variants.annot.filtered.bed

IN_BED=${ODIR}/variants.annot.filtered.bed

wc -l ${ODIR}/variants.annot.filtered.bed

## clinical variants
${BEDTOOLS} intersect -u -f 1 -r -a ${VCF} -b ${CLINVAR} | cut -f 1-5,8 | cut -d';' -f 1-3 | grep -v "AC=0" > ${ODIR}/cases.clinvar_pathogenic.txt
echo "total known pathogenic variants: $(${BEDTOOLS} intersect -f 1 -r -u -a ${VCF} -b ${CLINVAR} | grep -v "AC=0" | wc -l)"

## get individual genotypes for filtered variant list
${BEDTOOLS} intersect -header -f 1 -r -u -a ${VCF} -b ${IN_BED} | ${VCFTOOLS} --vcf - --extract-FORMAT-info GT --stdout > ${ODIR}/cases.gt

GT_FILE=${ODIR}/cases.gt
TOT=$(head -n1 ${GT_FILE} | cut -f 1-2 --complement | awk '{print NF}')

## samp_id,genotype
for i in $(seq 1 ${TOT}); do
    n=$((i+2))
    name=$(head -n1 ${GT_FILE} | cut -f ${n})
    sed 1d ${GT_FILE} | cut -f 1,2,${n} | grep -v "0/0" | grep -v "\./\." | awk -v name=$name '{print name "\t" $0}'
done | awk -v OFS='\t' '{print $2,$3,$1,$4}' > ${ODIR}/ind_burden.txt

## tot_variants,samp_id
cut -f3 ${ODIR}/ind_burden.txt | sort | uniq -c | sed -e 's/^[ \t]*//' | sed 's/ /,/' > ${ODIR}/ind_burden_counts.txt

## add cohort info
LC_ALL=C sort -t $'\t' -k3,3 ${ODIR}/ind_burden.txt |\
LC_ALL=C join -t $'\t' -o auto -a1 -1 3 -2 1 - \
<(sed 1d ${COHORT_FILE} | cut -f 1,2 | LC_ALL=C sort -t $'\t' -k1,1) |\
awk -v OFS='\t' '{print $2,$3,$1,$4,$5}' > ${ODIR}/ind_burden.cohort.txt

## add variant annotations
sed 's/\t/--/' ${ODIR}/ind_burden.cohort.txt | LC_ALL=C sort -t $'\t' -k1,1 |\
LC_ALL=C join -t $'\t' -o auto -j1 -a1 - <(sed 1d ${IN_FILE} |\
sed 's/\t/--/' | LC_ALL=C sort -t $'\t' -k1,1) | sed 's/--/\t/' | sort -k3,3 | awk -v OFS='\t' '{print $3,$4,$5,$0}' | cut -f6,7,8 --complement |\
awk -v OFS='\t' 'BEGIN{print "SAMPLE","GT","COHORT","CHROM","POS","REF","ALT","GL","AC_pdseq","AN_pdseq","AC_hapmap","AN_hapmap","AC_nfe","AN_nfe","AC_mgrb","AN_mgrb","AC_hex","AN_hex","GESP","HE","CADD","PH","CG","FG","FD","VEP","rsID"};{print $0}' > ${ODIR}/cases.all.samp_ids.${GNOMAD}.txt

## nonsynonymous variants
grep "frameshift\|missense\|splice-\|splice_\|stop\|start" ${ODIR}/cases.all.samp_ids.${GNOMAD}.txt |\
grep -v "synonymous" | cat <(head -n1 ${ODIR}/cases.all.samp_ids.${GNOMAD}.txt) - > ${ODIR}/cases.nonsynonymous.samp_ids.${GNOMAD}.txt

## synonymous variants
#awk '($9+$11+$13+$15+$17)/($10+$12+$14+$16+$18) <= 0.01' |\
grep "synonymous" ${ODIR}/cases.all.samp_ids.${GNOMAD}.txt |\
grep -v grep "frameshift\|splice-\|splice_\|stop\|start" |\
cat <(head -n1 ${ODIR}/cases.all.samp_ids.${GNOMAD}.txt) - > ${ODIR}/cases.synonymous.samp_ids.${GNOMAD}.txt

## private NS variants for sanger validation
## check if in clinvar
echo "private variants in ClinVar:"
awk '(($9>0 && $11=="0" && $13=="0" && $15=="0" && $17=="0"))' ${ODIR}/cases.nonsynonymous.samp_ids.${GNOMAD}.txt |\
awk -v OFS='\t' '{print $4,$5-1,$5}' | intersectBed -a - -b ${CLINVAR}

awk '(($9>0 && $11=="0" && $13=="0" && $15=="0" && $17=="0"))' ${ODIR}/cases.nonsynonymous.samp_ids.${GNOMAD}.txt |\
cat <(head -n1 ${ODIR}/cases.nonsynonymous.samp_ids.${GNOMAD}.txt) - > ${ODIR}/cases.nonsynonymous.private.samp_ids.${GNOMAD}.txt

ls -lh ${ODIR}/cases.all.samp_ids.${GNOMAD}.txt
ls -lh ${ODIR}/cases.synonymous.samp_ids.${GNOMAD}.txt
ls -lh ${ODIR}/cases.nonsynonymous.samp_ids.${GNOMAD}.txt
ls -lh ${ODIR}/cases.nonsynonymous.private.samp_ids.${GNOMAD}.txt

