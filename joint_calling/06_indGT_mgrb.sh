#!/bin/bash
## run after 06_indGT_cases.sh completes
## get individual-level GT for filtered variants MAF<5%: MGRB
## autosomal SNPs only

## select either NFE 'controls' or NFE 'non-neuro'
GNOMAD="non-neuro"

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
BEDTOOLS=/usr/local/bin/bedtools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
DATAMASH=/usr/local/bin/datamash

## pathogenic SNVs with no conflicting interpretations (PD only)
CLINVAR=/data2/dina/ADPD/pd_files/clinvar/clinvar_pathogenic_snv_pd.bed

INFO_FILE=/data2/dina/ADPD/Garvan/ind_data/mgrb_id_sex.tab

DIR=/data2/dina/ADPD/PDSEQ/joint_calling/results
ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/ind_gt

VCF=${DIR}/VCFs/3_filter/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.dbsnp150.no_pop_outliers.filt.annot.mgrb_phase2.vcf.gz

COUNT_FILE=${DIR}/jointcall.txt

IN_FILE=${ODIR}/jointcall.${GNOMAD}.txt

## all quality filtered autosomal SNPs: no singletons
IN_BED=${ODIR}/variants.annot.filtered.bed

## get individual genotypes for filtered variant list
${BCFTOOLS} view -T ${IN_BED} ${VCF} |\
${VCFTOOLS} --vcf - --extract-FORMAT-info GT --stdout > ${ODIR}/mgrb.gt

GT_FILE=${ODIR}/mgrb.gt
TOT=$(head -n1 ${GT_FILE} | cut -f 1-2 --complement | awk '{print NF}')

## samp_id,genotype
for i in $(seq 1 ${TOT}); do
    n=$((i+2))
    name=$(head -n1 ${GT_FILE} | cut -f ${n})
    sed 1d ${GT_FILE} | cut -f 1,2,${n} | awk -v name=$name '{print name "\t" $0}'
done | awk -v OFS='\t' '{print $2,$3,$1,$4}' > ${ODIR}/mgrb_gt.txt

## add cohort info
## output=chr,pos,ID,GT,cohort,sex
grep -v "0/0" ${ODIR}/mgrb_gt.txt | grep -v "\./\." |\
LC_ALL=C sort -t $'\t' -k3,3 | LC_ALL=C join -t $'\t' -o auto -a1 -1 3 -2 1 - \
<(cat ${INFO_FILE} | LC_ALL=C sort -t $'\t' -k1,1) |\
awk -v OFS='\t' '{print $2,$3,$1,$4,$6,$5}' > ${ODIR}/mgrb_gt.cohort.txt

## add annotations for all variant MAF<=10%
sed 's/\t/--/' ${ODIR}/mgrb_gt.cohort.txt | LC_ALL=C sort -t $'\t' -k1,1 |\
LC_ALL=C join -t $'\t' -o auto -j1 -a1 - <(sed 1d ${IN_FILE} |\
sed 's/\t/--/' | LC_ALL=C sort -t $'\t' -k1,1) | sed 's/--/\t/' | sort -k3,3 |\
awk -v OFS='\t' '{print $3,$4,$5,$6,$0}' | cut -f 7,8,9,10 --complement |\
awk '($12+$14+$16+$18)/($13+$15+$17+$19) <= 0.10' |\
awk -v OFS='\t' 'BEGIN{print "SAMPLE","GT","COHORT","SEX",\
"CHROM","POS","REF","ALT","GENE","AC","AN","AC_cases","AN_cases","AC_mgrb","AN_mgrb",\
"AC_hapmap","AN_hapmap","AC_nfe","AN_nfe","AC_hex","AN_hex",\
"GESP","HE","CADD","PH","CG","FG","FD","REVEL","VEP","rsID"};{print $0}' > ${ODIR}/mgrb.all.samp_ids.txt

## nonsynonymous variants MAF<1%
awk '($30 ~ "frameshift|inframe_insertion|inframe_deletion|missense|splice_|stop_gained|stop_lost|start_lost|NMD"' \
${ODIR}/mgrb.all.samp_ids.txt |\
awk '($12+$14+$16+$18)/($13+$15+$17+$19) <= 0.01' |\
grep -v "synonymous" | cat <(head -n1 ${ODIR}/mgrb.all.samp_ids.txt) - > ${ODIR}/mgrb.nonsynonymous.samp_ids.txt

## synonymous variants MAF<1%
awk '($30 == "synonymous_variant")' ${ODIR}/mgrb.all.samp_ids.txt |\
awk '($12+$14+$16+$18)/($13+$15+$17+$19) <= 0.01' |\
cat <(head -n1 ${ODIR}/mgrb.all.samp_ids.txt) - > ${ODIR}/mgrb.synonymous.samp_ids.txt

sed 1d ${ODIR}/mgrb.nonsynonymous.samp_ids.txt |\
awk '(($14>0 && $12==0 && $16==0 && $18==0))' |\
cat <(head -n1 ${ODIR}/mgrb.nonsynonymous.samp_ids.txt) - > ${ODIR}/mgrb.nonsynonymous.private.samp_ids.txt

ls -lh ${ODIR}/mgrb*samp_ids*.txt

