#!/bin/bash

## filter variants for association test: AC>0 in cases and AN>0 in controls
## NOTE: do not collapse by gene as variants identified with cases are annotated with control counts
BEDTOOLS=/usr/local/bin/bedtools

DIR=/data2/dina/ADPD/PDSEQ/results/all_reads/
CASE_VCF=/data2/dina/ADPD/PDSEQ/analysis/gatk_new/all_reads/vcfs/pd_all.hc.snps.indels.pass.target.ss138.snpeff.vep.biallelic.cases.filt.hapmap.hex.gnomad.mgrb.vcf.gz

CLINVAR=/data2/dina/ADPD/pd_files/clinvar/clinvar_pathogenic_snv_pd.bed
G_VCF=/data2/dina/ADPD/pd_files/gnomad/gnomad.exomes.r2.1.sites.adpd.vcf.gz

FILE=${DIR}/cases.txt
## $6 & 7 = ac/an cases
## $8 & 9 = ac/an hapmap
## $10 & 11 = ac/an gnomad_nfe_controls
## $12 & 13 = ac/an gnomad_nfe_no-neuro
## $14 & 15 = ac/an garvan
## $16 & 17 = ac/an hex

## select either NFE controls or NFE non-neuro
## controls=only recruited as controls (n=42768)
## non-neuro=patients/controls with no-neuro Dx (n=89558)
GNOMAD="non-neuro"

## keep only non-synonymous autosomal SNVs (according to VEP)
## retaining most splice variants increases inflation
if [[ $GNOMAD == "non-neuro" ]];then
    cat ${FILE} | cut -f-9,12- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
    awk '$23 ~ "frameshift|missense|splice-|splice_|stop|start|NMD"' | grep -v "synonymous" > ${DIR}/cases.${GNOMAD}.txt
    cut -f-9,12- ${FILE} | head -n1 > ${DIR}/${GNOMAD}.header
elif [[ $GNOMAD == "controls" ]];then
    cat ${FILE} | cut -f-11,14- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
    awk '$23 ~ "frameshift|missense|splice-|splice_|stop|start|NMD"' | grep -v "synonymous" > ${DIR}/cases.${GNOMAD}.txt
    cut -f-11,14- ${FILE} | head -n1 > ${DIR}/${GNOMAD}.header
else
    echo "incorrect gnomad subset"
fi

IN_FILE=${DIR}/cases.${GNOMAD}.txt
HEADER=${DIR}/${GNOMAD}.header

## clinvar pathogenic
## GBA (rs76763715)
## LRRK2 (rs34637584)
${BEDTOOLS} intersect -u -f 1 -r -a ${CASE_VCF} -b ${CLINVAR} | cut -f 1-5,8 | cut -d';' -f 1-3 | grep -v "AC=0" | cut -f 3 | grep -v "\." > ${DIR}/clinvar.case.rsids

${BEDTOOLS} intersect -u -f 1 -r -a ${G_VCF} -b ${CLINVAR} | cut -f 1-5,8 | cut -d';' -f 1-3 | grep -v "AC=0" | cut -f 3 |grep -v "\." > ${DIR}/clinvar.gnomad.${GNOMAD}.rsids

## clinvar rsIDs in cases and gnomad
cat ${DIR}/clinvar.case.rsids ${DIR}/clinvar.gnomad.${GNOMAD}.rsids | sort | uniq > ${DIR}/clinvar.case.${GNOMAD}.rsids

grep -f ${DIR}/clinvar.case.${GNOMAD}.rsids ${IN_FILE} > ${DIR}/clinvar.case.${GNOMAD}.keep
echo "combined MAF clin vars (cases+gnomAD+MGRB):"
awk -v OFS='\t' '{print $1,$2,$3,$4,$5,($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15)}' ${DIR}/clinvar.case.${GNOMAD}.keep
echo ""

## combined case/gnomAD MAF cutoff increases inflation, as opposed to applying separate cutoff; expect opposite
##----------------
## gnomad:
#min_maf=0.0002
min_maf=0
max_maf=0.01

awk '($6 > 0 && $11 > 0)' ${IN_FILE} |\
awk -v min=$min_maf -v max=$max_maf '(($6+$8+$10+$12)/($7+$9+$11+$13) >= min && ($6+$8+$10+$12)/($7+$9+$11+$13) <= max)' |\
awk '{ if($21~"missense" && $18>=10 && $19>=0.5 || $21~"missense" && $18>=10 && $19=="?" || \
$21~"missense" && $18=="?" && $19>=0.5 || $21~"missense" && $18=="?" && $19=="?") print $0; else if($21 !~ "missense") print $0;}' |\
cat - ${DIR}/clinvar.case.${GNOMAD}.keep |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.gnomad.txt

## no clinvar
grep -f ${DIR}/clinvar.case.${GNOMAD}.rsids -v ${IN_FILE} |\
awk '($6 > 0 && $11 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($6+$8+$10+$12)/($7+$9+$11+$13) >= min && ($6+$8+$10+$12)/($7+$9+$11+$13) <= max)' |\
awk '{ if($21~"missense" && $18>=10 && $19>=0.5 || $21~"missense" && $18>=10 && $19=="?" || \
$21~"missense" && $18=="?" && $19>=0.5 || $21~"missense" && $18=="?" && $19=="?") print $0; else if($21 !~ "missense") print $0;}' |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.gnomad.no_clinvar.txt

## no functional effect threshold
awk '($6 > 0 && $11 > 0)' ${IN_FILE} |\
awk -v min=$min_maf -v max=$max_maf '(($6+$8+$10+$12)/($7+$9+$11+$13) >= min && ($6+$8+$10+$12)/($7+$9+$11+$13) <= max)' |\
cat - ${DIR}/clinvar.case.${GNOMAD}.keep |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.gnomad.no_fe.txt

## no clinvar, no functional effect
grep -f ${DIR}/clinvar.case.${GNOMAD}.rsids -v ${IN_FILE} |\
awk '($6 > 0 && $11 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($6+$8+$10+$12)/($7+$9+$11+$13) >= min && ($6+$8+$10+$12)/($7+$9+$11+$13) <= max)' |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.gnomad.no_clinvar.no_fe.txt

##----------------------------
## garvan/mgrb
min_maf=0
max_maf=0.01

awk '($6 > 0 && $13 > 0)' ${IN_FILE} |\
awk -v min=$min_maf -v max=$max_maf '(($6+$8+$10+$12)/($7+$9+$11+$13) >= min && ($6+$8+$10+$12)/($7+$9+$11+$13) <= max)' |\
awk '{ if($21~"missense" && $18>=10 && $19>=0.5 || $21~"missense" && $18>=10 && $19=="?" || \
$21~"missense" && $18=="?" && $19>=0.5 || $21~"missense" && $18=="?" && $19=="?") print $0; else if($21 !~ "missense") print $0;}' |\
cat - ${DIR}/clinvar.case.${GNOMAD}.keep |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.garvan.txt

## no clinvar
grep -f ${DIR}/clinvar.case.${GNOMAD}.rsids -v ${IN_FILE} |\
awk '($6 > 0 && $13 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($6+$8+$10+$12)/($7+$9+$11+$13) >= min && ($6+$8+$10+$12)/($7+$9+$11+$13) <= max)' |\
awk '{ if($21~"missense" && $18>=10 && $19>=0.5 || $21~"missense" && $18>=10 && $19=="?" || \
$21~"missense" && $18=="?" && $19>=0.5 || $21~"missense" && $18=="?" && $19=="?") print $0; else if($21 !~ "missense") print $0;}' |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.garvan.no_clinvar.txt

## vep $23 ; polyphen only
#awk '{ if($23~"missense" && $19>=0.8 || $23 ~ "missense" && $19=="?") print $0; else if($23 !~ "missense") print $0;}' |\

## no functional effect cutoff
awk '($6 > 0 && $13 > 0)' ${IN_FILE} |\
awk -v min=$min_maf -v max=$max_maf '(($6+$8+$10+$12)/($7+$9+$11+$13) >= min && ($6+$8+$10+$12)/($7+$9+$11+$13) <= max)' |\
cat - ${DIR}/clinvar.case.${GNOMAD}.keep |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.garvan.no_fe.txt

## no clinvar, no functional effect
grep -f ${DIR}/clinvar.case.${GNOMAD}.rsids -v ${IN_FILE} |\
awk '($6 > 0 && $13 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($6+$8+$10+$12)/($7+$9+$11+$13) >= min && ($6+$8+$10+$12)/($7+$9+$11+$13) <= max)' |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.garvan.no_clinvar.no_fe.txt

wc -l ${DIR}/*annot.filtered*

exit 0

