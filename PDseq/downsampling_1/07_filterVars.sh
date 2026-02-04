#!/bin/bash

## filter variants for association test
BEDTOOLS=/usr/local/bin/bedtools

DIR=/data2/dina/ADPD/PDSEQ/results/downsampling_1/
CASE_VCF=/data2/dina/ADPD/PDSEQ/analysis/gatk_new/downsampling_1/vcfs/pd_all.hc.snps.indels.pass.target.ss138.snpeff.vep.biallelic.cases.filt.hapmap.hex.gnomad.mgrb.vcf.gz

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

## allele thresholds
min_maf=0.0002
max_maf=0.01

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

## filter vars to keep known pathogenic
## GBA (rs76763715) = 0.0018 gnomad (0.0051 in hapmap controls)
## LRRK2 (rs34637584) = 0.00023 gnomad
${BEDTOOLS} intersect -u -f 1 -r -a ${CASE_VCF} -b ${CLINVAR} | cut -f 1-5,8 | cut -d';' -f 1-3 | grep -v "AC=0" | cut -f 3 | grep -v "\." > ${DIR}/clinvar.case.rsids

${BEDTOOLS} intersect -u -f 1 -r -a ${G_VCF} -b ${CLINVAR} | cut -f 1-5,8 | cut -d';' -f 1-3 | grep -v "AC=0" | cut -f 3 |grep -v "\." > ${DIR}/clinvar.gnomad.${GNOMAD}.rsids

## clinvar rsIDs in cases and gnomad
cat ${DIR}/clinvar.case.rsids ${DIR}/clinvar.gnomad.${GNOMAD}.rsids | sort | uniq > ${DIR}/clinvar.case.${GNOMAD}.rsids

grep -f ${DIR}/clinvar.case.${GNOMAD}.rsids ${IN_FILE} > ${DIR}/clinvar.case.${GNOMAD}.keep
echo "combined MAF clin vars (cases+gnomAD+MGRB+HEX):"
awk -v OFS='\t' '{print $1,$2,$3,$4,$5,($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15)}' ${DIR}/clinvar.case.${GNOMAD}.keep
echo ""

## combined case/gnomAD MAF cutoff increases inflation, as opposed to applying separate cutoff; expect opposite
##----------------
## gnomad: MAF > 2E-4 chosen to control inflation in cases v. gnomAD; some clin vars are lower than this threshold
awk '($6 > 0 && $10 > 0)' ${IN_FILE} |\
awk -v min=$min_maf -v max=$max_maf '(($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15) >= min && ($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15) <= max)' |\
awk '{ if($21~"missense" && $18>=10 && $19>=0.5 || $21~"missense" && $18>=10 && $19=="?" || \
$21~"missense" && $18=="?" && $19>=0.5 || $21~"missense" && $18=="?" && $19=="?") print $0; else if($21 !~ "missense") print $0;}' |\
cat - ${DIR}/clinvar.case.${GNOMAD}.keep |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.gnomad.txt

echo "gnomAD"
echo "tot variants post-filter: $(wc -l ${DIR}/variants.annot.filtered.gnomad.txt)"
echo "singletons (cases): $(cat ${DIR}/variants.annot.filtered.gnomad.txt | awk '($6==1 && $8==0 && $10==0 && $12==0 &&$14==0)' | wc -l)"
echo

## no clinvar
grep -f ${DIR}/clinvar.case.${GNOMAD}.rsids -v ${IN_FILE} |\
awk '($6 > 0 && $10 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15) >= min && ($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15) <= max)' |\
awk '{ if($21~"missense" && $18>=10 && $19>=0.5 || $21~"missense" && $18>=10 && $19=="?" || \
$21~"missense" && $18=="?" && $19>=0.5 || $21~"missense" && $18=="?" && $19=="?") print $0; else if($21 !~ "missense") print $0;}' |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.gnomad.no_clinvar.txt

## no functional effect threshold
awk '($6 > 0 && $10 > 0)' ${IN_FILE} |\
awk -v min=$min_maf -v max=$max_maf '(($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15) >= min && ($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15) <= max)' |\
cat - ${DIR}/clinvar.case.${GNOMAD}.keep |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.gnomad.no_fe.txt

## no clinvar, no functional effect
grep -f ${DIR}/clinvar.case.${GNOMAD}.rsids -v ${IN_FILE} |\
awk '($6 > 0 && $10 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15) >= min && ($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15) <= max)' |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.gnomad.no_clinvar.no_fe.txt

##----------------------------
## garvan/mgrb
awk '($6 > 0 && $12 > 0)' ${IN_FILE} |\
awk -v min=$min_maf -v max=$max_maf '(($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15) >= min && ($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15) <= max)' |\
awk '{ if($21~"missense" && $18>=10 && $19>=0.5 || $21~"missense" && $18>=10 && $19=="?" || \
$21~"missense" && $18=="?" && $19>=0.5 || $21~"missense" && $18=="?" && $19=="?") print $0; else if($21 !~ "missense") print $0;}' |\
cat - ${DIR}/clinvar.case.${GNOMAD}.keep |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.garvan.txt

echo "MGRB"
echo "tot variants post-filter: $(wc -l ${DIR}/variants.annot.filtered.garvan.txt)"
echo "singletons (cases): $(awk '($6==1 && $8==0 && $10==0 && $12==0 && $14==0)' ${DIR}/variants.annot.filtered.garvan.txt | wc -l)"
echo

## no clinvar
grep -f ${DIR}/clinvar.case.${GNOMAD}.rsids -v ${IN_FILE} |\
awk '($6 > 0 && $12 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15) >= min && ($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15) <= max)' |\
awk '{ if($21~"missense" && $18>=10 && $19>=0.5 || $21~"missense" && $18>=10 && $19=="?" || \
$21~"missense" && $18=="?" && $19>=0.5 || $21~"missense" && $18=="?" && $19=="?") print $0; else if($21 !~ "missense") print $0;}' |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.garvan.no_clinvar.txt

## vep $23 ; polyphen only
#awk '{ if($23~"missense" && $19>=0.8 || $23 ~ "missense" && $19=="?") print $0; else if($23 !~ "missense") print $0;}' |\

## no functional effect cutoff
awk '($6 > 0 && $12 > 0)' ${IN_FILE} |\
awk -v min=$min_maf -v max=$max_maf '(($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15) >= min && ($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15) <= max)' |\
cat - ${DIR}/clinvar.case.${GNOMAD}.keep |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.garvan.no_fe.txt

## no clinvar, no functional effect
grep -f ${DIR}/clinvar.case.${GNOMAD}.rsids -v ${IN_FILE} |\
awk '($6 > 0 && $12 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15) >= min && ($6+$8+$10+$12+$14)/($7+$9+$11+$13+$15) <= max)' |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.garvan.no_clinvar.no_fe.txt

##--------------------------------------------------------------
## collapse by gene: total allele count per gene; report max AN for each gene
##-----------------
## gnomad variants
cut -f 5-15 ${DIR}/variants.annot.filtered.gnomad.txt | sed 1d | datamash -s -g 1 sum 2,4,6,8,10 max 3,5,7,9,11 |\
awk -v OFS='\t' 'BEGIN{print "GENE","c_cases","n_cases","c_hapmap","n_hapmap","c_gnomad","n_gnomad","c_mgrb","n_mgrb","c_hex","n_hex"};\
{print $1,$2,$7,$3,$8,$4,$9,$5,$10,$6,$11}' > ${DIR}/genes.annot.filtered.gnomad.txt

cut -f 5-15 ${DIR}/variants.annot.filtered.gnomad.no_clinvar.txt | sed 1d | datamash -s -g 1 sum 2,4,6,8,10 max 3,5,7,9,11 |\
awk -v OFS='\t' 'BEGIN{print "GENE","c_cases","n_cases","c_hapmap","n_hapmap","c_gnomad","n_gnomad","c_mgrb","n_mgrb","c_hex","n_hex"};\
{print $1,$2,$7,$3,$8,$4,$9,$5,$10,$6,$11}' > ${DIR}/genes.annot.filtered.gnomad.no_clinvar.txt

cut -f 5-15 ${DIR}/variants.annot.filtered.gnomad.no_fe.txt | sed 1d | datamash -s -g 1 sum 2,4,6,8,10 max 3,5,7,9,11 |\
awk -v OFS='\t' 'BEGIN{print "GENE","c_cases","n_cases","c_hapmap","n_hapmap","c_gnomad","n_gnomad","c_mgrb","n_mgrb","c_hex","n_hex"};\
{print $1,$2,$7,$3,$8,$4,$9,$5,$10,$6,$11}' > ${DIR}/genes.annot.filtered.gnomad.no_fe.txt

##-----------------
## garvan variants
cut -f 5-15 ${DIR}/variants.annot.filtered.garvan.txt | sed 1d | datamash -s -g 1 sum 2,4,6,8,10 max 3,5,7,9,11 |\
awk -v OFS='\t' 'BEGIN{print "GENE","c_cases","n_cases","c_hapmap","n_hapmap","c_gnomad","n_gnomad","c_mgrb","n_mgrb","c_hex","n_hex"};\
{print $1,$2,$7,$3,$8,$4,$9,$5,$10,$6,$11}' > ${DIR}/genes.annot.filtered.garvan.txt

cut -f 5-15 ${DIR}/variants.annot.filtered.garvan.no_clinvar.txt | sed 1d | datamash -s -g 1 sum 2,4,6,8,10 max 3,5,7,9,11 |\
awk -v OFS='\t' 'BEGIN{print "GENE","c_cases","n_cases","c_hapmap","n_hapmap","c_gnomad","n_gnomad","c_mgrb","n_mgrb","c_hex","n_hex"};\
{print $1,$2,$7,$3,$8,$4,$9,$5,$10,$6,$11}' > ${DIR}/genes.annot.filtered.garvan.no_clinvar.txt

cut -f 5-15 ${DIR}/variants.annot.filtered.garvan.no_fe.txt | sed 1d | datamash -s -g 1 sum 2,4,6,8,10 max 3,5,7,9,11 |\
awk -v OFS='\t' 'BEGIN{print "GENE","c_cases","n_cases","c_hapmap","n_hapmap","c_gnomad","n_gnomad","c_mgrb","n_mgrb","c_hex","n_hex"};\
{print $1,$2,$7,$3,$8,$4,$9,$5,$10,$6,$11}' > ${DIR}/genes.annot.filtered.garvan.no_fe.txt

##----------------
## synonymous variants
## cases
cat ${DIR}/cases.txt | cut -f-9,12- | awk '(length($3)<2 && length($4)<2)' |\
awk '($6 > 0 && $10 > 0 && $12 > 0)' | awk '($1 != "X")' |\
awk '($23 == "synonymous_variant")' |\
sort | uniq | cat <(cat ${DIR}/cases.txt | cut -f-9,12- | head -n1) - > ${DIR}/synon.variants.annot.filtered.txt

## collapsed by gene:
cut -f 5-15 ${DIR}/synon.variants.annot.filtered.txt | sed 1d | datamash -s -g 1 sum 2,4,6,8,10 max 3,5,7,9,11 |\
awk -v OFS='\t' 'BEGIN{print "GENE","c_cases","n_cases","c_hapmap","n_hapmap","c_gnomad","n_gnomad","c_mgrb","n_mgrb","c_hex","n_hex"};\
{print $1,$2,$7,$3,$8,$4,$9,$5,$10,$6,$11}' > ${DIR}/synon.genes.annot.filtered.txt

##-------------
echo "output:"
wc -l ${DIR}/*annot.filtered*

exit 0
