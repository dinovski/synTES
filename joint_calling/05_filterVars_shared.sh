#!/bin/bash

## filter variants for association test (exact test with allele counts)
## cases > 0 AND controls > 0
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
BEDTOOLS=/data2/dina/resources/bedtools/bedtools

DIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/association/shared_variants

## individual/variant filtered, biallelic only; annotated cases and controls
## predicted non-euro mgrb samples excluded
VCF=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/3_filter/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.dbsnp150.no_pop_outliers.filt.annot.all.vcf.gz

## gnomad
G_VCF=/data2/dina/ADPD/pd_files/gnomad/gnomad.exomes.r2.1.sites.adpd.vcf.gz

## pathogenic SNVs with no conflicting interpretations (PD only or AD+PD)
CLINVAR=/data2/dina/ADPD/pd_files/clinvar/clinvar_pathogenic_snv_pd.bed
#CLINVAR=/data2/dina/ADPD/pd_files/clinvar/clinvar_pathogenic_snv_ad_pd.bed

mkdir -p ${DIR}

FILE=/data2/dina/ADPD/PDSEQ/joint_calling/results/jointcall.txt
## $6 & $7 = ac/an cases/hapmap/mgrb
## $8 & 9 = ac/an cases
## $10 & $11 = ac/an mgrb
## $12 & $13 = ac/an hapmap
## $14 & 15 = ac/an gnomad_nfe_controls
## $16 & 17 = ac/an gnomad_nfe_non-neuro
## $18 & 19 = ac/an hex

## select either NFE controls or NFE non-neuro
## controls=only recruited as controls (n=42768)
## non-neuro=patients/controls with no-neuro Dx (n=89558)
GNOMAD="non-neuro"

## keep only non-synonymous autosomal SNVs
## less stringent variant effect (used for final lists), excludes any possible FG/FD synonymous annotation:
## splice region variants:within 1-3 bases of the exon or 3-8 bases of the intron (low predicted VEP); retained in analysis
## if include indels: frameshift|inframe_insertion|inframe_deletion
## more stringent (VEP MOD/HIGH):
#awk '$26 ~ "transcript_ablation|splice_acceptor|splice_donor|stop_gained|stop_lost|start_lost|transcript_amplification|missense|protein_altering_variant|NMD"' |\
if [[ $GNOMAD == "non-neuro" ]];then
    cut -f-13,16- ${FILE} | head -n1 > ${DIR}/${GNOMAD}.header
    cut -f-13,16- ${FILE} | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
    awk '$26 ~ "missense|splice_|stop_gained|stop_lost|start_lost|NMD"' | grep -v "synonymous" |\
    cat ${DIR}/${GNOMAD}.header - > ${DIR}/jointcall.${GNOMAD}.txt
elif [[ $GNOMAD == "controls" ]];then
    cut -f-15,18- ${FILE} | head -n1 > ${DIR}/${GNOMAD}.header
    cut -f-15,18- ${FILE} | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
    awk '$26 ~ "missense|splice_|stop_gained|stop_lost|start_lost|NMD"' | grep -v "synonymous" |\
    cat ${DIR}/${GNOMAD}.header - > ${DIR}/jointcall.${GNOMAD}.txt
else
    echo "incorrect gnomad subset"
fi

IN_FILE=${DIR}/jointcall.${GNOMAD}.txt
HEADER=${DIR}/${GNOMAD}.header

##--------------------------
## clinvar pathogenic variants and associated genes, AC>1 in cases+controls
${BCFTOOLS} view ${VCF} --min-ac=1 -T ${CLINVAR} |\
${BCFTOOLS} query -f '%ID\t%GL\t%AC_cases\t%AC_mgrb\n' | awk '($1~"rs")' |\
awk '($3+$4 > 0)' | cut -f 1,2 > ${DIR}/clinvar.rsids.genes

## rs1557901552/1:155205566A>T not in dbSNP 150 (GBA pathogenic); A>G in our callset
cut -f1 ${DIR}/clinvar.rsids.genes | sort | uniq > ${DIR}/clinvar.rsids
cut -f2 ${DIR}/clinvar.rsids.genes | sort | uniq > ${DIR}/clinvar.genes

echo "combined MAF clin vars (cases+MGRB+HapMap+gnomAD):"
echo "$(grep -w -f ${DIR}/clinvar.rsids ${IN_FILE} | awk -v OFS='\t' '{print $1,$2,$3,$4,$5,($8+$10+$12+$14)/($9+$11+$13+$15)}')"

## combined case/gnomAD MAF cutoff increases inflation, as opposed to applying separate cutoff; expect opposite
##----------------
## allele frequency thresholds
min_maf=0
max_maf=0.01

sed 1d ${IN_FILE} | awk '($8 > 0 && $14 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '{ if($26~"missense" && $20>=10 && $21>=0.5 || $26~"missense" && $20>=10 && $21=="?" || \
$26~"missense" && $20=="?" && $21>=0.5 || $26~"missense" && $20=="?" && $21=="?") print $0; else if($26 !~ "missense") print $0;}' |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.gnomad.txt

## no clinvar
sed 1d ${IN_FILE} | awk '($8 > 0 && $14 > 0)' |\
grep -w -f ${DIR}/clinvar.rsids -v - |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '{ if($26~"missense" && $20>=10 && $21>=0.5 || $26~"missense" && $20>=10 && $21=="?" || \
$26~"missense" && $20=="?" && $21>=0.5 || $26~"missense" && $20=="?" && $21=="?") print $0; else if($26 !~ "missense") print $0;}' |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.gnomad.no_clinvar.txt

## no functional effect threshold
sed 1d ${IN_FILE} | awk '($8 > 0 && $14 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.gnomad.no_fe.txt

## no clinvar, no functional effect
sed 1d ${IN_FILE} | awk '($8 > 0 && $14 > 0)' |\
grep -w -f ${DIR}/clinvar.rsids -v - |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.gnomad.no_clinvar.no_fe.txt

##----------------------------
## garvan/mgrb
min_maf=0
max_maf=0.01

## functional effect cutoff for missense variants: CADD&|PH
sed 1d ${IN_FILE} | awk '($8 > 0 && $10 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '{ if($26~"missense" && $20>=10 && $21>=0.5 || $26~"missense" && $20>=10 && $21=="?" || \
$26~"missense" && $20=="?" && $21>=0.5 || $26~"missense" && $20=="?" && $21=="?") print $0; else if($26 !~ "missense") print $0;}' |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.garvan.txt

## no clinvar variants
sed 1d ${IN_FILE} | awk '($8 > 0 && $10 > 0)' |\
grep -w -f ${DIR}/clinvar.rsids -v - |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '{ if($26~"missense" && $20>=10 && $21>=0.5 || $26~"missense" && $20>=10 && $21=="?" || \
$26~"missense" && $20=="?" && $21>=0.5 || $26~"missense" && $20=="?" && $21=="?") print $0; else if($26 !~ "missense") print $0;}' |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.garvan.no_clinvar.txt

## functional effect cutoff: revel score ($25)
#awk '{ if($26~"missense" && $25>=0.6 || $26~"missense" && $27=="?") print $0; else if($26 !~ "missense") print $0;}' |\
sed 1d ${IN_FILE} | awk '($8 > 1 && $11 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '($25 > 0.6)' |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.garvan.revel.txt

## functional effect cutoff for missense variants: revel score ($25) + no clinvar
sed 1d ${IN_FILE} | awk '($8 > 1 && $11 > 0)' |\
grep -w -f ${DIR}/clinvar.rsids -v - |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '($25 > 0.6)' |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.garvan.revel_no_clinvar.txt

## no functional effect cutoff
sed 1d ${IN_FILE} | awk '($8 > 0 && $10 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.garvan.no_fe.txt

## no clinvar, no functional effect
sed 1d ${IN_FILE} | awk '($8 > 0 && $10 > 0)' |\
grep -w -f ${DIR}/clinvar.rsids -v - |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
sort | uniq | cat ${HEADER} - > ${DIR}/variants.annot.filtered.garvan.no_clinvar.no_fe.txt

##--------------------------------------------------------------
## collapse shared variants by gene (use AC as proxy for number of individuals)
##-----------------

##-----------------
## garvan/mgrb
cut -f 5,8-17 ${DIR}/variants.annot.filtered.garvan.txt | sed 1d | datamash -s -g 1 sum 2,4,6,8,10 max 3,5,7,9,11 |\
awk -v OFS='\t' '{print $1,$2,$7/2,$3,$8/2,$4,$9/2,$5,$10/2,$6,$11/2}' |\
awk -v OFS='\t' 'BEGIN{print "GENE","c_cases","n_cases","c_mgrb","n_mgrb","c_controls","n_controls","c_gnomad","n_gnomad","c_hex","n_hex"};\
{print $0}' > ${DIR}/genes.annot.filtered.garvan.txt

## no clinvar genes
cut -f 5,8-17 ${DIR}/variants.annot.filtered.garvan.txt | sed 1d |\
grep -w -f ${DIR}/clinvar.genes -v - |\
datamash -s -g 1 sum 2,4,6,8,10 max 3,5,7,9,11 |\
awk -v OFS='\t' '{print $1,$2,$7/2,$3,$8/2,$4,$9/2,$5,$10/2,$6,$11/2}' |\
awk -v OFS='\t' 'BEGIN{print "GENE","c_cases","n_cases","c_mgrb","n_mgrb","c_controls","n_controls","c_gnomad","n_gnomad","c_hex","n_hex"};\
{print $0}' > ${DIR}/genes.annot.filtered.garvan.no_clinvar.txt

cut -f 5,8-17 ${DIR}/variants.annot.filtered.garvan.no_fe.txt | sed 1d | datamash -s -g 1 sum 2,4,6,8,10 max 3,5,7,9,11 |\
awk -v OFS='\t' '{print $1,$2,$7/2,$3,$8/2,$4,$9/2,$5,$10/2,$6,$11/2}' |\
awk -v OFS='\t' 'BEGIN{print "GENE","c_cases","n_cases","c_mgrb","n_mgrb","c_controls","n_controls","c_gnomad","n_gnomad","c_hex","n_hex"};
{print $0}' > ${DIR}/genes.annot.filtered.garvan.no_fe.txt

## no clinvar genes, no functional effect cutoff
cut -f 5,8-17 ${DIR}/variants.annot.filtered.garvan.no_fe.txt | sed 1d |\
grep -w -f ${DIR}/clinvar.genes -v - |\
datamash -s -g 1 sum 2,4,6,8,10 max 3,5,7,9,11 |\
awk -v OFS='\t' '{print $1,$2,$7/2,$3,$8/2,$4,$9/2,$5,$10/2,$6,$11/2}' |\
awk -v OFS='\t' 'BEGIN{print "GENE","c_cases","n_cases","c_mgrb","n_mgrb","c_controls","n_controls","c_gnomad","n_gnomad","c_hex","n_hex"};\
{print $0}' > ${DIR}/genes.annot.filtered.garvan.no_clinvar.no_fe.txt

##------------------
## rare burden
min_maf=0
max_maf=0.0005 #note:highest pathogenic clinvar MAF=0.003

sed 1d ${IN_FILE} |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
sort | uniq | cut -f 5-15 - | datamash -s -g 1 sum 2,4,6,8,10 max 3,5,7,9,11 |\
awk -v OFS='\t' '{print $1,$2,$7/2,$3,$8/2,$4,$9/2,$5,$10/2,$6,$11/2}' |\
awk -v OFS='\t' 'BEGIN{print "GENE","c_cases","n_cases","c_mgrb","n_mgrb","c_controls","n_controls","c_gnomad","n_gnomad","c_hex","n_hex"};\
{print $0}' > ${DIR}/genes.annot.filtered.garvan.rare.txt

sed 1d ${IN_FILE} | grep -v "missense" |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
sort | uniq | cut -f 5-15 - | datamash -s -g 1 sum 2,4,6,8,10 max 3,5,7,9,11 |\
awk -v OFS='\t' '{print $1,$2,$7/2,$3,$8/2,$4,$9/2,$5,$10/2,$6,$11/2}' |\
awk -v OFS='\t' 'BEGIN{print "GENE","c_cases","n_cases","c_mgrb","n_mgrb","c_controls","n_controls","c_gnomad","n_gnomad","c_hex","n_hex"};\
{print $0}' > ${DIR}/genes.annot.filtered.garvan.rare_lof.txt

## singletons
sed 1d ${IN_FILE} |\
awk '($6 == 1 && $11 > 0)' |\
sort | uniq | cut -f 5-15 - | datamash -s -g 1 sum 2,4,6,8,10 max 3,5,7,9,11 |\
awk -v OFS='\t' '{print $1,$2,$7/2,$3,$8/2,$4,$9/2,$5,$10/2,$6,$11/2}' |\
awk -v OFS='\t' 'BEGIN{print "GENE","c_cases","n_cases","c_mgrb","n_mgrb","c_controls","n_controls","c_gnomad","n_gnomad","c_hex","n_hex"};\
{print $0}' > ${DIR}/genes.annot.filtered.garvan.singletons.txt

##----------------
## synonymous|missense variants
## cases
min_maf=0
max_maf=0.01

## synonymous
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 && $10 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '($26 == "synonymous_variant")' |\
sort | uniq | cat <(cat ${FILE} | cut -f-13,16- | head -n1) - > ${DIR}/variants.annot.filtered.garvan.synon.txt

## benign: synonymous, CADD<5, PH<0.15, revel<0.4
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '($8 > 0 && $10 > 0)' |\
awk '($26 == "synonymous_variant")' |\
awk '($20<5 && $21<0.15 && $25<0.4 || $20=="?" && $21<0.15 && $25<0.4 || $20<5 && $21=="?" && $25<0.4 || $20<5 && $21<0.15 && $25=="?")' |\
sort | uniq | cat <(cat ${FILE} | cut -f-13,16- | head -n1) - > ${DIR}/variants.annot.filtered.garvan.benign.txt

## known synonymous
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 && $10 > 0)' | awk '($27 != ".")' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '($26 == "synonymous_variant")' |\
sort | uniq | cat <(cat ${FILE} | cut -f-13,16- | head -n1) - > ${DIR}/variants.annot.filtered.garvan.known_synon.txt

## missense only; no clinvar
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 && $10 > 0)' | grep -w -f ${DIR}/clinvar.rsids -v - |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '($26 == "missense_variant")' |\
sort | uniq | cat <(cat ${FILE} | cut -f-13,16- | head -n1) - > ${DIR}/variants.annot.filtered.garvan.missense.txt

## damaging missense (REVEL>0.6); no clinvar
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 && $10 > 0)' | grep -w -f ${DIR}/clinvar.rsids -v - |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '($26 == "missense_variant")' | awk '($25 != "?" && $25 > 0.6)' |\
sort | uniq | cat <(cat ${FILE} | cut -f-13,16- | head -n1) - > ${DIR}/variants.annot.filtered.garvan.missense_revel.txt

## VEP mod/high effect
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 && $10 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '$26 ~ "transcript_ablation|splice_acceptor|splice_donor|stop_gained|stop_lost|start_lost|transcript_amplification|missense|protein_altering_variant|NMD"' |\
sort | uniq | cat <(cat ${FILE} | cut -f-13,16- | head -n1) - > ${DIR}/variants.annot.filtered.garvan.vep_mod_high.txt

## VEP mod/high effect; no clinvar
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 && $10 > 0)' | grep -w -f ${DIR}/clinvar.rsids -v - |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
awk '$26 ~ "transcript_ablation|splice_acceptor|splice_donor|stop_gained|stop_lost|start_lost|transcript_amplification|missense|protein_altering_variant|NMD"' |\
sort | uniq | cat <(cat ${FILE} | cut -f-13,16- | head -n1) - > ${DIR}/variants.annot.filtered.garvan.vep_mod_high_no_clinvar.txt

## combined synonymous/missense
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 && $10 > 0)' |\
awk '$26 == "synonymous_variant" || $26 == "missense_variant"' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14)/($9+$11+$13+$15) >= min && ($8+$10+$12+$14)/($9+$11+$13+$15) <= max)' |\
sort | uniq | cat <(cat ${FILE} | cut -f-13,16- | head -n1) - > ${DIR}/variants.annot.filtered.garvan.combined.txt

##-------------
echo "output:"
wc -l ${DIR}/*annot.filtered*

exit 0
