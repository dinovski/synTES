#!/bin/bash

## output qualifying variants for burden based testing (eg. SKAT): no singletons (ie. AC > 0 in cases and controls)

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
BEDTOOLS=/usr/local/bin/bedtools
SNPEFF=/data2/dina/resources/snpEff/SnpSift_4.3t/snpEff/
FASTA=/data2/dina/dbase/hg19/Homo_sapiens_assembly19.fasta

## pathogenic SNVs
CLINVAR=/data2/dina/ADPD/pd_files/clinvar/clinvar_pathogenic_snv_pd.bed

## individual/variant filtered, biallelic only; annotated cases and controls
VCF=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/3_filter/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.filt.annot.all.vcf.gz

DIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/burden

FILE=/data2/dina/ADPD/PDSEQ/joint_calling/results/jointcall.txt

mkdir -p ${DIR}

##-------------------
## clinvar IDs
${BEDTOOLS} intersect -u -f 1 -r -a ${VCF} -b ${CLINVAR} | cut -f 1-5,8 | cut -d';' -f 1-3 | grep -v "AC=0" | cut -f 3 | grep -v "\." > ${DIR}/clinvar.rsids

## output qualifying variant lists: same criteria as in 05_filterVars_1.sh
#min_maf=0
min_maf=0.0002
max_maf=0.01

##----------------------
## output genotype matrix for filtered variants
## bcftools query (any tag in info column) `%INFO/TAG`

##----------
## nonsynonymous
#egrep -w "frameshift|missense|splice-|splice_|stop|start|NMD" | grep -v "synonymous" |\
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 && $10 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14+$16)/($9+$11+$13+$15+$17) >= min && \
($8+$10+$12+$14+$16)/($9+$11+$13+$15+$17) <= max)' |\
awk '$25 ~ "frameshift|missense|splice-|splice_|stop|start|NMD"' | grep -v "synonymous" |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${DIR}/nonsynonymous.bed

${BCFTOOLS} view ${VCF} --samples-file ids_keep_filt --min-ac=1 -T ${DIR}/nonsynonymous.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%GL[\t%GT]\n' - |\
sed 's/0\/0/0/g' | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' |\
sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${DIR}/nonsynon.GT.tmp

# output clean header and recode genotypes
${BCFTOOLS} query -l ${VCF} | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "ID", "REF", "ALT", "GENE", $0}' |\
cat - ${DIR}/nonsynon.GT.tmp | awk -v OFS='\t' '{print $1":"$2":"$4":"$5,$0}' | cut -f 1,7- > ${DIR}/nonsynon.GT

##-----------
## functional effect prediction cutoff (can also use score to weight burden analysis)
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 && $10 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14+$16)/($9+$11+$13+$15+$17) >= min && \
($8+$10+$12+$14+$16)/($9+$11+$13+$15+$17) <= max)' |\
awk '$25 ~ "frameshift|missense|splice-|splice_|stop|start|NMD"' | grep -v "synonymous" |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14+$16)/($9+$11+$13+$15+$17) >= min && ($8+$10+$12+$14+$16)/($9+$11+$13+$15+$17) <= max)' |\
awk '{ if($25~"missense" && $20>=10 && $21>=0.5 || $25~"missense" && $20>=10 && $21=="?" || \
$25~"missense" && $20=="?" && $21>=0.5 || $25~"missense" && $20=="?" && $21=="?") print $0; else if($25 !~ "missense") print $0;}' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${DIR}/nonsynonymous.fe.bed

${BCFTOOLS} view ${VCF} --samples-file ids_keep_filt --min-ac=1 -T ${DIR}/nonsynonymous.fe.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%GL[\t%GT]\n' - |\
sed 's/0\/0/0/g' | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' |\
sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${DIR}/nonsynon.fe.GT.tmp

# output clean header and recode genotypes
${BCFTOOLS} query -l ${VCF} | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "ID", "REF", "ALT", "GENE", $0}' |\
cat - ${DIR}/nonsynon.fe.GT.tmp | awk -v OFS='\t' '{print $1":"$2":"$4":"$5,$0}' | cut -f 1,7- > ${DIR}/nonsynon.fe.GT

##-----------
## synonymous
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 &&  $10 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14+$16)/($9+$11+$13+$15+$17) >= min && \
($8+$10+$12+$14+$16)/($9+$11+$13+$15+$17) <= max)' |\
awk '$25 == "synonymous_variant"' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${DIR}/synonymous.bed

${BCFTOOLS} view ${VCF} --samples-file ids_keep_filt --min-ac=1 -T ${DIR}/synonymous.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%GL[\t%GT]\n' - |\
sed 's/0\/0/0/g' | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' |\
sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${DIR}/synon.GT.tmp

# output header
${BCFTOOLS} query -l ${VCF} | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "ID", "REF", "ALT", "GENE", $0}' |\
cat - ${DIR}/synon.GT.tmp | awk -v OFS='\t' '{print $1":"$2":"$4":"$5,$0}' | cut -f 1,7- > ${DIR}/synon.GT

##-----------
## missense only
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 &&  $10 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14+$16)/($9+$11+$13+$15+$17) >= min && \
($8+$10+$12+$14+$16)/($9+$11+$13+$15+$17) <= max)' |\
awk '$25 == "missense_variant"' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${DIR}/missense.bed

${BCFTOOLS} view ${VCF} --samples-file ids_keep_filt --min-ac=1 -T ${DIR}/missense.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%GL[\t%GT]\n' - |\
sed 's/0\/0/0/g' | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' |\
sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${DIR}/missense.GT.tmp

# output header
${BCFTOOLS} query -l ${VCF} | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "ID", "REF", "ALT", "GENE", $0}' |\
cat - ${DIR}/missense.GT.tmp | awk -v OFS='\t' '{print $1":"$2":"$4":"$5,$0}' | cut -f 1,7- > ${DIR}/missense.GT

##-----------
## LoF
cat ${FILE} | cut -f-13,16- | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
awk '($8 > 0 && $10 > 0)' |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$14+$16)/($9+$11+$13+$15+$17) >= min && \
($8+$10+$12+$14+$16)/($9+$11+$13+$15+$17) <= max)' |\
awk '$25 ~ "frameshift|splice-|splice_|stop|start|NMD"' | grep -v "synonymous|missense" |\
awk '$25!="5_prime_UTR_variant"' | awk '$25!="downstream_gene_variant"' | awk '$25!="intron_variant"' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${DIR}/lof.bed

${BCFTOOLS} view ${VCF} --samples-file ids_keep_filt --min-ac=1 -T ${DIR}/lof.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%GL[\t%GT]\n' - |\
sed 's/0\/0/0/g' | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' |\
sed 's/1\/1/2/g' | sed 's/\.\/\./NA/g' > ${DIR}/lof.GT.tmp

# output header
${BCFTOOLS} query -l ${VCF} | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "ID", "REF", "ALT", "GENE", $0}' |\
cat - ${DIR}/lof.GT.tmp | awk -v OFS='\t' '{print $1":"$2":"$4":"$5,$0}' | cut -f 1,7- > ${DIR}/lof.GT

##-----------
## LoF + missense in intolerant regions


rm -rf $DIR/*tmp
ls -lh ${DIR}/*GT
