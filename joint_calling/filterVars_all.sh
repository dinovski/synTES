#!/bin/bash

## output qualifying variant

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
SNPEFF=/data2/dina/resources/snpEff/SnpSift_4.3t/snpEff/
FASTA=/data2/dina/dbase/hg19/Homo_sapiens_assembly19.fasta

## pathogenic SNVs
CLINVAR=/data2/dina/ADPD/pd_files/clinvar/clinvar_pathogenic_snv_pd.bed

## individual/variant filtered, biallelic only; annotated cases and controls
VCF=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/3_filter/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.filt.annot.all.vcf.gz

DIR=/data2/dina/ADPD/PDSEQ/joint_calling/results
ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/rvas

IN_FILE=${DIR}/jointcall.filtered.biallelic.txt

mkdir -p ${ODIR}

##-------------------
## filter vars to keep known pathogenic SNPs

## clinvar IDs
${BEDTOOLS} intersect -u -f 1 -r -a ${VCF} -b ${CLINVAR} | cut -f 1-5,8 | cut -d';' -f 1-3 | grep -v "AC=0" | cut -f 3 | grep -v "\." > ${ODIR}/clinvar.rsids

## output qualifying variant lists
min_maf=0
#max_maf=0.005
max_maf=0.01

## nonsynonymous
awk '($8 > 0 && $8 <= 5)' ${IN_FILE} | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
grep "frameshift\|missense\|splice-\|splice_\|stop\|start\|intron" | grep -v "synonymous" |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$16+$18)/($9+$11+$13+$17+$19) >= min && \
($8+$10+$12+$16+$18)/($9+$11+$13+$17+$19) <= max)' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${DIR}/nonsynonymous.bed

## no clinvar
grep -f $${ODIR}/clinvar.rsids -v ${IN_FILE} | awk '($8 > 0 && $8 < 5)' |\
awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
grep "frameshift\|missense\|splice-\|splice_\|stop\|start\|intron" | grep -v "synonymous" |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$16+$18)/($9+$11+$13+$17+$19) >= min && \
($8+$10+$12+$16+$18)/($9+$11+$13+$17+$19) <= max)' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${DIR}/nonsynonymous_no_clinvar.bed

## functional effect prediction cutoff (can also use score to weight burden analysis)


## LoF only


## LoF + missense in intolerant regions

## synonymous only
awk '($8 > 0 && $8 < 5)' ${IN_FILE} | awk '(length($3)<2 && length($4)<2)' | awk '($1 != "X")' |\
grep "synonymous" | grep -v "frameshift\|missense\|splice-\|splice_\|stop\|start\|intron" |\
awk -v min=$min_maf -v max=$max_maf '(($8+$10+$12+$16+$18)/($9+$11+$13+$17+$19) >= min && \
($8+$10+$12+$16+$18)/($9+$11+$13+$17+$19) <= max)' |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 > ${DIR}/synonymous.bed

##-------------------
## output individual genotypes for qualifying variants
${BCFTOOLS} view --samples-file ids_cases_filt -R ${DIR}/nonsynonymous.bed ${VCF} > ${DIR}/cases.ns.tmp.vcf

${VCFTOOLS} --vcf ${DIR}/cases.ns.tmp.vcf --extract-FORMAT-info GT --stdout |\
sed 's/0\/0/0/g' ${DIR}/cases.gt | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' | sed 's/1\/1/2/g' |\
sed 's/\.\/\./9/g' > ${DIR}/cases_nonsynonymous.allele.counts

${BCFTOOLS} view --samples-file ids_mgrb_phase2_filt -R ${DIR}/nonsynonymous.bed ${VCF} > ${DIR}/mgrb.ns.tmp.vcf

${VCFTOOLS} --vcf ${DIR}/mgrb.ns.tmp.vcf --extract-FORMAT-info GT --stdout |\
sed 's/0\/0/0/g' ${DIR}/cases.gt | sed 's/1\/0/1/g' | sed 's/0\/1/1/g' | sed 's/1\/1/2/g' |\
sed 's/\.\/\./9/g' > ${DIR}/mgrb_nonsynonymous.allele.counts

##-------------
## use bcftools instead
${BCFTOOLS} query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t[%GT\t]\n' $(basename $VCF ".vcf.gz").filt.vcf.gz \
-o ${ODIR}/${NAME}.filt.GT.tmp

# output header(bcftools header annoying)
${BCFTOOLS} query -l $(basename $VCF ".vcf.gz").filt.vcf.gz | datamash transpose |\
awk -v OFS='\t' '{print "CHROM", "POS", "ID", "REF", "ALT", $0}' |\
cat - ${ODIR}/${NAME}.filt.GT.tmp

##-------------------
## collapse counts by gene


#rm -rf ${DIR}/*tmp*
