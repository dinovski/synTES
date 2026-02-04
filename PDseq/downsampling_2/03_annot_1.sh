#!/bin/bash

## add functional annotations, GQ/Q filter, separate biallelic/multiallelic

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
SNPEFF=/data2/dina/resources/snpEff/SnpSift_4.3t/snpEff/

VEP=/data2/dina/resources/ensembl-vep/vep
VEP_DB=/data2/dbase/vep/
CADD_DB=/data2/dbase/cadd
GERP_DB=/data2/dbase/gerp

FASTA=/data2/dina/dbase/hg19/Homo_sapiens_assembly19.fasta
TARGET_BED=/data2/dina/ADPD/pd_files/adpd_targets.nochr.bed

DIR=/data2/dina/ADPD/PDSEQ/analysis/gatk_new/downsampling_2/vcfs/

## seattleseq annotated VCF (cases and hapmap) https://snp.gs.washington.edu/SeattleSeqAnnotation138/
VCF=${DIR}/pd_all.hc.snps.indels.pass.target.ss138.vcf.gz

## annotate with snpEff
java -Xmx4g -jar ${SNPEFF}/snpEff.jar GRCh37.75 ${VCF} | bgzip -c > ${DIR}/$(basename ${VCF} ".vcf.gz").snpeff.vcf.gz

## annotate with VEP:
VCF=${DIR}/$(basename ${VCF} ".vcf.gz").snpeff.vcf.gz

${VEP} -i ${VCF} --assembly GRCh37 --cache --offline \
--dir ${VEP_DB} --dir_plugins ${VEP_DB}/Plugins \
--sift s --polyphen s --variant_class --af_esp --af_1kg --af_gnomad \
--force_overwrite --vcf --compress_output gzip -o ${DIR}/$(basename ${VCF} ".vcf.gz").vep.vcf.gz

echo "exclude GQ<30 and Q<50"
## normalize/left-align indels and split multiallelics
${VCFTOOLS} --gzvcf ${DIR}/$(basename ${VCF} ".vcf.gz").vep.vcf.gz \
--minGQ 30 --minQ 50 --recode --recode-INFO-all --stdout |\
bcftools norm -m -any -f ${FASTA} - --check w |\
bcftools view -m2 -v snps,indels -Oz - -o ${DIR}/$(basename ${VCF} ".vcf.gz").vep.multiallelic.vcf.gz

## left-align indels, biallelic only
${VCFTOOLS} --gzvcf ${DIR}/$(basename ${VCF} ".vcf.gz").vep.vcf.gz \
--minGQ 30 --minQ 50 --recode --recode-INFO-all --stdout |\
bcftools norm -f ${FASTA} - --check w |\
bcftools view -m2 -M2 -v snps,indels -Oz - -o ${DIR}/$(basename ${VCF} ".vcf.gz").vep.biallelic.vcf.gz


