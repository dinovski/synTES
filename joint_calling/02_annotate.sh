#!/bin/bash

## add functional annotations

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
SNPEFF=/data2/dina/resources/SnpEff/SnpSift_4.3t/snpEff/

VEP=/data2/dina/resources/ensembl-vep/vep
VEP_DB=/data2/dbase/vep/
CADD_DB=/data2/dbase/cadd
GERP_DB=/data2/dbase/gerp

FASTA=/data2/dina/dbase/hg19/Homo_sapiens_assembly19.fasta
TARGET_BED=/data2/dina/ADPD/pd_files/adpd_targets.nochr.bed

DIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/2_annotate

## seattleseq annotated VCF (cases only) https://snp.gs.washington.edu/SeattleSeqAnnotation138/
## includes ALL joint called variants
VCF=${DIR}/harvard_jointcall.snps.indels.pass.target.qual.norm.cases_hapmap.ss138.vcf.gz

## annotate with snpEff
java -Xmx4g -jar ${SNPEFF}/snpEff.jar GRCh37.75 ${VCF} | bgzip -c > ${DIR}/$(basename ${VCF} ".vcf.gz").snpeff.vcf.gz

#java -Xmx4g -jar ${SNPEFF}/SnpSift.jar dbnsfp -db ${DB_PATH} -g <genome> | bgzip -c > ${DIR}/$(basename ${VCF} ".vcf.gz").snpsift.vcf.gz

## annotate with VEP:
VCF=${DIR}/$(basename ${VCF} ".vcf.gz").snpeff.vcf.gz

${VEP} -i ${VCF} --assembly GRCh37 --cache --offline \
--dir ${VEP_DB} --dir_plugins ${VEP_DB}/Plugins \
--sift s --polyphen s --variant_class --af_esp --af_1kg --af_gnomad \
--force_overwrite --vcf --compress_output bgzip -o ${DIR}/$(basename ${VCF} ".vcf.gz").vep.vcf.gz

rm -rf ${DIR}/$(basename ${VCF} ".vcf.gz").snpeff.vcf.gz
