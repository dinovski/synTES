#!/bin/bash

BCFTOOLS=/data2/dina/resources/bcftools/bcftools

ODIR=/data2/dina/ADPD/MSA/results/

## combine case and JMorp sites, update allele counts
## both case and jmorp VCFs were filtered to include PDseq target regions only
MSA_VCF=/data2/dina/ADPD/MSA/results/msa.allele.counts.info.pd_sites.vcf.gz

## qual filtered biallelic SNVs only
JMORP_VCF=/data2/dina/ADPD/jmorp/tommo-4.7kjpn-20190826-af_snvall-autosome.filt.pd_sites.vcf.gz

${BCFTOOLS} concat -a ${MSA_VCF} ${JMORP_VCF} | bgzip -c > ${ODIR}/msa_jmorp.vcf.gz

## collapse shared sites and add case, control, and JMorp allele counts
${BCFTOOLS} norm -m+ /data2/dina/ADPD/MSA/results/msa_jmorp.vcf.gz |\
${BCFTOOLS} annotate -a /data2/dina/ADPD/MSA/results/msa.allele.counts.cases.pd_sites.tab.gz -h ${ODIR}/msa_cases.annots.hdr \
-c CHROM,POS,REF,ALT,AC_cases,AN_cases - |\
${BCFTOOLS} annotate -a /data2/dina/ADPD/MSA/results/msa.allele.counts.controls.pd_sites.tab.gz -h ${ODIR}/msa_controls.annots.hdr \
-c CHROM,POS,REF,ALT,AC_controls,AN_controls - |\
${BCFTOOLS} annotate -a /data2/dina/ADPD/jmorp/tommo-4.7kjpn-20190826-af_snvall-autosome.tab.gz \
-c CHROM,POS,REF,ALT,AC_jmorp,AN_jmorp -h /data2/dina/ADPD/jmorp/tommo-4.7kjpn-20190826-af_snvall-autosome.hdr - \
-Oz -o ${ODIR}/msa_jmorp.annot.vcf.gz



