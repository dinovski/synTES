#!/bin/bash

## case/control qual filtering (from Mike Guo)
## https://github.com/mhguo1/TRAPD/blob/master/README.md
## extract qual scores to determine best cutoff: compare correlation btwn, cases and controls
## no VQSLOD score in targeted seq
## see READMEqc for DP filter

ODIR=/data2/dina/ADPD/PDSEQ/results/QC
VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools

mkdir -p ${ODIR}

CASE_VCF=/data2/dina/ADPD/PDSEQ/analysis/gatk_new/vcfs/SeattleSeqAnnotation138.pd_all.hc.snps.indels.pass.norel.target.cases.snpeff.vep.vcf.gz
CONTROL_VCF=/data2/dina/ADPD/pd_files/gnomad.exomes.r2.1.sites.adpd.vcf.gz

VCF=${CASE_VCF}

${VCFTOOLS} --gzvcf ${VCF} --min-alleles 2 --max-alleles 2 --minGQ 30 --minDP 15 \
--get-INFO AC --get-INFO AN --get-INFO QD --get-INFO MQ --get-INFO BaseQRankSum --get-INFO FG --get-INFO GL \
--stdout | grep "synonymous" | cut -f3,4,10 --complement | sort -k1,1 -k2n,2 | uniq |\
awk -v OFS='\t' 'BEGIN{print "CHROM","POS","AC","AN","QD","MQ","BaseQRankSum","gene"} ; {print $0}' > ${ODIR}/case.synon.txt

## AC0 filter: GQ < 20; DP < 10; and AB < 0.2 for het calls (ie. if filter=AC0, exclude)
${VCFTOOLS} --gzvcf ${CONTROL_VCF} --min-alleles 2 --max-alleles 2 --remove-filtered-all \
--get-INFO controls_AC_nfe --get-INFO controls_AN_nfe --get-INFO QD --get-INFO MQ --get-INFO BaseQRankSum --get-INFO vep \
--stdout > ${ODIR}/gnomad.table.txt

grep "synonymous" ${ODIR}/gnomad.table.txt | cut -d'|' -f 1,4 | tr '|' '\t' | cut -f3,4,10 --complement | sort -k1,1 -k2n,2 | uniq |\
awk -v OFS='\t' 'BEGIN{print "CHROM", "POS", "controls_AC_nfe", "controls_AN_nfe", "QD", "MQ", "BaseQRankSum", "gene"} ; {print $0}' > ${ODIR}/gnomad.synon.txt

#QDfilter.R
