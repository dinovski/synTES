#!/bin/bash

## anntotate count data with seattleseq, snpeff, VEP, and gnomAD EAS non-neuro
VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
BCFTOOLS=/usr/local/bin/bcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
SNPEFF=/data2/dina/resources/SnpEff/SnpSift_4.3t/snpEff

VEP=/data2/dina/resources/ensembl-vep/vep
VEP_DB=/data2/dbase/vep/
CADD_DB=/data2/dbase/cadd
GERP_DB=/data2/dbase/gerp

DIR=/data2/dina/ADPD/MSA/

## seattleseq137 annotation (web-only)
#NAME=501genes
#ODIR=/data2/dina/ADPD/MSA/results/501genes
#VCF=${ODIR}/SeattleSeqAnnotation138.501genes.allele.counts.info.vcf.gz

NAME=msa
ODIR=/data2/dina/ADPD/MSA/results/
VCF=${ODIR}/SeattleSeqAnnotation138.msa.allele.counts.info.vcf.gz

## keep rsIDs for final annotation
zcat ${VCF} | grep -v "#" | cut -f 1-3 | sed 's/\t/--/' | LC_ALL=C sort -t $'\t' -k1,1 > ${ODIR}/rsids.all.sorted

## annotate with snpEff; snpeff is ignoring header; modify manually for now
java -Xmx4g -jar ${SNPEFF}/snpEff.jar GRCh37.75 ${VCF} | bgzip -c > ${ODIR}/${NAME}.ss138.snpeff.vcf.gz
tabix -p vcf ${ODIR}/${NAME}.ss138.snpeff.vcf.gz

## annotate with VEP:
${VEP} -i ${ODIR}/${NAME}.ss138.snpeff.vcf.gz --assembly GRCh37 --cache --offline \
--dir ${VEP_DB} --dir_plugins ${VEP_DB}/Plugins \
--sift s --polyphen s --variant_class --af_esp --af_1kg --af_gnomad \
--force_overwrite --vcf --compress_output bgzip -o ${ODIR}/${NAME}.ss138.snpeff.vep.vcf.gz

tabix -p vcf ${ODIR}/${NAME}.ss138.snpeff.vep.vcf.gz

## annotate with control counts (gnomAD EAS_jpn_non_neuro, JMorp); inflation too high with EAS
#bcftools annotate -a ${DIR}/data/gnomad.exomes.r2.1.eas.adpd.tab.gz \
#-h ${DIR}/data/gnomad.eas.annots.hdr -c CHROM,POS,REF,ALT,AC_eas,AN_eas - \

${BCFTOOLS} annotate -a /data2/dina/ADPD/jmorp/tommo-4.7kjpn-20190826-af_snvall-autosome.tab.gz \
-h /data2/dina/ADPD/jmorp/tommo-4.7kjpn-20190826-af_snvall-autosome.hdr -c CHROM,POS,REF,ALT,AC_jmorp,AN_jmorp \
${ODIR}/${NAME}.ss138.snpeff.vep.vcf.gz |\
${BCFTOOLS}  annotate -a ${DIR}/data/gnomad.exomes.r2.1.noneuro_eas_jpn.adpd.tab.gz \
-h ${DIR}/data/gnomad.noneuro_eas_jpn.annots.hdr -c CHROM,POS,REF,ALT,non_neuro_AC_eas_jpn,non_neuro_AN_eas_jpn - \
-O z -o ${ODIR}/${NAME}.ss138.snpeff.vep.annot.vcf.gz

## cases only: filter, add rsIDs, convert missing GT to 0 in order to sum ac/an
${VCFTOOLS} --gzvcf ${ODIR}/${NAME}.ss138.snpeff.vep.annot.vcf.gz \
--get-INFO GL --get-INFO AC_cases --get-INFO AN_cases \
--get-INFO AC_controls --get-INFO AN_controls \
--get-INFO AC_jmorp --get-INFO AN_jmorp \
--get-INFO non_neuro_AC_eas_jpn --get-INFO non_neuro_AC_eas_jpn \
--get-INFO GESP --get-INFO HE --get-INFO CADD --get-INFO PH --get-INFO CG --get-INFO FG --get-INFO FD --get-INFO CSQ \
--stdout | sed 1d | cut -d'|' -f1,2 | tr '|' '\t' | cut -f21 --complement | sed 's/\t/--/' - |\
LC_ALL=C sort -t $'\t' -k1,1 | LC_ALL=C join -t $'\t' -o auto -e NA -j1 -a1 - ${ODIR}/rsids.all.sorted | sed 's/--/\t/' |\
awk -v OFS='\t' '$6=="?"{$6="0"}1' | awk -v OFS='\t' '$7=="?"{$7="0"}1' |\
awk -v OFS='\t' '$8=="?"{$8="0"}1' | awk -v OFS='\t' '$9=="?"{$9="0"}1' |\
awk -v OFS='\t' '$10=="?"{$10="0"}1' | awk -v OFS='\t' '$11=="?"{$11="0"}1' |\
awk -v OFS='\t' '$12=="?"{$12="0"}1' | awk -v OFS='\t' '$13=="?"{$13="0"}1' |\
awk -v OFS='\t' 'BEGIN{print "CHROM","POS","REF","ALT","GENE","AC_cases","AN_cases","AC_controls","AN_controls","AC_jmorp","AN_jmorp",\
"AC_eas_jpn_noneuro","AN_eas_jpn_noneuro","GESP","HE","CADD","PH","CG","FG","FD","VEP","rsID"};{print $0}' > ${ODIR}/msa.txt
