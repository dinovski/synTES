#!/bin/bash

## output positive and negative control variants for genes of interest for missense edgotyping experiments
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
SNPEFF=/data2/dina/resources/SnpEff/SnpSift_4.3t/snpEff/

CLINVAR=/data2/dina/dbase/clinvar/clinvar.vcf.gz
GNOMAD=/data2/dina/ADPD/pd_files/gnomad/gnomad.exomes.r2.1.sites.adpd.biallelic.vcf.gz

ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/scripts/edgotyping

## output clinvar to exclude from gnomad
zcat ${CLINVAR} | grep -v "#" | awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 | uniq > ${ODIR}/clinvar.bed

${BCFTOOLS} query ${CLINVAR} -f '%GENEINFO\n' | tr ':' '\t' | cut -f1 | sort | uniq | wc -l
#11189 total genes in clinvar
${BCFTOOLS} query ${CLINVAR} -f '%GENEINFO\n' | tr ':' '\t' | cut -f1 | sort | uniq | grep -wf ${ODIR}/edgotyping_genes.txt | wc -l
#108/150 targeted genes in clinvar

## clinvar pathogenic, germline only (ORIGIN = 1)
${BCFTOOLS} query ${CLINVAR} -f '%CHROM\t%POS\t%ORIGIN\t%CLNVC\t%CLNSIG\t%GENEINFO\n' |\
cut -d'|' -f1,2 | tr '|' '\t' | awk '($3 == 1)' |\
awk '($4=="single_nucleotide_variant")' | egrep "Pathogenic|Likely_pathogenic" |\
awk -v OFS='\t' '{print $1,$2-1,$2}' | sort -k1,1 -k2n,2 | uniq > ${ODIR}/clinvar_pathogenic.bed

${BCFTOOLS} view -T ${ODIR}/clinvar_pathogenic.bed ${CLINVAR} > ${ODIR}/clinvar.tmp.vcf

## more vars in vcf due to multiallelic sites
wc -l ${ODIR}/clinvar_pathogenic.bed
grep -v "#" ${ODIR}/clinvar.tmp.vcf | wc -l

java -Xmx6g -jar ${SNPEFF}/snpEff.jar GRCh37.75 ${ODIR}/clinvar.tmp.vcf |\
bgzip -c > ${ODIR}/$(basename ${CLINVAR} ".vcf.gz").snpeff.vcf.gz

## RS and GENEINFO use "|" delim;
## extract variants to decrease VCF file size for snpeff annotation
## clinvar includes indels annotated as SNVs...
## multiallelic sites with diff annotations > re-select pathogenic SNVs

${BCFTOOLS} query ${ODIR}/$(basename ${CLINVAR} ".vcf.gz").snpeff.vcf.gz -f '%CHROM\t%POS\t%REF\t%ALT\t%ALLELEID\t%CLNHGVS\t%CLNVC\t%CLNSIG\t%ANN\n' |\
awk '($3!="." && $4!=".")' |  cut -d'|' -f 1,2,4,11 | awk '($7 == "single_nucleotide_variant")' | egrep "Pathogenic|Likely_pathogenic" |\
tr '|' '\t' | cut -f 9 --complement | grep -wf ${ODIR}/edgotyping_genes.txt - |\
awk -v OFS='\t' 'BEGIN{print "CHROM", "POS", "REF", "ALT", "ALLELEID", \
"CLNHGVS", "CLNVC", "CLNSIG", "SNPEFF_ANN", "GENE", "AACHG"} ; {print $0}' > ${ODIR}/clinvar_pathogenic_controls.txt

## genes with no clinvar pathogenic
cut -f 10 ${ODIR}/clinvar_pathogenic.txt | grep -f - -v ${ODIR}/edgotyping_genes.txt
#42/150 have pathogenic germline SNV

## output clinvar pathogenic snvs in target gene list for reference
${BCFTOOLS} view -f 'PASS' --types snps ${GNOMAD} -T ${ODIR}/clinvar_pathogenic.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%REF\t%ALT\t%ID\t%AC\t%AN\t%nhomalt\t%controls_AC_nfe\t%controls_AN_nfe\t%controls_nhomalt_nfe\t%popmax\t%AC_popmax\t%AN_popmax\t%nhomalt_popmax\t%vep\n' |\
cut -d'|'  -f 1,2,4,12 | tr '|' '\t'  | cut -f 16 --complement |\
grep -wf ${ODIR}/edgotyping_genes.txt |\
awk -v OFS='\t' 'BEGIN{print "CHROM", "POS", "REF", "ALT", "ID", "AC", "AN", "nhomalt", "controls_AC_nfe", "controls_AN_nfe",\
"controls_nhomalt_nfe", "popmax", "AC_popmax", "AN_popmax", "nhomalt_popmax", "VEP", "GENE", "HGVSp"} ; {print $0}' > ${ODIR}/gnomad_clinvar.txt

##------------------
## negative controls: gnomAD common variants: ideally variants with most homozygous inds
${BCFTOOLS} view -f 'PASS' --types snps ${GNOMAD} -T ^${ODIR}/clinvar.bed |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%REF\t%ALT\t%ID\t%AC\t%AN\t%nhomalt\t%controls_AC_nfe\t%controls_AN_nfe\t%controls_nhomalt_nfe\t%popmax\t%AC_popmax\t%AN_popmax\t%nhomalt_popmax\t%vep\n' |\
awk '($6/$7) >= 0.05' | cut -d'|'  -f 1,2,4,12 | tr '|' '\t'  | cut -f 16 --complement |\
egrep -v "synonymous_variant|UTR|intron|upstream|downstream" > ${ODIR}/gnomad_common.txt

## genes of interest not in gnomad list
grep -wf ${ODIR}/edgotyping_genes.txt ${ODIR}/gnomad_common.txt | cut -f 17 | sort | uniq | grep -f - -v ${ODIR}/edgotyping_genes.txt

#64/150 genes with common nonsynonymous variant

grep -wf ${ODIR}/edgotyping_genes.txt ${ODIR}/gnomad_common.txt |\
awk -v OFS='\t' 'BEGIN{print "CHROM", "POS", "REF", "ALT", "ID", "AC", "AN", "nhomalt", "controls_AC_nfe", "controls_AN_nfe",\
"controls_nhomalt_nfe", "popmax", "AC_popmax", "AN_popmax", "nhomalt_popmax", "VEP", "GENE", "HGVSp"} ; {print $0}' > ${ODIR}/gnomad_common_controls.txt

#rm -rf ${ODIR}/clinvar.tmp.vcf
