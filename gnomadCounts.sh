
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
DIR=/data2/dina/ADPD/MSA/

##-----------------------
## get table of gnomad EAS
## 'PASS' variants include those that pass the AC0 filter: GQ < 20; DP < 10; and AB < 0.2 for het calls (ie. if filter=AC0, exclude)
VCF=/data2/dina/ADPD/pd_files/gnomad/gnomad.exomes.r2.1.sites.adpd.multiallelic.vcf.gz

## east asian
${BCFTOOLS} view ${VCF} -f 'PASS' |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%REF\t%ALT\t%AC_eas\t%AN_eas\n' - |\
bgzip -c > ${DIR}/data/gnomad.exomes.r2.1.eas.adpd.tab.gz

tabix -s1 -b2 -e2 ${DIR}/data/gnomad.exomes.r2.1.eas.adpd.tab.gz

echo '##INFO=<ID=AC_eas,Number=1,Type=Integer,Description="Allele count gnomAD eas">
##INFO=<ID=AN_eas,Number=A,Type=Integer,Description="Allele number gnomAD eas">' > ${DIR}/data/gnomad.eas.annots.hdr

## non-neuro east asian japanese
${BCFTOOLS} view ${VCF} -f 'PASS' |\
${BCFTOOLS} query -f '%CHROM\t%POS\t%REF\t%ALT\t%non_neuro_AC_eas_jpn\t%non_neuro_AN_eas_jpn\n' - |\
bgzip -c > ${DIR}/data/gnomad.exomes.r2.1.noneuro_eas_jpn.adpd.tab.gz

tabix -s1 -b2 -e2 ${DIR}/data/gnomad.exomes.r2.1.noneuro_eas_jpn.adpd.tab.gz

echo '##INFO=<ID=non_neuro_AC_eas_jpn,Number=1,Type=Integer,Description="Allele count gnomAD non_neuro_eas_jpn">
##INFO=<ID=non_neuro_AN_eas_jpn,Number=A,Type=Integer,Description="Allele number gnomAD non_neuro_eas_jpn">' > ${DIR}/data/gnomad.noneuro_eas_jpn.annots.hdr



