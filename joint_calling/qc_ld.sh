
#!/bin/bash

## output LD statistics for combined synonymous/nonsynonymous SNVs

VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
PLINK=/data2/dina/resources/plink/plink_1.9/plink2

VCF=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/3_filter/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.filt.annot.cases.vcf.gz
ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/QC/ld

mkdir -p ${ODIR}

## filtered synon/nonsynon
FILE=/data2/dina/ADPD/PDSEQ/joint_calling/results/association/combined.variants.annot.filtered.txt

sed 1d $FILE | awk -v OFS='\t' '{print $1,$2-1,$2}' > ${ODIR}/tmp.variants.bed

## extract variants of interest > vcf to plink
$BCFTOOLS view ${VCF} -T ${ODIR}/tmp.variants.bed > ${ODIR}/tmp.vcf
${PLINK} --vcf ${ODIR}/tmp.vcf --double-id --snps-only --biallelic-only --make-bed --recode --out ${ODIR}/jc

## convert all rsIDs to chr:pos:ref:alt
mv ${ODIR}/jc.bim ${ODIR}/jc.tmp.bim
cat ${ODIR}/jc.tmp.bim | awk -v OFS='\t' '{print $1,$1":"$4":"$5":"$6,$3,$4,$5,$6}' > ${ODIR}/jc.bim

## squared correlation based on genotypic allele counts (versus haplotype frequencies)
## default window=1Mb
${PLINK} --bfile ${ODIR}/jc --r2 --ld-window-kb 1000 --out ${ODIR}/jc

## vcftools r^2
#$BCFTOOLS view $VCF -T ${ODIR}/tmp.variants.bed | ${VCFTOOLS} --vcf - --geno-r2 --ld-window-bp 50000 --out ${ODIR}/jc
#rm ${ODIR}/tmp.variants.bed
#echo "variants with R^2 > 0.8: $(sed 1d ${ODIR}/jc.ld | awk '($5 != "-nan" && $5 > 0.8)' | wc -l)"
#awk '($5 != "-nan" && $5 > 0.8)' ${ODIR}/joint.geno.ld > ${ODIR}/tmp.ld.variants.txt

echo "total variants: $(sed 1d $FILE | wc -l)"

sed 's/^[[:space:]]*//g' ${ODIR}/jc.ld | sed 's/[[:space:]]*$//g' |\
awk '($7 > 0.5)' > ${ODIR}/tmp.ld.variants.txt

## functional effect of variants in LD
cat $FILE | cut -f1,2,25 | sed 1d | sed 's/\t/:/' > ${ODIR}/tmp.function.txt

VARS=$(cat ${ODIR}/tmp.ld.variants.txt | wc -l)

for i in $(seq 2 ${VARS});do
var1=$(sed -n ${i}p ${ODIR}/tmp.ld.variants.txt | awk -v OFS=':' '{print $1,$2}')
var2=$(sed -n ${i}p ${ODIR}/tmp.ld.variants.txt | awk -v OFS=':' '{print $4,$5}')
vep1=$(grep $var1 ${ODIR}/tmp.function.txt)
vep2=$(grep $var2 ${ODIR}/tmp.function.txt)
echo "$vep1;$vep2"
done | tr ';' '\t' | cut -f2,4 | tr '\t' ':' > ${ODIR}/ld.function.txt

cat ${ODIR}/ld.function.txt | sort | uniq -c

OFILE=${ODIR}/ld.function.txt

echo "missense/synonymous: $(grep "missense_variant:synonymous_variant\|synonymous_variant:missense_variant" ${OFILE} | wc -l)"
echo "missense/downstream: $(grep "downstream_gene_variant:missense_variant" ${OFILE} | wc -l)"

echo "missense/missense: $(grep "missense_variant:missense_variant" ${OFILE} | wc -l)"
echo "missense/splice: $(grep "missense_variant:splice" ${OFILE} | wc -l)"

echo "synonymous/intronic splice: $(grep "splice_region_variant&intron_variant:synonymous_variant\|intron_variant:splice_region_variant&intron_variant\|splice_region_variant&intron_variant:synonymous_variant\|synonymous_variant:splice_region_variant&intron_variant" ${OFILE} | wc -l)"

echo "synonymous/synonymous: $(grep "synonymous_variant:synonymous_variant" ${OFILE} | wc -l)"
echo "synonymous/intron: $(grep "synonymous_variant:intron_variant\|intron_variant:synonymous_variant" ${OFILE} | wc -l)"
echo "synonymous/UTR: $(grep "UTR" ${OFILE} | grep -v "missense" | wc -l)"
echo "both intron: $(grep "intron_variant:intron_variant" ${OFILE} | wc -l)"
echo "both downstream: $(grep "downstream_gene_variant:downstream_gene_variant" ${OFILE} | wc -l)"

#rm -rf ${ODIR}/tmp*
