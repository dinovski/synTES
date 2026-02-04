#!/bin/bash

## updated variant calling w/ HaplotypeCaller
## https://software.broadinstitute.org/gatk/documentation/article.php?id=3893
## joint calling has higher FN rate

GATK=/data2/dina/resources/gatk/gatk-4.0.11.0/gatk
VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
BCFTOOLS=/usr/local/bin/bcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
SNPEFF=/data2/dina/resources/snpEff/SnpSift_4.3t/snpEff/

## vep annotation
VEP=/data2/dina/resources/ensembl-vep/vep
VEP_DB=/data2/dbase/vep/homo_sapiens/95_GRCh37
CADD_DB=/data2/dbase/cadd
GERP_DB=/data2/dbase/gerp

FASTA=/data2/dina/dbase/hg19/Homo_sapiens_assembly19.fasta
TARGET_BED=/data2/dina/ADPD/pd_files/adpd_targets.nochr.bed

BAM_DIR=/data2/dina/ADPD/PDSEQ/data/BAMS
DIR=/data2/dina/ADPD/PDSEQ/analysis/gatk_new/all_reads

## per sample variant calling
## HaplotypeCaller runs per-sample to generate an intermediate genomic gVCF (gVCF), which can then be used for joint genotyping of multiple samples
## default downsampling is performed by sample to 500
mkdir -p ${DIR}/gvcfs
mkdir -p ${DIR}/gvcfs/all
mkdir -p ${DIR}/vcfs

## renamed recalibrated bam files with the idea to rerun (see makeRename.sh)

for round in $(seq 1 3);do
    ODIR=${DIR}/gvcfs/round${round}
    mkdir -p ${ODIR}
    for bam in $(ls ${DIR}/recal_bams/round${round}/*.recal.pass1.bam);do
        NAME=$(basename ${bam} ".recal.pass1.bam")
        ${GATK} --java-options "-Xmx4G" HaplotypeCaller -R ${FASTA} \
        -I ${bam} \
        -L ${TARGET_BED} --interval-padding 100 \
        -ERC GVCF \
        --dbsnp '/data2/dina/resources/gatk/bundle/b37/dbsnp_138.b37.excluding_sites_after_129.vcf.gz' \
        -O ${ODIR}/${NAME}_rawLikelihoods.g.vcf
    done
done

## joint calling: https://software.broadinstitute.org/wdl/documentation/article.php?id=7614

## combine gvcfs
## https://gatkforums.broadinstitute.org/gatk/discussion/11813/how-to-consolidate-gvcfs-for-joint-calling-with-genotypegvcfs
## GenomicsDBImport (CombineGVCFs if does not work)
## can only run GenomicsDBImport on a single genomic interval (ie max one contig)

ls ${DIR}/gvcfs/round*/*vcf | awk -v FS=' ' '{print "-V",$1}' > gvcf.list
for chr in $(seq 1 22) X Y;do echo $chr;done | awk -v FS=' ' '{print "-L",$1}' > chr.list
${GATK} GenomicsDBImport $(cat gvcf.list) $(cat chr.list) --genomicsdb-workspace-path db_all --batch-size 100

## if DBI import fails:
##${GATK} CombineGVCFs -R ${FASTA} $(cat $GVCFS) -O ${DIR}/gvcfs/pd_all.hc.g.vcf
## can generate a flat multisample GVCF file from the GenomicsDB
##${GATK} SelectVariants -R ${FASTA} \
##    -V gendb://my_database \
##    -O pd_all.g.vcf

## joint genotyping
## -G StandardAnnotation -G AS_StandardAnnotation -G StandardHCAnnotation
${GATK} GenotypeGVCFs -R ${FASTA} \
    --dbsnp '/data2/dina/resources/gatk/bundle/b37/dbsnp_138.b37.excluding_sites_after_129.vcf.gz' \
    -V gendb://db_all \
    -G StandardAnnotation -new-qual \
    -O ${DIR}/gvcfs/all/pd_all.hc.rawVariants.vcf

## rename samples
#${BCFTOOLS} query -l ${DIR}/gvcfs/all/pd_all.hc.rawVariants.vcf
${BCFTOOLS} reheader --samples reheader_ids.txt ${DIR}/gvcfs/all/pd_all.hc.rawVariants.vcf -o ${DIR}/gvcfs/all/pd_all.hc.rawVariants.rename.vcf

## issues with tabix and GATK4...don't do
##bgzip ${DIR}/gvcfs/pd_all.hc.rawVariants.vcf
##tabix -p vcf ${DIR}/gvcfs/pd_all.hc.rawVariants.vcf

## hard filter variants (VQSR not appropriate for gene panels or <30 exomes)
## https://software.broadinstitute.org/gatk/documentation/article.php?id=6925

## split to SNPs and indels
${GATK} SelectVariants -R ${FASTA} -select-type SNP \
--variant ${DIR}/gvcfs/all/pd_all.hc.rawVariants.rename.vcf \
-O ${DIR}/gvcfs/all/pd_all.hc.snps.vcf

${GATK} SelectVariants -R ${FASTA} -select-type INDEL \
--variant ${DIR}/gvcfs/all/pd_all.hc.rawVariants.rename.vcf \
-O ${DIR}/gvcfs/all/pd_all.hc.indels.vcf

${VCFTOOLS} --vcf ${DIR}/gvcfs/all/pd_all.hc.snps.vcf --get-INFO "QD" --get-INFO "MQ" --get-INFO "FS" \
--get-INFO "SOR" --get-INFO "MQRankSum" --get-INFO "ReadPosRankSum" --out ${DIR}/gvcfs/all/pd_all.hc.snps

${VCFTOOLS} --vcf ${DIR}/gvcfs/all/pd_all.hc.indels.vcf --get-INFO "QD" --get-INFO "FS" --get-INFO "SOR" \
--get-INFO "InbreedCoeff" --get-INFO "ReadPosRankSum" --out ${DIR}/gvcfs/all/pd_all.hc.indels

## refine hard filters: density plots of each filter
#R 02_variantFilter_plots.R

## SNPs
${GATK} VariantFiltration -R ${FASTA} \
-V ${DIR}/gvcfs/all/pd_all.hc.snps.vcf \
-O ${DIR}/gvcfs/all/pd_all.hc.snps.filt.vcf \
--filter-expression "QD < 2.0" --filter-name "QDfilter" \
--filter-expression "MQ < 40.0" --filter-name "MQfilter" \
--filter-expression "FS > 60.0" --filter-name "FSfilter" \
--filter-expression "SOR > 3.0" --filter-name "SORfilter" \
--filter-expression "MQRankSum < -12.5" --filter-name "MQRankSumfilter" \
--filter-expression "ReadPosRankSum < -6.0" --filter-name "ReadPosRankSumfilter"

## if none of variants have MQRankSum less than -12.5, may want to refine your hard filters
#MQRankSum not defined and ReadPosRankSum not defined at many sites: only occur at variants sites that have reads that contain both reference and non-reference alleles

## indels
${GATK} VariantFiltration -R ${FASTA} \
-V ${DIR}/gvcfs/all/pd_all.hc.indels.vcf \
-O ${DIR}/gvcfs/all/pd_all.hc.indels.filt.vcf \
--filter-expression "QD < 2.0" --filter-name "QDfilter" \
--filter-expression "FS > 200.0" --filter-name "FSfilter" \
--filter-expression "ReadPosRankSum < -10.0" --filter-name "ReadPosRankSumfilter" \
--filter-expression "InbreedingCoeff < -0.8" --filter-name "InbreedingCoefffilter" \
--filter-expression "SOR > 10.0" --filter-name "SORfilter"

## evaluate callset
## https://software.broadinstitute.org/gatk/documentation/article?id=6211
## https://software.broadinstitute.org/gatk/documentation/article?id=6186

## recombine snps and indels
java -jar /data2/dina/resources/gatk/gatk_3.7/GenomeAnalysisTK.jar -T CombineVariants \
-R ${FASTA} \
--variant ${DIR}/gvcfs/all/pd_all.hc.snps.filt.vcf \
--variant ${DIR}/gvcfs/all/pd_all.hc.indels.filt.vcf \
--assumeIdenticalSamples \
-o ${DIR}/gvcfs/all/pd_all.hc.snps.indels.vcf

## keep only variants that pass all filters, GQ>30 and Q>50
awk -F '\t' '{if($0 ~ /\#/) print; else if($7 == "PASS") print}' ${DIR}/gvcfs/all/pd_all.hc.snps.indels.vcf |\
bgzip -c > ${DIR}/gvcfs/all/pd_all.hc.snps.indels.pass.vcf.gz

## variants in target region
intersectBed -u -a ${DIR}/gvcfs/all/pd_all.hc.snps.indels.pass.vcf.gz -header -b ${TARGET_BED} |\
bgzip > ${DIR}/gvcfs/all/pd_all.hc.snps.indels.pass.target.vcf.gz

echo "total variants in target region: $(zcat ${DIR}/gvcfs/all/pd_all.hc.snps.indels.pass.target.vcf.gz | grep -v "#" | wc -l)"
#6971

## off target
intersectBed -v -a ${DIR}/gvcfs/all/pd_all.hc.snps.indels.pass.vcf.gz -header -b ${TARGET_BED} |\
bgzip > ${DIR}/gvcfs/all/pd_all.hc.snps.indels.pass.off_target.vcf.gz

echo "total off-target variants: $(zcat ${DIR}/gvcfs/all/pd_all.hc.snps.indels.pass.off_target.vcf.gz | grep -v "#" | wc -l)"
#12083
