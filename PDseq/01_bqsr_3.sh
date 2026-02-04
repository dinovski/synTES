#!/bin/bash

GATK=/data2/dina/resources/gatk/gatk-4.0.11.0/gatk

FASTA=/data2/genomes/hg19/Homo_sapiens_assembly19.fasta
TARGET_BED=/data2/dina/ADPD/pd_files/adpd_targets.nochr.bed

BAM_DIR=/data2/dina/ADPD/PDSEQ/data/BAMS
DIR=/data2/dina/ADPD/PDSEQ/analysis/gatk_new

## not recommended to do BQSR on small datasets (fewer than 100M total bases (total_reads * read_len), ideally per read group)
## all are > 100M but not if restricted to variants in target region
## for f in $(ls /data2/dina/ADPD/PDSEQ/data/QC/*/*bam.summary);do cat $f | head -n1 ;done | cut -d':' -f2 | sed 's/^[ \t]*//' | awk '{print $1*75}' | awk '(awk $1> 1*10^8)' | wc -l
## see tot_depth.txt: 17 samples do not meet this threshold
## WH_1023_1_WH_1023_1 and WH_1122_1_WH_1122_1 have much lower coverage than most samps

## BQSR: Read Group is basic data unit so no need to run on merged BAM
## https://software.broadinstitute.org/gatk/documentation/article.php?id=1247

round=3

mkdir -p ${DIR}/recal_bams
mkdir -p ${DIR}/recal_bams/round${round}
ODIR=${DIR}/recal_bams/round${round}

for bam in $(ls ${BAM_DIR}/round${round}/*bam);do
	NAME=$(basename ${bam} ".bam")
	## BQSR first pass
	${GATK} BaseRecalibrator -R ${FASTA} -I ${bam} \
        --intervals ${TARGET_BED} --interval-padding 100 \
        --known-sites /data2/dina/resources/gatk/bundle/b37/dbsnp_138.b37.excluding_sites_after_129.vcf.gz \
        --known-sites /data2/dina/resources/gatk/bundle/b37/1000G_phase1.indels.b37.vcf.gz \
        --known-sites /data2/dina/resources/gatk/bundle/b37/Mills_and_1000G_gold_standard.indels.b37.vcf.gz \
        -O ${ODIR}/${NAME}_recal_pass1.table

        ## formerly PrintReads
	${GATK} ApplyBQSR -R ${FASTA} -I ${bam} \
	--bqsr-recal-file ${ODIR}/${NAME}_recal_pass1.table \
	-O ${ODIR}/${NAME}.recal.pass1.bam

	## BaseRecalibrator does not take the -bqsr parameter. To generate 2nd recalibration table, use the recal BAM
	## BQSR second pass
	${GATK} BaseRecalibrator -R ${FASTA} -I ${ODIR}/${NAME}.recal.pass1.bam \
        --intervals ${TARGET_BED} --interval-padding 100 \
        --known-sites /data2/dina/resources/gatk/bundle/b37/dbsnp_138.b37.excluding_sites_after_129.vcf.gz \
        --known-sites /data2/dina/resources/gatk/bundle/b37/1000G_phase1.indels.b37.vcf.gz \
        --known-sites /data2/dina/resources/gatk/bundle/b37/Mills_and_1000G_gold_standard.indels.b37.vcf.gz \
        -O ${ODIR}/${NAME}_recal_pass2.table

	${GATK} ApplyBQSR -R ${FASTA} -I ${ODIR}/${NAME}.recal.pass1.bam \
	--bqsr-recal-file ${ODIR}/${NAME}_recal_pass2.table \
	-O ${ODIR}/${NAME}.recal.pass2.bam

	## compare outputs
	${GATK} AnalyzeCovariates \
	--before-report-file ${ODIR}/${NAME}_recal_pass1.table \
	--after-report-file ${ODIR}/${NAME}_recal_pass2.table \
	--plots-report-file ${ODIR}/${NAME}_bqsr.pdf
done

## use first pass BAM file for downstream processing; 2nd is for QC only





