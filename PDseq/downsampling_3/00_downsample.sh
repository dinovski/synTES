#!/bin/bash

## downsample to 1 million reads/sample
GATK=/data2/dina/resources/gatk/gatk-4.0.11.0/gatk
VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
SAMTOOLS=/data2/dina/resources/samtools/samtools-1.9/samtools
PICARD=/data2/dina/resources/picard-tools/picard-2.18.17/

FASTA=/data2/genomes/hg19/Homo_sapiens_assembly19.fasta
TARGET_BED=/data2/dina/ADPD/pd_files/adpd_targets.nochr.bed

BAM_DIR=/data2/dina/ADPD/PDSEQ/data/BAMS
DIR=/data2/dina/ADPD/PDSEQ/analysis/gatk_new

mkdir -p ${DIR}/downsampling_3
mkdir -p ${DIR}/downsampling_3/bams

ODIR=${DIR}/downsampling_3/bams

for r in $(seq 1 3);do
    round=round${r}
    for stat in $(ls /data2/dina/ADPD/PDSEQ/data/QC/${round}/*stat);do
    NAME=$(basename $stat ".bam.stat")
    TOT=$(grep "Total records" $stat | sed -E -e 's/[[:blank:]]+/,/g' | tr ',' '_' | sed 's/:_/:/' | cut -d':' -f2)
    echo "$NAME.bam:$TOT:$round"
    done | tr ':' '\t' > total_${round}.txt
done

cat total_r* > total_reads.txt

## calculate downsample fraction
R --nosave
inPath='/data2/dina/ADPD/PDSEQ/analysis/scripts/downsampling_3/'
t<-read.table(paste0(inPath, "total_reads.txt"))
colnames(t)<-c("file","tot","round")
t$frac<-round(1e6/t$tot, 2)
write.table(t, file=paste0(inPath, "sampleFrac.txt"), sep='\t', quote=F, row.names=F, col.names=F)
q(save="no")

## get bam specific downsample fraction
FILE=sampleFrac.txt

for r in $(seq 1 3);do
    round=round${r}
    mkdir -p ${ODIR}/${round}
    for bam in $(cat $FILE | grep ${round} | cut -f1);do
        FRAC=$(grep -w ${bam} $FILE | cut -f4)
        if [[ ${FRAC} < 0.9 ]];then
            java -jar ${PICARD}/picard.jar DownsampleSam \
            I=${BAM_DIR}/${round}/${bam} \
            O=${ODIR}/${round}/$(basename $bam ".bam").downsample.bam \
            STRATEGY=HighAccuracy \
            P=${FRAC} \
            ACCURACY=0.0000001
        else
	    ${SAMTOOLS} sort ${BAM_DIR}/${round}/${bam} > ${ODIR}/${round}/$(basename $bam ".bam").downsample.bam
	    ${SAMTOOLS} index ${ODIR}/${round}/$(basename $bam ".bam").downsample.bam
        fi
    done
done

## Downsampling invalidates the duplicate flag
for r in $(seq 1 3);do
    round=round${r}
    for bam in $(ls ${ODIR}/${round}/*downsample.bam);do
        NAME=$(basename ${bam} ".downsample.bam").bam
        FRAC=$(grep -w ${NAME} $FILE | cut -f4)
        if [[ ${FRAC} < 0.9 ]];then
            java -jar ${PICARD}/picard.jar MarkDuplicates \
            INPUT=${bam} \
	    OUTPUT=${ODIR}/${round}/$(basename ${bam} ".downsample.bam").downsample.dedup.bam \
            CREATE_INDEX=true \
            METRICS_FILE=${ODIR}/${round}/${NAME}.md_metrics.txt
  	else
	    cp ${bam} ${ODIR}/${round}/$(basename ${bam} ".downsample.bam").downsample.dedup.bam
        fi
    done
done


samtools quickcheck -v /data2/dina/ADPD/PDSEQ/analysis/gatk_new/downsampling_3/bams/round*/*downsample.bam > ds_quickcheck
