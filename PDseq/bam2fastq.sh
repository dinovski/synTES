#!/bin/bash

## Broad BAMs contain all reads without loss
PICARD=/data2/dina/resources/picard-tools/picard-2.18.17/

BAM_DIR=/data2/dina/ADPD/PDSEQ/data/BAMS
DIR=/data2/dina/ADPD/PDSEQ/data/FASTQS

for r in $(seq 1 3);do
    round=round${r}
    mkdir -p ${DIR}/${round}
    for bam in $(ls ${BAM_DIR}/${round}/*.bam);do
        java -jar ${PICARD}/picard.jar SamToFastq \
        INPUT=${bam} \
	FASTQ=${DIR}/${round}/$(basename ${bam} ".bam").R1.fastq.gz
	SECOND_END_FASTQ=${DIR}/${round}/$(basename ${bam} ".bam").R2.fastq.gz \
    done
done
