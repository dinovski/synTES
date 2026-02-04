#!/bin/bash

export PYTHONPATH="$PYTHONPATH:/data2/dina/resources/rseqc/RSeQC-2.6.4/lib/python2.7/site-packages/"
RSEQC=/data2/dina/resources/rseqc/RSeQC-2.6.4/scripts
PICARD=/data2/dina/resources/picard-tools/picard-2.18.17/picard.jar

TARGET_BED=/data2/dina/ADPD/pd_files/adpd_targets.nochr.bed

BAM_DIR=/data2/dina/ADPD/PDSEQ/analysis/gatk_new/downsampling_2/bams
ODIR=/data2/dina/ADPD/PDSEQ/results/downsampling_2/QC

mkdir -p ${ODIR}
mkdir -p ${ODIR}/round1
mkdir -p ${ODIR}/round2
mkdir -p ${ODIR}/round3


## get coverage of target regions, after downsampling (dedup simply updates duplicate flag)
for round in $(seq 1 3);do
    for bam in $(ls ${BAM_DIR}/round${round}/*downsample.dedup.bam);do
        NAME=$(basename ${bam} ".downsample.dedup.bam")
	if [[ ! -e ${bam}.bai ]];then
		samtools index ${bam}
	fi

	python ${RSEQC}/bam_stat.py -i ${bam} > ${ODIR}/round${round}/${NAME}.bam.stat;
	## output total, mapped, unique (mapq>30 by default)
	cat ${ODIR}/round${round}/${NAME}.bam.stat | sed -n '6p;14p;21p' > ${ODIR}/round${round}/${NAME}.bam.summary;

	## mean depth over all targets
	coverageBed -hist -a ${TARGET_BED} -b ${bam} | grep ^all > ${ODIR}/round${round}/${NAME}.covbed_all.txt;
	## per base coverage in target regions
	samtools depth -a ${bam} -b ${TARGET_BED} > ${ODIR}/round${round}/${NAME}.depth
   done

done

## NOTE: samtools depth skips alignments marked as duplicates, QC fail, etc

## avg coverage over target regions, all samps
## coverageBed
for f in $(ls ${ODIR}/*/*.covbed_all.txt);do
       NAME=$(basename $f ".covbed_all.txt")
       sed 1d $f | sed 1d |  awk -v OFS='\t' -v samp=${NAME} '{SUM+=$2*$5}END{print samp,SUM}'
done > ${ODIR}/avg_covbed.txt

## samtools
for f in $(ls ${ODIR}/*/*.depth);do
        NAME=$(basename $f ".depth")
        awk -v OFS='\t' -v samp=${NAME} '{SUM+=$3}END{print samp,SUM/NR}' ${f}
done > ${ODIR}/avg_depth.txt

## total bases in target region (to determine if BQSR suitable)
## this is a conservative estimate since we add 100bp padding to each target
for f in $(ls ${ODIR}/*/*.depth);do
        NAME=$(basename $f ".depth")
        awk -v OFS='\t' -v samp=${NAME} '{SUM+=$3}END{print samp,SUM}' ${f}
done > ${ODIR}/tot_depth.txt

## total reads after downsampling
for r in $(seq 1 3);do
    round=round${r}
    for stat in $(ls ${ODIR}/${round}/*stat);do
    NAME=$(basename $stat ".bam.stat")
    TOT=$(grep "Total records" $stat | sed -E -e 's/[[:blank:]]+/,/g' | tr ',' '_' | sed 's/:_/:/' | cut -d':' -f2)
    echo "$NAME:$TOT:$round"
    done | tr ':' '\t' > ${ODIR}/downsampled_${round}.txt
done

cat ${ODIR}/downsampled_round*txt > ${ODIR}/downsampled_all.txt
