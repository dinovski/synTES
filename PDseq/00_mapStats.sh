#!/bin/bash

export PYTHONPATH="$PYTHONPATH:/data2/dina/resources/rseqc/RSeQC-2.6.4/lib/python2.7/site-packages/"
RSEQC=/data2/dina/resources/rseqc/RSeQC-2.6.4/scripts
PICARD=/data2/dina/resources/picard-tools/picard-2.18.17/picard.jar

TARGET_BED=/data2/dina/ADPD/pd_files/adpd_targets.nochr.bed
BAM_DIR=/data2/dina/ADPD/PDSEQ/data/BAMS
ODIR=/data2/dina/ADPD/PDSEQ/data/QC
DIR=/data2/dina/ADPD/PDSEQ/results/all_reads/QC

mkdir -p ${DIR}
mkdir -p ${ODIR}/round1
mkdir -p ${ODIR}/round2
mkdir -p ${ODIR}/round3

## get total & targeted coverage
for round in $(seq 1 3);do
    for bam in $(ls ${BAM_DIR}/round${round}/*bam);do
        NAME=$(basename ${bam} ".bam")
	if [[ ! -e ${bam}.bai ]];then
		samtools index ${bam}
	fi

	python ${RSEQC}/bam_stat.py -i ${bam} > ${ODIR}/round${round}/$(basename ${bam} ".bam").bam.stat;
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
done > ${DIR}/avg_covbed.txt

## samtools
for f in $(ls ${ODIR}/*/*.depth);do
        NAME=$(basename $f ".depth")
        awk -v OFS='\t' -v samp=${NAME} '{SUM+=$3}END{print samp,SUM/NR}' ${f}
done > ${DIR}/avg_depth.txt

## total bases in target region (to determine if BQSR suitable)
## this is a conservative estimate since we add 100bp padding to each target
for f in $(ls ${ODIR}/*/*.depth);do
        NAME=$(basename $f ".depth")
        awk -v OFS='\t' -v samp=${NAME} '{SUM+=$3}END{print samp,SUM}' ${f}

done > ${DIR}/tot_reads.txt

## total reads according to bam stat (for concordance with downsampled stats/plotting)
for r in $(seq 1 3);do
    round=round${r}
    for stat in $(ls ${ODIR}/${round}/*stat);do
    NAME=$(basename $stat ".bam.stat")
    TOT=$(grep "Total records" $stat | sed -E -e 's/[[:blank:]]+/,/g' | tr ',' '_' | sed 's/:_/:/' | cut -d':' -f2)
    echo "$NAME:$TOT:$round"
    done | tr ':' '\t' > ${DIR}/tot_reads_${round}.txt
done

cat ${DIR}/tot_reads_round*txt > ${DIR}/tot_reads_all.txt

## off target regions
#for round in $(seq 1 3);do
#    for bam in $(ls ${BAM_DIR}/round${round}/*bam);do
#        NAME=$(basename ${bam} ".bam")
#	jav -jar ${PICARD} CollectHsMetrics \
#	I=${bam} \
#	O=${ODIR}/round${round}/${NAME}.hs_metrics.txt \
#	BAIT_INTERVALS=${TARGET_BED} \
#	TARGET_INTERVALS=
#    done
#done

## read quality
for round in $(seq 1 3);do
    for bam in $(ls ${BAM_DIR}/round${round}/*bam);do
        NAME=$(basename ${bam} ".bam")
        python ${RSEQC}/read_quality.py -i ${bam} -o ${ODIR}/round${round}/${NAME}.read.qual
    done
done

