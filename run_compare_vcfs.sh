#!/bin/bash

for chrom in $(seq 1 22) X
do
	cmd="python compare_vcfs.py \
	/data/dbase/human/hg19/1000genomes/phase3/ALL.chr${chrom}.phase3_shapeit2_mvncall_integrated_v5.20130502.genotypes.vcf.gz \
	/san2/dina/ADPD/jointcalling/UG/results/hapmap.recalc.vcf.gz \
	$chrom \
	1kg_pd_hapmap_concordance.chr${chrom}.txt.DEL"
	#echo $cmd
	$cmd
done
