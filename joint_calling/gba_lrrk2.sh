
VCF=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/3_filter/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.filt.annot.all.vcf.gz

## LRRK2 (rs34637584)/GBA (rs76763715) carriers (nonsynonymous variants MAF < 5%)
zcat $VCF | grep rs34637584 | transpose | cat -n |grep -v "0/0" | grep -v "\./\."
zcat $VCF | grep "#CHROM" | cut -f 139,320,337,359,366,374,378,388,460,646,1160,2822 | transpose

zcat $VCF | grep rs76763715| transpose | cat -n | grep -v "0/0" | grep -v "\./\."
zcat $VCF | grep "#CHROM" | cut -f 29,34,102,133,151,177,253,288,290,315,358,387,450,603,1012,1162,1182,1377,1515,1704,2294,2455,2735,3175 | transpose

