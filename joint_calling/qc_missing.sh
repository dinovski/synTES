## GT missingness rate in cases v. controls
VCFTOOLS=/data2/dina/resources/vcftools/vcftools_0.1.17/usr/local/bin/vcftools
PSEQ=/data2/dina/resources/plinkseq/plinkseq-0.10/pseq
BEDTOOLS=/usr/local/bin/bedtools
BCFTOOLS=/data2/dina/resources/bcftools/bcftools
FASTA=/data2/dina/dbase/hg19/Homo_sapiens_assembly19.fasta

DIR=/data2/dina/ADPD/PDSEQ/joint_calling/
ODIR=/data2/dina/ADPD/PDSEQ/joint_calling/results/QC

## full callset
FULL_VCF=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/2_annotate/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.vcf.gz

## individual/variant filtered, biallelic only; annotated
FILT_VCF=/data2/dina/ADPD/PDSEQ/joint_calling/results/VCFs/3_filter/harvard_jointcall.snps.indels.pass.target.qual.norm.all_samples.ss138.snpeff.vep.filt.annot.all.vcf.gz

${BCFTOOLS} view --samples-file ids_mgrb_phase2_filt --min-ac=1 ${FULL_VCF} |\
${BCFTOOLS} norm -m +any -f ${FASTA} - --check-ref w |\
${BCFTOOLS} view -m2 -M2 -v snps,indels - |\
${VCFTOOLS} --vcf - --missing-site --out ${ODIR}/mgrb.all

${BCFTOOLS} view --samples-file ids_cases_filt --min-ac=1 ${FULL_VCF} |\
${BCFTOOLS} norm -m +any -f ${FASTA} - --check-ref w |\
${BCFTOOLS} view -m2 -M2 -v snps,indels - |\
${VCFTOOLS} --vcf - --missing-site --out ${ODIR}/cases.all

${BCFTOOLS} view --samples-file ids_mgrb_phase2_filt --min-ac=1 ${FILT_VCF} |\
${VCFTOOLS} --vcf - --missing-site --out ${ODIR}/mgrb.filt

${BCFTOOLS} view --samples-file ids_cases_filt --min-ac=1 ${FILT_VCF} |\
${VCFTOOLS} --vcf - --missing-site --out ${ODIR}/cases.filt

#missingness.R
