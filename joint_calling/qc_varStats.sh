
## QC filtered variant counts by VEP functional effect (canonical only)
FILE=/data2/dina/ADPD/PDSEQ/joint_calling/results/jointcall.txt

#head -n1 $FILE | datamash transpose | cat -n
# $6=joint; $8=AC cases; $10=AC mgrb; $12=AC CEU; $16=AC nfe NN
#sed 1d $FILE | awk '($8 > 0)' | cut -f 28 | sed 's/&/,/g' | cut -d',' -f1 | sort | uniq

## not clear if 98 CEU in gnomAD non-neuro (if so, set $12==0)
## note: total variants include UTR/intronic/in-frame/noncoding/upstream
echo "total variants cases/MGRB: $(sed 1d $FILE | awk '$6>0' | wc -l)"
echo "total SNPs: $(sed 1d $FILE | awk '(length($3)<2 && length($4)<2)' | wc -l)"
echo "total indels: $(sed 1d $FILE | awk '(length($3)>1 || length($4)>1)' | wc -l)"
echo "total also in gnomad NFE non-neuro: $(sed 1d $FILE | awk '$6>0 && $16>0' | wc -l)"
echo "total also in dbSNP 150: $(sed 1d $FILE | awk '$6>0 && $29~"rs"' | wc -l)"
echo "total not in gnomad: $(sed 1d $FILE | awk '$6>0 && $16<1' | wc -l)"
echo "total not in gnomad that are singletons: $(sed 1d $FILE | awk '$6==1 && $16<1' | wc -l)"
echo "total joint singletons: $(sed 1d $FILE | awk '$6==1' | wc -l)"
echo "total joint singletons in gnomad: $(sed 1d $FILE | awk '$6==1 && $16>0' | wc -l)"
echo ""
echo "CEU AC>0"
echo "total variants in CEU only: $(cat $FILE | awk '$12>0 && $8<1 && $10<1' | wc -l)"
echo "total variants in CEU only and gnomAD NFE non neuro: $(cat $FILE | awk '$12>0 && $8<1 && $10<1' | awk '$16>0' | wc -l)"
echo ""
echo "cases AC>0"
echo "total variants: $(sed 1d $FILE | awk '($8>0)' | wc -l)"
echo "total variants in joint callset in cases only: $(sed 1d $FILE | awk '($8>0 && $10<1 && $12<1)' | wc -l)"
echo "total variants in cases only and gnomAD NFE non neuro: $(cat $FILE | awk '$8>0 && $10<1 && $12<1' | awk '$16>0' | wc -l)"
echo "total singletons AC=1 cases & AC=1 in joint callset: $(sed 1d $FILE | awk '($6==1 && $8==1)' | wc -l)"
echo "total singletons in gnomad: $(sed 1d $FILE | awk '($6==1 && $8==1 && $16>0)' | wc -l)"
echo "total synonymous variants: $(sed 1d $FILE | awk '($8 > 0)' | cut -f 28 | sed 's/&/,/g' | cut -d',' -f1 | awk '($1=="synonymous_variant")'|wc -l)"
echo "total nonsynonymous variants: $(sed 1d $FILE | awk '($8 > 0)' | cut -f 28 | sed 's/&/,/g' | cut -d',' -f1|awk '($1=="missense_variant"||$1~"splice_acceptor"||$1~"splice_donor"||$1=="frameshift_variant"||$1=="start_lost"||$1=="stop_gained"||$1=="stop_lost"||$1=="protein_altering_variant")' | wc -l)"
echo "total missense variants: $(sed 1d $FILE | awk '($8 > 0)' | cut -f 28 | sed 's/&/,/g' | cut -d',' -f1 | awk '($1=="missense_variant")' | wc -l)"
echo "total nonsense variants: $(sed 1d $FILE | awk '($8 > 0)' | cut -f 28 | sed 's/&/,/g' | cut -d',' -f1 | awk '($1=="stop_gained")' | wc -l)"
echo "total splice variants: $(sed 1d $FILE | awk '($8 > 0)' | cut -f 28 | sed 's/&/,/g' | cut -d',' -f1 | awk '$1~"splice_acceptor"||$1~"splice_donor"' | wc -l)"
echo "total frameshift variants: $(sed 1d $FILE | awk '($8 > 0)' | cut -f 28 | sed 's/&/,/g' | cut -d',' -f1 | awk '($1=="frameshift_variant")' | wc -l)"
echo ""
echo "MGRB AC>0"
echo "total variants: $(sed 1d $FILE | awk '($10>0)' | wc -l)"
echo "total variants in joint callset in mgrb only: $(sed 1d $FILE | awk '($10>0 && $8<1 && $12<1)' | wc -l)"
echo "total variants in mgrb only and gnomAD NFE non neuro: $(cat $FILE | awk '$10>0 && $8<1 && $12<1' | awk '$16>0' | wc -l)"
echo "total singletons AC=1 mgrb & AC=1 in joint callset: $(sed 1d $FILE | awk '($6==1 && $10==1)' | wc -l)"
echo "total singletons in gnomad: $(sed 1d $FILE | awk '($6==1 && $10==1 && $16>0)' | wc -l)"
echo "total synonymous variants: $(sed 1d $FILE | awk '($10>0)' | cut -f 28 | sed 's/&/,/g' | cut -d',' -f1 | awk '($1=="synonymous_variant")'|wc -l)"
echo "total nonsynonymous variants: $(sed 1d $FILE | awk '($10>0)' | cut -f 28 | sed 's/&/,/g' | cut -d',' -f1|awk '($1=="missense_variant"||$1~"splice_acceptor"||$1~"splice_donor"||$1=="frameshift_variant"||$1=="start_lost"||$1=="stop_gained"||$1=="stop_lost"||$1=="protein_altering_variant")' | wc -l)"
echo "total missense variants: $(sed 1d $FILE | awk '($10>0)' | cut -f 28 | sed 's/&/,/g' | cut -d',' -f1 | awk '($1=="missense_variant")' | wc -l)"
echo "total nonsense variants: $(sed 1d $FILE | awk '($10>0)' | cut -f 28 | sed 's/&/,/g' | cut -d',' -f1 | awk '($1=="stop_gained")' | wc -l)"
echo "total splice variants: $(sed 1d $FILE | awk '($10>0)' | cut -f 28 | sed 's/&/,/g' | cut -d',' -f1 | awk '$1~"splice_acceptor"||$1~"splice_donor"' | wc -l)"
echo "total frameshift variants: $(sed 1d $FILE | awk '($10>0)' | cut -f 28 | sed 's/&/,/g' | cut -d',' -f1 | awk '($1=="frameshift_variant")' | wc -l)"
