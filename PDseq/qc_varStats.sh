
## QC filtered variant counts by VEP functional effect
FILE=/data2/dina/ADPD/PDSEQ/results/all_reads/cases.txt

echo "cases"
echo "total variants: $(sed 1d $FILE | awk '($6 > 0)' | wc -l)"
echo "total singletons: $(sed 1d $FILE | awk '($6 == 1)' | wc -l)"

echo "total synonymous variants: $(sed 1d $FILE | awk '($6 > 0)' | awk '($25 == "synonymous_variant")' | wc -l)"

echo "total nonsynonymous variants: $(sed 1d $FILE | awk '($6 > 0)' | awk '($25 != "synonymous_variant")' | wc -l)"

echo "total missense variants: $(sed 1d $FILE | awk '($6 > 0)' | awk '($25 =="missense_variant")' | wc -l)"

echo "total nonsense variants: $(sed 1d $FILE | awk '($6 > 0)' | cut -f 25 | grep "start_lost\|stop_gained" | wc -l)"

echo "total splice variants: $(sed 1d $FILE | awk '($6 > 0)' | cut -f 25 | grep "splice" | wc -l)"

echo "total frameshift variants: $(sed 1d $FILE | awk '($6 > 0)' | cut -f 25 | grep "frameshift" | wc -l)"

