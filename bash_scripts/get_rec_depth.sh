#!/bin/bash
workdir=$1
sample=$2
phage1=$3
phage2=$4
timelist=$5

echo "Recover positions and depths for $sample discordant pairs"

while IFS= read -r line
do
	time=${line#*_t}
	cd $workdir/RawReads/$line

	echo "Depth for $sample at time $time"

	samtools view -H $sample\_on_combo_trimmed.sort.bam | \
	    cat - $sample\_$phage1\_$phage2\_recombinant_discordant.sam | \
	    samtools view -bo $sample\_$phage1\_$phage2\_recombinant_discordant.bam -
	samtools sort -o $sample\_$phage1\_$phage2\_recombinant_discordant.sorted.bam $sample\_$phage1\_$phage2\_recombinant_discordant.bam
	samtools index $sample\_$phage1\_$phage2\_recombinant_discordant.sorted.bam
	samtools depth -a $sample\_$phage1\_$phage2\_recombinant_discordant.sorted.bam > $sample\_$phage1\_$phage2\_recombinant_discordant_depth.txt
	echo "Written: $sample\_$phage1\_$phage2\_recombinant_discordant_depth.txt"
	echo "Positions for $sample at time $time"
	samtools view -H $sample\_on_combo_trimmed.sort.bam| \
	    cat - $sample\_$phage1\_$phage2\_recombinant_discordant.sam |samtools view -f 64 - \
	    | awk -F'\t' 'BEGIN{OFS="\t"} {
	        mate_chr = ($7 == "=") ? $3 : $7
	        print $3, $4, mate_chr, $8
	    }' > $sample\_$phage1\_$phage2\_discordant_pairs_table.txt
	echo "Written: $sample\_$phage1\_$phage2\_discordant_pairs_table.txt"
done<"$workdir/$timelist"
