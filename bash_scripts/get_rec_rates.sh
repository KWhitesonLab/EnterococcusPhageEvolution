#!/bin/bash
workdir=$1
sample=$2
phage1=$3
phage2=$4
timelist=$5

echo "Estimate recombination rates for sample: $sample"

TSV=$workdir/recombination_rate/$sample\_$phage1\_$phage2\_recombination.tsv
printf "Sample\tTime\tSplitCount\tDiscordantCount\t${phage1}Total\t${phage2}Total\tTotalReads\n" > $TSV

while IFS= read -r line
do
	time=${line#*_t}
	cd $workdir/RawReads/$line
	samtools view -F 2048 $sample\_on_combo_trimmed.sort.bam | awk -F'\t' '
		{
			ref = $3
			for (i = 12; i <= NF; i++) {
				if ($i ~ /^SA:Z:/) {
					split($i, sa, ":")
					split(sa[3], parts, ",")
					if (parts[1] != ref && parts[1] != "*") print $0
				}
			}
		}' > $sample\_split_reads.sam
	#get discordant reads
	samtools view -f 1 -F 14 $sample\_on_combo_trimmed.sort.bam | awk -F'\t' '$7 != "=" && $7 != "*"' > $sample\_discordant_pairs.sam
	awk -F'\t' -v p1="$phage1" -v p2="$phage2" 'NR==FNR {
		if ($3 == p1 || $3 == p2) reads[$1] = reads[$1] " " $3
		next
	}
	($1 in reads && reads[$1] ~ p1 && reads[$1] ~ p2 && ($3 == p1 || $3 == p2))' \
	$sample\_discordant_pairs.sam $sample\_discordant_pairs.sam > $sample\_$phage1\_$phage2\_recombinant_discordant.sam

	split_count=$(grep -c "" $sample\_split_reads.sam)
	discordant_count=$(grep -c "" $sample\_$phage1\_$phage2\_recombinant_discordant.sam)
	samtools index $sample\_on_combo_trimmed.sort.bam 
	phage1_count=$(samtools idxstats $sample\_on_combo_trimmed.sort.bam | awk -F'\t' -v p1="$phage1" '$1 == p1 {print $3}')
	phage2_count=$(samtools idxstats $sample\_on_combo_trimmed.sort.bam | awk -F'\t' -v p2="$phage2" '$1 == p2 {print $3}')
	total_reads=$((phage1_count + phage2_count))

	printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$sample" "$time" "$split_count" "$discordant_count" "$phage1_count" "$phage2_count" "$total_reads">> "$TSV"
done<"$workdir/$timelist"
