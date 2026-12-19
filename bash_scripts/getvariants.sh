#!/bin/bash

prefix=$1
workdir=/mnt/d/Research/WhitesonCollab/Data
reference=$workdir/references/$2
outdir=$workdir/variants
aligndir=$workdir/alignments
bed1=$aligndir/$prefix\_bob.bed
bed2=$aligndir/$prefix\_car.bed
inbam=$aligndir/$prefix\_plasmidsaurus_unmasked.sort.bam

gatk AddOrReplaceReadGroups \
       I=$inbam \
       O=$aligndir/$prefix\_wgroups.bam \
       RGID=1 \
       RGLB=lib1 \
       RGPL=ILLUMINA \
       RGPU=unit1 \
       RGSM=bob

inbam=$aligndir/$prefix\_wgroups.bam
samtools index $inbam
gatk --java-options "-Xmx4g" HaplotypeCaller  \
   -R $reference \
   -I $inbam \
   -ploidy 1 \
   -O $outdir/$prefix\_output.g.vcf.gz
bcftools view -R $bed1 $outdir/$prefix\_output.g.vcf.gz -o $outdir/$prefix\_bob.vcf.gz -O z
bcftools view -R $bed2 $outdir/$prefix\_output.g.vcf.gz -o $outdir/$prefix\_car.vcf.gz -O z
