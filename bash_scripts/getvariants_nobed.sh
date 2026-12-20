#!/bin/bash

prefix=$1
workdir=/mnt/d/Research/WhitesonCollab/Data
reference=$workdir/references/$2
outdir=$3
aligndir=$3

inbam=$aligndir/$prefix.sort.bam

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
