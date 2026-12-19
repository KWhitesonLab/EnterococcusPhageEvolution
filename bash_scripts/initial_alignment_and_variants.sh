# Reference Alignment and Variant Calling

# Alignments are run with bwa mem (with separate options for Nanopore and Illumina reads as outlined below)
# Variants are called with gatk without intervals defined by bed files for the community-level analysis. Variant calling takes advantage of Bob- and Car-specific bed files for Similar (sister) phage isolates with evidence of recombination. These files are built separately with scripts build_bed.R and isolate_region_alignment.sh after the initial alignment described below.

# Note on directory structure:
# The code below assumes that the raw reads for all Similar (sister) phage communities or Dissimilar (cousin) communities are together in a single folder for each time point. E.g. cousins_t0 contains all fastq files for the three starting ancestor communities at time 0. sisters_t5 includes all fastq files for the similar phages (S1M, S1I, S2M, S2I, S3M, S3I) at time 5. The time 0 naming conventions are different since the communities have not been separated by treatment yet. Time 0 folders have a unique naming convention for files, as did the t20 dissimilar phages. In the Inputs folder, there are separate file lists for each case, as needed (sisterlist.txt, cousinlist.txt, t0sisters.txt, t0cousins.txt, and cousin_t20list.txt).

# Initial Reference Alignments:
# Similar phage communities
# Relies on the list of samples/times for the "sisters" (original designation before switching to "Similar" in the final manuscript).

# 
# The following is run in each folder for each time point containing the trimmed reads for each of the "Similar" (Sister) communities (S1M, S1I, S2M, S2I, S3M, S3I). This block aligns the reads with bwa mem to a concatenated reference.
reference="combined_ref_unmasked.fa"

# Set paths
workdir=/mnt/d/Research/WhitesonCollab/Data/
ref=$workdir/references/$reference
outdir=$workdir/variants

if [ ! -d "$outdir" ]; then
mkdir "$outdir"
fi

#Index the reference
bwa index $ref

# Run in each time folder for sisters except t0
# cd $workdir/RawReads/sisters_t1 and so on.
while IFS= read -r line
do
read1=$(ls|grep $line|grep 'R1_trimmed')
read2=$(ls|grep $line|grep 'R2_trimmed')
bwa mem $ref $read1 $read2 > $line\_on_combo_trimmed.bwa.sam
samtools view -b $line\_on_combo_trimmed.bwa.sam | samtools sort > $line\_on_combo_trimmed.sort.bam
samtools depth -a $line\_on_combo_trimmed.sort.bam > $line\_on_combo_trimmed.sort.depth
rm $line\_on_combo_trimmed.bwa.sam
done<"../../sisterlist.txt"

# t0 sisters have a different naming convention and their own samplelist file (t0sisters.txt)
cd $workdir/RawReads/sisters_t0
while IFS= read -r line
do
read1=$(ls|grep $line|grep 'R1_trimmed')
read2=$(ls|grep $line|grep 'R2_trimmed')
bwa mem $ref $read1 $read2 > $line\_on_combo_trimmed.bwa.sam
samtools view -b $line\_on_combo_trimmed.bwa.sam | samtools sort > $line\_on_combo_trimmed.sort.bam
samtools depth -a $line\_on_combo_trimmed.sort.bam > $line\_on_combo_trimmed.sort.depth
rm $line\_on_combo_trimmed.bwa.sam
done<"../../t0sisters.txt"

# Variant calling (from same folders)
scriptdir=/mnt/d/Research/WhitesonCollab/scripts
reference="combined_ref_unmasked.fa"
# Prepare reference for GATK (one time only, not separately for each folder)
gatk CreateSequenceDictionary -R $workdir/references/$reference
samtools faidx $workdir/references/$reference

# Run in each time folder for sisters except t0
while IFS= read -r line
do
prefix=$line\_on_combo_trimmed
$scriptdir/getvariants_nobed.sh $prefix $reference $(pwd)
done<'../../sisterlist.txt'

cd $workdir/RawReads/sisters_t0
while IFS= read -r line
do
prefix=$line\_on_combo_trimmed
$scriptdir/getvariants_nobed.sh $prefix $reference $(pwd)
done<'../../t0sisters.txt'

# Dissimilar phage communities
# Relies on the list of samples/times for the "cousins" (original designation before switching to "Dissimilar" in the final manuscript).
# As for Similar phages, run in each folder for each time point, looping through each of the "Cousins" (C1M, C1I, C2M, C2I, C3M, C3I; note: these are relabeled C -> D in the manuscript).

# Alignment
reference="combined_cousins_ref.fa"

#Index the reference
workdir=/mnt/d/Research/WhitesonCollab/Data/
ref=$workdir/references/$reference
bwa index $ref

# Run in each time folder for cousins except t0 and t20
while IFS= read -r line
do
read1=$(ls|grep $line|grep 'R1_trimmed')
read2=$(ls|grep $line|grep 'R2_trimmed')
bwa mem $ref $read1 $read2 > $line\_on_combo_trimmed.bwa.sam
samtools view -b $line\_on_combo_trimmed.bwa.sam | samtools sort > $line\_on_combo_trimmed.sort.bam
samtools depth -a $line\_on_combo_trimmed.sort.bam > $line\_on_combo_trimmed.sort.depth
rm $line\_on_combo_trimmed.bwa.sam
done<"../../cousinlist.txt"

cd $workdir/RawReads/cousins_t20
while IFS= read -r line
do
read1=$(ls|grep $line|grep 'R1_trimmed')
read2=$(ls|grep $line|grep 'R2_trimmed')
bwa mem $ref $read1 $read2 > $line\_on_combo_trimmed.bwa.sam
samtools view -b $line\_on_combo_trimmed.bwa.sam | samtools sort > $line\_on_combo_trimmed.sort.bam
samtools depth -a $line\_on_combo_trimmed.sort.bam > $line\_on_combo_trimmed.sort.depth
rm $line\_on_combo_trimmed.bwa.sam
done<"../../cousin_t20list.txt"

# The t0 files also have a different convention and their own samplelist file (t0cousins.txt)
cd $workdir/RawReads/cousins_t0
while IFS= read -r line
do
read1=$(ls|grep $line|grep 'R1_trimmed')
read2=$(ls|grep $line|grep 'R2_trimmed')
bwa mem $ref $read1 $read2 > $line\_on_combo_trimmed.bwa.sam
samtools view -b $line\_on_combo_trimmed.bwa.sam | samtools sort > $line\_on_combo_trimmed.sort.bam
samtools depth -a $line\_on_combo_trimmed.sort.bam > $line\_on_combo_trimmed.sort.depth
rm $line\_on_combo_trimmed.bwa.sam
done<"../../t0cousins.txt"

# Variant calling (from same folders)
# Prepare reference for GATK (one time only)
gatk CreateSequenceDictionary -R $ref
samtools faidx $ref

# Run in each time folder for cousins except t0 and t20
while IFS= read -r line
do
prefix=$line\_on_combo_trimmed
$scriptdir/getvariants_nobed.sh $prefix $reference $(pwd)
done<'../../cousinlist.txt'

# cousins_t0
cd $workdir/RawReads/cousins_t0
while IFS= read -r line
do
prefix=$line\_on_combo_trimmed
$scriptdir/getvariants_nobed.sh $prefix $reference $(pwd)
done<'../../t0cousins.txt'

# cousins_t20
cd $workdir/RawReads/cousins_t20
while IFS= read -r line
do
prefix=$line\_on_combo_trimmed
$scriptdir/getvariants_nobed.sh $prefix $reference $(pwd)
done<'../../cousin_t20list.txt'

# After this stage, no downstream step relies on "T20" convention when working with the VCFs. The names are simplified to make those steps more straightforward.
while IFS= read -r line
do
mv $line\_on_combo_trimmed_output.g.vcf.gz ${line%_T20}\_on_combo_trimmed_output.g.vcf.gz
done<'../../cousin_t20list.txt'

# Note 2: The references "combined_cousins_ref.fa" and "combined_ref_unmasked.fa" are each provided with the repository.

# Isolate Alignments
# Similar Phages
#S1M
bwa mem -x ont2d ../references/combined_ref_unmasked.fa ../GoogleDrive/S1M/2023-07-07_S1M_rawreads.fastq > S1M_plasmidsaurus_unmasked.sam
samtools view -b S1M_plasmidsaurus_unmasked.sam | samtools sort > S1M_plasmidsaurus_unmasked.sort.bam
samtools depth -a S1M_plasmidsaurus_unmasked.sort.bam > S1M_plasmidsaurus_unmasked.sort.depth

#S2M
bwa mem -x ont2d ../references/combined_ref_unmasked.fa ../GoogleDrive/S2M/2023-07-14_S2M_rawreads.fastq > S2M_plasmidsaurus_unmasked.sam
samtools view -b S2M_plasmidsaurus_unmasked.sam | samtools sort > S2M_plasmidsaurus_unmasked.sort.bam
samtools depth -a S2M_plasmidsaurus_unmasked.sort.bam > S2M_plasmidsaurus_unmasked.sort.depth

#S3M
bwa mem -x ont2d ../references/combined_ref_unmasked.fa ../GoogleDrive/S3M/2023-06-23_S3M_rawreads.fastq > S3M_plasmidsaurus_unmasked.sam
samtools view -b S3M_plasmidsaurus_unmasked.sam | samtools sort > S3M_plasmidsaurus_unmasked.sort.bam
samtools depth -a S3M_plasmidsaurus_unmasked.sort.bam > S3M_plasmidsaurus_unmasked.sort.depth

#S1I
bwa mem -x ont2d ../references/combined_ref_unmasked.fa ../GoogleDrive/S1I/2023-07-14_S1I_rawreads.fastq > S1I_plasmidsaurus_unmasked.sam
samtools view -b S1I_plasmidsaurus_unmasked.sam | samtools sort > S1I_plasmidsaurus_unmasked.sort.bam
samtools depth -a S1I_plasmidsaurus_unmasked.sort.bam > S1I_plasmidsaurus_unmasked.sort.depth

#S2I
bwa mem -x ont2d ../references/combined_ref_unmasked.fa ../GoogleDrive/S2I/2023-07-07_S2I_rawreads.fastq > S2I_plasmidsaurus_unmasked.sam
samtools view -b S2I_plasmidsaurus_unmasked.sam | samtools sort > S2I_plasmidsaurus_unmasked.sort.bam
samtools depth -a S2I_plasmidsaurus_unmasked.sort.bam > S2I_plasmidsaurus_unmasked.sort.depth

#S3I
bwa mem -x ont2d ../references/combined_ref_unmasked.fa ../GoogleDrive/S3I/2023-06-23_S3I_rawreads.fastq > S3I_plasmidsaurus_unmasked.sam
samtools view -b S3I_plasmidsaurus_unmasked.sam | samtools sort > S3I_plasmidsaurus_unmasked.sort.bam
samtools depth -a S3I_plasmidsaurus_unmasked.sort.bam > S3I_plasmidsaurus_unmasked.sort.depth

#Also run the reference alignments for the plasmidsaurus references as a control
# Bob
bwa mem -x ont2d ../references/combined_ref_unmasked.fa ../GoogleDrive/Bob/2023-08-11_Bob_rawreads.fastq > Bob_plasmidsaurus_unmasked.sam
samtools view -b Bob_plasmidsaurus_unmasked.sam | samtools sort > Bob_plasmidsaurus_unmasked.sort.bam
samtools depth -a Bob_plasmidsaurus_unmasked.sort.bam > Bob_plasmidsaurus_unmasked.sort.depth

# Bill
bwa mem -x ont2d ../references/combined_ref_unmasked.fa ../GoogleDrive/Bill/2023-08-25_Bill_rawreads.fastq > Bill_plasmidsaurus_unmasked.sam
samtools view -b Bill_plasmidsaurus_unmasked.sam | samtools sort > Bill_plasmidsaurus_unmasked.sort.bam
samtools depth -a Bill_plasmidsaurus_unmasked.sort.bam > Bill_plasmidsaurus_unmasked.sort.depth

# Car
bwa mem -x ont2d ../references/combined_ref_unmasked.fa ../GoogleDrive/Car/2023-08-11_Car_rawreads.fastq > Car_plasmidsaurus_unmasked.sam
samtools view -b Car_plasmidsaurus_unmasked.sam | samtools sort > Car_plasmidsaurus_unmasked.sort.bam
samtools depth -a Car_plasmidsaurus_unmasked.sort.bam > Car_plasmidsaurus_unmasked.sort.depth

# Dissimilar phages

#C1M Reference Alignment
bwa mem -x ont2d ../references/combined_cousins_ref.fa ../GoogleDrive/C1M/2023-07-07_C1M_rawreads.fastq > C1M_cousins_plasmidsaurus.sam
samtools view -b C1M_cousins_plasmidsaurus.sam | samtools sort > C1M_cousins_plasmidsaurus.sort.bam
samtools depth -aa C1M_cousins_plasmidsaurus.sort.bam > C1M_cousins_plasmidsaurus.sort.depth

#C2M Reference Alignment
bwa mem -x ont2d ../references/combined_cousins_ref.fa ../GoogleDrive/C2M/2023-07-07_C2M_rawreads_cat.fastq > C2M_cousins_plasmidsaurus.sam
samtools view -b C2M_cousins_plasmidsaurus.sam | samtools sort > C2M_cousins_plasmidsaurus.sort.bam
samtools depth -aa C2M_cousins_plasmidsaurus.sort.bam > C2M_cousins_plasmidsaurus.sort.depth

#C3M Reference Alignment
bwa mem -x ont2d ../references/combined_cousins_ref.fa ../GoogleDrive/C3M/2023-05-26_C3M_rawreads.fastq > C3M_cousins_plasmidsaurus.sam
samtools view -b C3M_cousins_plasmidsaurus.sam | samtools sort > C3M_cousins_plasmidsaurus.sort.bam
samtools depth -aa C3M_cousins_plasmidsaurus.sort.bam > C3M_cousins_plasmidsaurus.sort.depth

#C1I Reference Alignment
bwa mem -x ont2d ../references/combined_cousins_ref.fa ../GoogleDrive/C1I/2023-07-07_C1I_rawreads.fastq > C1I_cousins_plasmidsaurus.sam
samtools view -b C1I_cousins_plasmidsaurus.sam | samtools sort > C1I_cousins_plasmidsaurus.sort.bam
samtools depth -aa C1I_cousins_plasmidsaurus.sort.bam > C1I_cousins_plasmidsaurus.sort.depth

#C2M Reference Alignment
bwa mem -x ont2d ../references/combined_cousins_ref.fa ../GoogleDrive/C2I/2023-07-07_C2I_rawreads.fastq > C2I_cousins_plasmidsaurus.sam
samtools view -b C2I_cousins_plasmidsaurus.sam | samtools sort > C2I_cousins_plasmidsaurus.sort.bam
samtools depth -aa C2I_cousins_plasmidsaurus.sort.bam > C2I_cousins_plasmidsaurus.sort.depth

#C3M Reference Alignment
bwa mem -x ont2d ../references/combined_cousins_ref.fa ../GoogleDrive/C3I/2023-06-23_C3I_rawreads_cat.fastq > C3I_cousins_plasmidsaurus.sam
samtools view -b C3I_cousins_plasmidsaurus.sam | samtools sort > C3I_cousins_plasmidsaurus.sort.bam
samtools depth -aa C3I_cousins_plasmidsaurus.sort.bam > C3I_cousins_plasmidsaurus.sort.depth

# Reference controls (note: Bob is re-run because the Dissimilar phages require a different reference)
#Bob
bwa mem -x ont2d ../references/combined_cousins_ref.fa ../GoogleDrive/Bob/2023-08-11_Bob_rawreads.fastq > Bob_cousins_plasmidsaurus.sam
samtools view -b Bob_cousins_plasmidsaurus.sam | samtools sort > Bob_cousins_plasmidsaurus.sort.bam
samtools depth -aa Bob_cousins_plasmidsaurus.sort.bam > Bob_cousins_plasmidsaurus.sort.depth

#CCS4
bwa mem -x ont2d ../references/combined_cousins_ref.fa ../GoogleDrive/CCS4/2023-08-25_CCS4_rawreads.fastq > CCS4_cousins_plasmidsaurus.sam
samtools view -b CCS4_cousins_plasmidsaurus.sam | samtools sort > CCS4_cousins_plasmidsaurus.sort.bam
samtools depth -aa CCS4_cousins_plasmidsaurus.sort.bam > CCS4_cousins_plasmidsaurus.sort.depth

#SDS1
bwa mem -x ont2d ../references/combined_cousins_ref.fa ../GoogleDrive/SDS1/2023-08-11_SDS1_rawreads.fastq > SDS1_cousins_plasmidsaurus.sam
samtools view -b SDS1_cousins_plasmidsaurus.sam | samtools sort > SDS1_cousins_plasmidsaurus.sort.bam
samtools depth -aa SDS1_cousins_plasmidsaurus.sort.bam > SDS1_cousins_plasmidsaurus.sort.depth

# Run build_bed.R to extract Bob- and Car-specific regions for the Similar phage isolates, and run isolate_region_alignment.sh to extract phage-specific regions. These steps do not apply to S2M or to the Dissimilar phage isolates due to the lack of recombination.

# Get isolate variants
$scriptdir/getvariants.sh S1M combined_ref_unmasked.fa
$scriptdir/getvariants.sh S1I combined_ref_unmasked.fa
$scriptdir/getvariants.sh S2M combined_ref_unmasked.fa
$scriptdir/getvariants.sh S2I combined_ref_unmasked.fa
$scriptdir/getvariants.sh S3M combined_ref_unmasked.fa
$scriptdir/getvariants.sh S3I combined_ref_unmasked.fa
$scriptdir/getvariants_cousins.sh C1M combined_cousins_ref.fa
$scriptdir/getvariants_cousins.sh C1I combined_cousins_ref.fa
$scriptdir/getvariants_cousins.sh C2M combined_cousins_ref.fa
$scriptdir/getvariants_cousins.sh C2I combined_cousins_ref.fa
$scriptdir/getvariants_cousins.sh C3M combined_cousins_ref.fa
$scriptdir/getvariants_cousins.sh C3I combined_cousins_ref.fa

# Note: samples lacking recombination will not have the bed files and will return a warning related to these being missing. They should still run without issues.


