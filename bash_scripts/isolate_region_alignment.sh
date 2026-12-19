# Steps to extract reads specific to Bob and Car regions based on the initial depth analysis from build_bed.R

#Given the bedfiles, use samtools to export a reduced bam file with just the regions of interest. Then use bedtools to pull those reads
# Repeat for both the Bob and Car fraction of each isolate.

# Prior to starting, index each of the isolate assemblies
# Starting from the folder that contains each of the Nanopore subfolders (may need to be modified based on how the references are downloaded)

workdir=/mnt/d/Research/WhitesonCollab/Data/GoogleDrive
bwa index $workdir/S1M/2023-07-07_S1M_flyeAssembly_selectedContig.fasta
bwa index $workdir/S3M/2023-06-23_S3M_flyeAssembly_selectedContig.fasta
bwa index $workdir/S1I/2023-07-14_S1I_flyeAssembly_selectedContig.fasta
bwa index $workdir/S2I/2023-07-07_S2I_flyeAssembly_selectedContig.fasta
bwa index $workdir/S3I/2023-06-23_S3I_flyeAssembly_selectedContig.fasta

# S1M
samtools view -o S1M_plasmidsaurus_bob_regions.bam S1M_plasmidsaurus_unmasked.sort.bam -L S1M_bob.bed
bedtools bamtofastq -i S1M_plasmidsaurus_bob_regions.bam -fq S1M_plasmidsaurus_bob_regions.fastq
samtools view -o S1M_plasmidsaurus_car_regions.bam S1M_plasmidsaurus_unmasked.sort.bam -L S1M_car.bed
bedtools bamtofastq -i S1M_plasmidsaurus_car_regions.bam -fq S1M_plasmidsaurus_car_regions.fastq

# Then align just the specific reads to the isolate assembly (not to the reference) and export the depths
bwa mem -x ont2d $workdir/S1M/2023-07-07_S1M_flyeAssembly_selectedContig.fasta ./S1M_plasmidsaurus_bob_regions.fastq > S1M_plasmidsaurus_bob_regions.sam
samtools view -b S1M_plasmidsaurus_bob_regions.sam | samtools sort > S1M_plasmidsaurus_bob_regions.sort.bam
samtools depth -a S1M_plasmidsaurus_bob_regions.sort.bam > S1M_plasmidsaurus_bob_regions.sort.depth

bwa mem -x ont2d $workdir/S1M/2023-07-07_S1M_flyeAssembly_selectedContig.fasta ./S1M_plasmidsaurus_car_regions.fastq > S1M_plasmidsaurus_car_regions.sam
samtools view -b S1M_plasmidsaurus_car_regions.sam | samtools sort > S1M_plasmidsaurus_car_regions.sort.bam
samtools depth -a S1M_plasmidsaurus_car_regions.sort.bam > S1M_plasmidsaurus_car_regions.sort.depth

# Repeat for remaining samples where separate Bob and Car regions could be identified
# S3M
samtools view -o S3M_plasmidsaurus_bob_regions.bam S3M_plasmidsaurus_unmasked.sort.bam -L S3M_bob.bed
bedtools bamtofastq -i S3M_plasmidsaurus_bob_regions.bam -fq S3M_plasmidsaurus_bob_regions.fastq
samtools view -o S3M_plasmidsaurus_car_regions.bam S3M_plasmidsaurus_unmasked.sort.bam -L S3M_car.bed
bedtools bamtofastq -i S3M_plasmidsaurus_car_regions.bam -fq S3M_plasmidsaurus_car_regions.fastq
bwa mem -x ont2d $workdir/S3M/2023-06-23_S3M_flyeAssembly_selectedContig.fasta ./S3M_plasmidsaurus_bob_regions.fastq > S3M_plasmidsaurus_bob_regions.sam
samtools view -b S3M_plasmidsaurus_bob_regions.sam | samtools sort > S3M_plasmidsaurus_bob_regions.sort.bam
samtools depth -a S3M_plasmidsaurus_bob_regions.sort.bam > S3M_plasmidsaurus_bob_regions.sort.depth
bwa mem -x ont2d $workdir/S3M/2023-06-23_S3M_flyeAssembly_selectedContig.fasta ./S3M_plasmidsaurus_car_regions.fastq > S3M_plasmidsaurus_car_regions.sam
samtools view -b S3M_plasmidsaurus_car_regions.sam | samtools sort > S3M_plasmidsaurus_car_regions.sort.bam
samtools depth -a S3M_plasmidsaurus_car_regions.sort.bam > S3M_plasmidsaurus_car_regions.sort.depth


#S1I
samtools view -o S1I_plasmidsaurus_bob_regions.bam S1I_plasmidsaurus_unmasked.sort.bam -L S1I_bob.bed
bedtools bamtofastq -i S1I_plasmidsaurus_bob_regions.bam -fq S1I_plasmidsaurus_bob_regions.fastq
samtools view -o S1I_plasmidsaurus_car_regions.bam S1I_plasmidsaurus_unmasked.sort.bam -L S1I_car.bed
bedtools bamtofastq -i S1I_plasmidsaurus_car_regions.bam -fq S1I_plasmidsaurus_car_regions.fastq
bwa mem -x ont2d $workdir/S1I/2023-07-14_S1I_flyeAssembly_selectedContig.fasta ./S1I_plasmidsaurus_bob_regions.fastq > S1I_plasmidsaurus_bob_regions.sam
samtools view -b S1I_plasmidsaurus_bob_regions.sam | samtools sort > S1I_plasmidsaurus_bob_regions.sort.bam
samtools depth -a S1I_plasmidsaurus_bob_regions.sort.bam > S1I_plasmidsaurus_bob_regions.sort.depth
bwa mem -x ont2d $workdir/S1I/2023-07-14_S1I_flyeAssembly_selectedContig.fasta ./S1I_plasmidsaurus_car_regions.fastq > S1I_plasmidsaurus_car_regions.sam
samtools view -b S1I_plasmidsaurus_car_regions.sam | samtools sort > S1I_plasmidsaurus_car_regions.sort.bam
samtools depth -a S1I_plasmidsaurus_car_regions.sort.bam > S1I_plasmidsaurus_car_regions.sort.depth


#S2I
samtools view -o S2I_plasmidsaurus_bob_regions.bam S2I_plasmidsaurus_unmasked.sort.bam -L S2I_bob.bed
bedtools bamtofastq -i S2I_plasmidsaurus_bob_regions.bam -fq S2I_plasmidsaurus_bob_regions.fastq
samtools view -o S2I_plasmidsaurus_car_regions.bam S2I_plasmidsaurus_unmasked.sort.bam -L S2I_car.bed
bedtools bamtofastq -i S2I_plasmidsaurus_car_regions.bam -fq S2I_plasmidsaurus_car_regions.fastq
bwa mem -x ont2d $workdir/S2I/2023-07-07_S2I_flyeAssembly_selectedContig.fasta ./S2I_plasmidsaurus_bob_regions.fastq > S2I_plasmidsaurus_bob_regions.sam
samtools view -b S2I_plasmidsaurus_bob_regions.sam | samtools sort > S2I_plasmidsaurus_bob_regions.sort.bam
samtools depth -a S2I_plasmidsaurus_bob_regions.sort.bam > S2I_plasmidsaurus_bob_regions.sort.depth
bwa mem -x ont2d $workdir/S2I/2023-07-07_S2I_flyeAssembly_selectedContig.fasta ./S2I_plasmidsaurus_car_regions.fastq > S2I_plasmidsaurus_car_regions.sam
samtools view -b S2I_plasmidsaurus_car_regions.sam | samtools sort > S2I_plasmidsaurus_car_regions.sort.bam
samtools depth -a S2I_plasmidsaurus_car_regions.sort.bam > S2I_plasmidsaurus_car_regions.sort.depth


#S3I
samtools view -o S3I_plasmidsaurus_bob_regions.bam S3I_plasmidsaurus_unmasked.sort.bam -L S3I_bob.bed
bedtools bamtofastq -i S3I_plasmidsaurus_bob_regions.bam -fq S3I_plasmidsaurus_bob_regions.fastq
samtools view -o S3I_plasmidsaurus_car_regions.bam S3I_plasmidsaurus_unmasked.sort.bam -L S3I_car.bed
bedtools bamtofastq -i S3I_plasmidsaurus_car_regions.bam -fq S3I_plasmidsaurus_car_regions.fastq
bwa mem -x ont2d $workdir/S3I/2023-06-23_S3I_flyeAssembly_selectedContig.fasta ./S3I_plasmidsaurus_bob_regions.fastq > S3I_plasmidsaurus_bob_regions.sam
samtools view -b S3I_plasmidsaurus_bob_regions.sam | samtools sort > S3I_plasmidsaurus_bob_regions.sort.bam
samtools depth -a S3I_plasmidsaurus_bob_regions.sort.bam > S3I_plasmidsaurus_bob_regions.sort.depth
bwa mem -x ont2d $workdir/S3I/2023-06-23_S3I_flyeAssembly_selectedContig.fasta ./S3I_plasmidsaurus_car_regions.fastq > S3I_plasmidsaurus_car_regions.sam
samtools view -b S3I_plasmidsaurus_car_regions.sam | samtools sort > S3I_plasmidsaurus_car_regions.sort.bam
samtools depth -a S3I_plasmidsaurus_car_regions.sort.bam > S3I_plasmidsaurus_car_regions.sort.depth