# Read Processing

## Trim reads with BBDuk (remove adapters and phred30). Note: this was originally performed with system() from within R.
library(stringr)

bbmap_dir = '~/Software/bbmap'

# For Illumina reads for community samples
read_dir = '/mnt/d/Research/WhitesonCollab/Data/RawReads'

setwd(read_dir)

dirlist = dir()
for(dir in dirlist){
	paste0('--Trimming reads for samples in: ',dir)
	setwd(dir)
	fqlist = dir(pattern='.fastq.gz')
	samples = unique(str_replace(fqlist,'_R[12].fastq.gz', ''))
	for(i in 1:length(samples)){
		print(paste0('----Trimming reads for: ',samples[i]))
		system(paste0(bbmap_dir,'/bbduk.sh ref=adapters trimq=30 in1=',paste0(samples[i],'_R1.fastq.gz'),' in2=',paste0(samples[i],'_R2.fastq.gz'),
		' out1=',paste0(samples[i],'_R1_trimmed.fastq.gz'),' out2=',paste0(samples[i],'_R2_trimmed.fastq.gz')))
	}
	setwd('..')
}

