# The following lines are run from the command line. They assume the user has prepared text files with lists of samples for processing (e.g. sisterlist.txt")
# Dependencies: samtools, awk
# sisterlist.txt and cousinlist.txt are text files with a separate line for each sample ID (S1M, S2M, ..., etc.)
# sister_timelist.txt and cousin_timelist.txt are text files with a separate line for each folder (sisters_t1, sisters_t2, ..., sisters_t20)
# Because the original files used different formatting, separate time-specific files were used for t0 and for the t20 of the dissimilar (cousins) phages.

# $scriptdir/get_rec_rates.sh and $scriptdir/get_rec_depth.sh take as input: path to the working directory, the sample ID, the first phage reference, the second phage reference, and the list of times.
# Note: the original Bob assembly had two contigs, and the first contig was an erroneous piece. "Bob2" matches the selected contig used as the Bob genome.

# The results from these lines are used as input for discordant_pair_plots.R 
# Set the working directory
workdir=/mnt/d/Research/WhitesonCollab/Data
scriptdir=/mnt/d/Research/WhitesonCollab/scripts

# Create the output folder
cd $workdir
mkdir recombination_rate

# Split read and discordant pair counts ($scriptdir/get_rec_rates.sh)
#Similar Phages ("Sisters"): Bob/Car
while IFS= read -r line
do
bash $scriptdir/get_rec_rates.sh $workdir $line 'Bob2' 'Car' 'sister_timelist.txt'
done<$workdir/sisterlist.txt

#Sisters Bob/Bill
while IFS= read -r line
do
bash $scriptdir/get_rec_rates.sh $workdir $line 'Bob2' 'Bill' 'sister_timelist.txt'
done<$workdir/sisterlist.txt

#Sisters Car/Bill
while IFS= read -r line
do
bash $scriptdir/get_rec_rates.sh $workdir $line 'Car' 'Bill' 'sister_timelist.txt'
done<$workdir/sisterlist.txt

#Cousins Bob/CCS4
while IFS= read -r line
do
bash $scriptdir/get_rec_rates.sh $workdir $line 'Bob2' 'CCS4' 'cousin_timelist.txt'
done<$workdir/cousinlist.txt

#t0 for Sisters (Bob/Car and Bob/Bill and Car/Bill) and Cousins (Bob/CCS4)
bash $scriptdir/get_rec_rates.sh $workdir 'Phage_Sisters_R1' 'Bob2' 'Car' 'sister_t0list.txt'
bash $scriptdir/get_rec_rates.sh $workdir 'Phage_Sisters_R2' 'Bob2' 'Car' 'sister_t0list.txt'
bash $scriptdir/get_rec_rates.sh $workdir 'Phage_Sisters_R3' 'Bob2' 'Car' 'sister_t0list.txt'
bash $scriptdir/get_rec_rates.sh $workdir 'Phage_Sisters_R1' 'Bob2' 'Bill' 'sister_t0list.txt'
bash $scriptdir/get_rec_rates.sh $workdir 'Phage_Sisters_R2' 'Bob2' 'Bill' 'sister_t0list.txt'
bash $scriptdir/get_rec_rates.sh $workdir 'Phage_Sisters_R3' 'Bob2' 'Bill' 'sister_t0list.txt'
bash $scriptdir/get_rec_rates.sh $workdir 'Phage_Sisters_R1' 'Car' 'Bill' 'sister_t0list.txt'
bash $scriptdir/get_rec_rates.sh $workdir 'Phage_Sisters_R2' 'Car' 'Bill' 'sister_t0list.txt'
bash $scriptdir/get_rec_rates.sh $workdir 'Phage_Sisters_R3' 'Car' 'Bill' 'sister_t0list.txt'
bash $scriptdir/get_rec_rates.sh $workdir 'Phage_Cousins_R1' 'Bob2' 'CCS4' 'cousin_t0list.txt'
bash $scriptdir/get_rec_rates.sh $workdir 'Phage_Cousins_R2' 'Bob2' 'CCS4' 'cousin_t0list.txt'
bash $scriptdir/get_rec_rates.sh $workdir 'Phage_Cousins_R3' 'Bob2' 'CCS4' 'cousin_t0list.txt'

#cousins t20 have an added "T20" in filenames that break the above rerun with:
while IFS= read -r line
do
bash $scriptdir/get_rec_rates.sh $workdir $line 'Bob2' 'CCS4' 'cousin_t20.txt'
done<$workdir/cousin_t20list.txt

# Estimate depth and positions of recombinant discordant pairs ($scriptdir/get_rec_depth.sh)

while IFS= read -r line
do
bash $scriptdir/get_rec_depth.sh $workdir $line 'Bob2' 'Car' 'sister_timelist.txt'
done<$workdir/sisterlist.txt

while IFS= read -r line
do
bash $scriptdir/get_rec_depth.sh $workdir $line 'Bob2' 'CCS4' 'cousin_timelist.txt'
done<$workdir/cousinlist.txt

#Have to rerun for cousin_t20 using the corrected samplelist
while IFS= read -r line
do
bash $scriptdir/get_rec_depth.sh $workdir $line 'Bob2' 'CCS4' 'cousin_t20.txt'
done<$workdir/cousin_t20list.txt
