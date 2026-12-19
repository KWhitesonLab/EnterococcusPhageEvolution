# Steps to extract Bob- and Car-specific regions from the initial reference alignments of the Similar ("sister") phage communities
# getregions() reads in the depth file exported with samtools depth and estimates a ratio of coverage of Bob and Car at each site.
# Intervals that continuously favor Bob are written to the "_bob.bed" file and intervals favoring Car are written to "_car.bed" for each phage.
# These files are used when identifying variants for the isolates from the Similar phage communities. They are also used to export bob- and car-specific 
# depth files for each of the Similar endpoint isolates, which are used in the recombination analysis.

setwd("/mnt/d/Research/WhitesonCollab/Data/alignments")
getregions<-function(depthfile, margin=0, minregion){
	depth = read.table(depthfile)
	depth[,2] = as.numeric(depth[,2])
	depth[,3] = as.numeric(depth[,3])
	colnames(depth) = c('Reference', 'Position',  'Depth')
	bobdepth = subset(depth, Reference=='Bob2')
	cardepth = subset(depth, Reference=='Car')
	
	#Need to make sure each list of values is same length. Add a series of 0s to the end of the shorter sequence
	bobsize = max(bobdepth$Position)
	carsize = max(cardepth$Position)
	
	#Car is longer than Bob, so we need to add to the bobdepth object and not to cardepth
	fakepos = c((bobsize+1):carsize)
	temp = cbind(fakepos, rep(0,length(fakepos)))
	temp = cbind(rep("Bob", length(fakepos)), temp)
	colnames(temp) = colnames(bobdepth)
	temp = as.data.frame(temp)
	temp$Depth = as.numeric(temp$Depth)
	bobdepth = rbind(bobdepth, temp)
	
	bobratio = bobdepth$Depth/cardepth$Depth
	carratio = cardepth$Depth/bobdepth$Depth
	
	#Set Inf values to 100 (not really necessary for this function)
	bobratio[bobratio==Inf] = 100
	carratio[carratio==Inf] = 100

	#Next, assign every position from the depthratio results to either Bob or Car. Require the ratio for the favored genome to exceed 1 by a "margin" to be counted (default=0). Loci below that threshold will be excluded (but #reads that read #through them can still be included) 
	
	regiontype = rep("Uncertain", length(carratio))
	regiontype[bobratio > (1+margin)] = "Bob2"
	regiontype[carratio > (1+margin)] = "Car"
	
	bedfile = cbind(regiontype, c(1:length(regiontype)))
	bedfile = as.data.frame(bedfile)
	bedfile[,2] = as.numeric(bedfile[,2])
	bedfile = cbind(bedfile, bedfile[,2]+1)
	bedfile = bedfile[-nrow(bedfile),]
	colnames(bedfile)=c("V1","V2","V3")
	
	#Now we just have to condense the bedfile and then at the end we'll subset to each type
	
	row = 1
	short_bed = bedfile[1,]
	temptype = bedfile[1,1]

	for(i in 2:nrow(bedfile)){
		if(bedfile$V1[i] != temptype){
			short_bed[row,3] = bedfile$V3[i]
			temptype = bedfile[i,1]
			short_bed = rbind(short_bed, bedfile[i,])
			row = row + 1
		}
	}
	
	short_bed$size = short_bed$V3 - short_bed$V2
	short_bed = subset(short_bed, size >= minregion)
	bob_bed = subset(short_bed, V1=='Bob2')
	car_bed = subset(short_bed, V1=='Car')

	final_bob_bed = bob_bed[1,]
	row = 1
	for(i in 2:nrow(bob_bed)){
		if(bob_bed$V2[i] - bob_bed$V3[i-1] <= minregion){
			final_bob_bed[row,3] = bob_bed$V3[i]
		}
		if(bob_bed$V2[i] - bob_bed$V3[i-1] > minregion){
			row = row + 1
			final_bob_bed[row,] = bob_bed[i,]
		}
	}
	
	final_car_bed = car_bed[1,]
	row = 1
	for(i in 2:nrow(car_bed)){
		if(car_bed$V2[i] - car_bed$V3[i-1] <= minregion){
			final_car_bed[row,3] = car_bed$V3[i]
		}
		if(car_bed$V2[i] - car_bed$V3[i-1] > minregion){
			row = row + 1
			final_car_bed[row,] = car_bed[i,]
		}
	}
	
	results = list()
	results$bobratio = bobratio
	results$carratio = carratio
	results$depth = depth
	results$bob_bed = final_bob_bed
	results$car_bed = final_car_bed
	
	return(results)
}

samplelist = c('S1M','S3M','S1I','S2I','S3I')  # We exclude S2M because it returns an error since this sample is 100% one phage without recombination.
											   # We also tested this with the Dissimilar ("cousin") phages, but there was also no recombination detectable in the endpoint isolates with this approach.
											   
for(i in 1:length(samplelist)){
	regions = getregions(paste0(samplelist[i],'_plasmidsaurus_unmasked.sort.depth'), minregion=10)
	write.table(regions$bob_bed[,1:3], paste0(samplelist[i],'_bob.bed'), row.names=F, col.names=F, quote=F, sep='\t')
	write.table(regions$car_bed[,1:3], paste0(samplelist[i],'_car.bed'), row.names=F, col.names=F, quote=F, sep='\t')
}
