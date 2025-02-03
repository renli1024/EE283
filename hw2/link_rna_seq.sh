#!/usr/bin/env bash

#SBATCH --job-name=test             ## Name of the job
#SBATCH -A class-ecoevo283          ## CHANGE account to charge 
#SBATCH -p standard                 ## partition name
#SBATCH --nodes=1                   ## (-N) number of nodes to use
#SBATCH --ntasks=1                  ## (-n) number of tasks to launch
#SBATCH --cpus-per-task=1           ## number of cores the job needs
#SBATCH --error=log/slurm-%J.log    ## error log file
#SBATCH --output=log/slurm-%J.log   ## output log file


SourceDir="/data/class/ecoevo283/public/Bioinformatics_Course/RNAseq"
DestDir="/pub/renl6/ee283/data/RNAseq"
Labels="RNAseq384_SampleCoding.txt"

declare -i i=0
while read line
do
    # skip the first line
    if (( i==0 )) 
    then
        i+=1
        continue
    fi
    echo "Processing line: ${line}"
    
    # extract info
    # ${RILcode}_${TissueCode}_${Replicate}_R1.fastq
    sample=$(echo $line | cut -f 1 -d " ")
    RILcode=$(echo $line | cut -f 9 -d " ")
    TissueCode=$(echo $line | cut -f 10 -d " ")
    Replicate=$(echo $line | cut -f 11 -d " ")
    
    DataDir="$SourceDir/RNAseq384plex_flowcell01"
    src_read1=$(find "$DataDir" -type f -iname "${sample}_*_R1_001.fastq.gz")
    src_read2=$(find "$DataDir" -type f -iname "${sample}_*_R2_001.fastq.gz")
    src_sheet=$(dirname "$src_read1")/SampleSheet.csv

    # create the symlink name plus path
    dst_read1=$DestDir/${RILcode}_${TissueCode}_${Replicate}_R1.fastq.gz
    dst_read2=$DestDir/${RILcode}_${TissueCode}_${Replicate}_R2.fastq.gz
    dst_sheet=$DestDir/${RILcode}_${TissueCode}_${Replicate}_SampleSheet.csv

    # make the symlink
    ln -s "$src_read1" "$dst_read1"
    ln -s "$src_read2" "$dst_read2"
    ln -s "$src_sheet" "$dst_sheet"

    # complete
    echo "Done linking $(basename $src_read1)"
    echo "Done linking $(basename $src_read2)"
    echo "Done linking $(basename $src_sheet)"
    i+=1

done < $SourceDir/$Labels
