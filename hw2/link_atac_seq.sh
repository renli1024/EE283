#!/usr/bin/env bash

#SBATCH --job-name=test             ## Name of the job
#SBATCH -A class-ecoevo283          ## CHANGE account to charge 
#SBATCH -p standard                 ## partition name
#SBATCH --nodes=1                   ## (-N) number of nodes to use
#SBATCH --ntasks=1                  ## (-n) number of tasks to launch
#SBATCH --cpus-per-task=1           ## number of cores the job needs
#SBATCH --error=log/slurm-%J.log    ## error log file
#SBATCH --output=log/slurm-%J.log   ## output log file


SourceDir="/data/class/ecoevo283/public/Bioinformatics_Course/ATACseq"
DestDir="/pub/renl6/ee283/data/ATACseq"
Labels="README.ATACseq.txt"

while read line
do
    # not file line, skip
    if [[ ${line:0:1} != 'P' ]]
    then
        continue
    fi
    
    # extract info
    echo "Processing line: ${line}"
    barcode=$(echo $line | cut -f1 -d " ")
    genotype=$(echo $line | cut -f2 -d " ")
    tissue=$(echo $line | cut -f3 -d " ")
    bioRep=$(echo $line | cut -f4 -d " ")

    # src files
    src_read1=$(find "$SourceDir/" -type f -iname "*_${barcode}_R1.fq.gz")
    src_read2=$(find "$SourceDir/" -type f -iname "*_${barcode}_R2.fq.gz")
    
    # create the symlink name plus path
    dst_read1=$DestDir/${genotype}_${tissue}_${bioRep}_R1.fq.gz
    dst_read2=$DestDir/${genotype}_${tissue}_${bioRep}_R2.fq.gz
    
    # make the symlink
    ln -s "$src_read1" "$dst_read1"
    ln -s "$src_read2" "$dst_read2"

    echo "Done linking $(basename $src_read1)"
    echo "Done linking $(basename $src_read2)"
done < $SourceDir/$Labels