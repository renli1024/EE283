#!/usr/bin/env bash

SourceDir="/data/class/ecoevo283/public/Bioinformatics_Course/RNAseq"
DestDir="/data/homezvol1/renl6/ee283/raw_data/RNAseq"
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
    sample=$(echo $line | cut -f1 -d " ")
    
    DataDir="$SourceDir/RNAseq384plex_flowcell01"
    src_read1=$(find "$DataDir" -type f -iname "${sample}_*R1_001.fastq.gz")
    src_read2=$(find "$DataDir" -type f -iname "${sample}_*R2_001.fastq.gz")
    src_sheet=$(dirname "$src_read1")/SampleSheet.csv

    # create the symlink name plus path
    dst_read1=$DestDir/${sample}_R1.fastq.gz
    dst_read2=$DestDir/${sample}_R2.fastq.gz
    dst_sheet=$DestDir/${sample}_SampleSheet.csv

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

find raw_data/ -type f | wc -l