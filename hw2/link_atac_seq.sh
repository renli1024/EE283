#!/usr/bin/env bash

SourceDir="/data/class/ecoevo283/public/Bioinformatics_Course/ATACseq"
DestDir="/data/homezvol1/renl6/ee283/raw_data/ATACseq"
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
    src_read1=$(find "$SourceDir/" -type f -iname "*_${barcode}_R1.fq.gz")
    src_read2=$(find "$SourceDir/" -type f -iname "*_${barcode}_R2.fq.gz")
    
    # create the symlink name plus path
    dst_read1=$DestDir/${barcode}_R1.fq.gz
    dst_read2=$DestDir/${barcode}_R2.fq.gz
    
    # make the symlink
    ln -s "$src_read1" "$dst_read1"
    ln -s "$src_read2" "$dst_read2"

    echo "Done linking $(basename $src_read1)"
    echo "Done linking $(basename $src_read2)"
done < $SourceDir/$Labels