#!/usr/bin/env bash

SourceDir="/data/class/ecoevo283/public/Bioinformatics_Course/DNAseq"
DestDir="/data/homezvol1/renl6/ee283/raw_data/DNAseq"

# iterate over raw data files and make symlinks
for f in $SourceDir/*
do
    ff=$(basename "$f")
    echo "Processing $ff file..." 
    ln -s "$SourceDir/$ff" "$DestDir/$ff"
done