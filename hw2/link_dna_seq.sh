#!/usr/bin/env bash

#SBATCH --job-name=test             ## Name of the job
#SBATCH -A class-ecoevo283          ## CHANGE account to charge 
#SBATCH -p standard                 ## partition name
#SBATCH --nodes=1                   ## (-N) number of nodes to use
#SBATCH --ntasks=1                  ## (-n) number of tasks to launch
#SBATCH --cpus-per-task=1           ## number of cores the job needs
#SBATCH --error=log/slurm-%J.log    ## error log file
#SBATCH --output=log/slurm-%J.log   ## output log file

SourceDir="/data/class/ecoevo283/public/Bioinformatics_Course/DNAseq"
DestDir="/pub/renl6/ee283/data/DNAseq"

# iterate over raw data files and make symlinks
for f in $SourceDir/*
do
    ff=$(basename "$f")
    echo "Processing $ff file..." 
    ln -s "$SourceDir/$ff" "$DestDir/$ff"
done