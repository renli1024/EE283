#!/usr/bin/env bash

#SBATCH --job-name=test       ## Name of the job.
#SBATCH -A class-ecoevo283    ## CHANGE account to charge 
#SBATCH -p free               ## partition name
#SBATCH --nodes=1             ## (-N) number of nodes to use
#SBATCH --ntasks=1            ## (-n) number of tasks to launch
#SBATCH --cpus-per-task=1     ## number of cores the job needs
#SBATCH --error=log/%J.log    ## error log file
#SBATCH --output=log/%J.log   ## output log file

bash script.sh