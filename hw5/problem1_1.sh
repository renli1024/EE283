#!/usr/bin/env bash

#SBATCH --job-name=ee283_hw3
#SBATCH -A CLASS-ECOEVO283
#SBATCH -p standard
#SBATCH --array 1-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2  
#SBATCH --error=log/slurm-%A_%a.log
#SBATCH --output=log/slurm-%A_%a.log

# activate conda env
source ~/miniconda3/etc/profile.d/conda.sh
conda activate bio

# sample info
# A4 = ADL06
# A5 = ADL09
# A6 = ADL10
# A7 = ADL14
samples_arr=(ADL06 ADL09 ADL10 ADL14)

# pathes
data_dir=/pub/renl6/ee283/DNAseq_align
out_dir=/pub/renl6/ee283/hw5/problem1

# extract samples
index=$(($SLURM_ARRAY_TASK_ID - 1))
sample=${samples_arr[$index]}
# echo "SLURM_ARRAY_TASK_ID: $SLURM_ARRAY_TASK_ID"
# echo "index: $(($SLURM_ARRAY_TASK_ID - 1))"
echo "Processing sample [$sample]..."


# merge sample replicates
echo "Merging sample replicates..."
sample_1=$data_dir/${sample}_1.sorted.bam
sample_2=$data_dir/${sample}_2.sorted.bam
sample_3=$data_dir/${sample}_3.sorted.bam
sample_merge=$out_dir/${sample}.sort.bam
samtools merge $sample_1 $sample_2 $sample_3 -o $sample_merge

# add read-groupds
# picard AddOrReplaceReadGroups -I ADL01.sort.bam O=ADL01.RG.bam SORT_ORDER=coordinate RGPL=illumina RGPU=D109LACXX RGLB=Lib1 RGID=ADL01 RGSM=ADL01 VALIDATION_STRINGENCY=LENIENT

echo
echo "Done!"