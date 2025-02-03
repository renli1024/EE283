# Problem 1
- We found that for DNAseq data, whether do trimming or not the fastqc results remain almost the same, which means the data quality is already very good. 
- Running commands are below: 
```bash
cd /pub/renl6/ee283/data/DNAseq
fastqc ADL06_1_1.fq.gz ADL06_1_2.fq.gz

fastp -i ADL06_1_1.fq.gz -o ADL06_1_1_fastp.fq.gz -I ADL06_1_2.fq.gz -O ADL06_1_2_fastp.fq.gz

fastqc ADL06_1_1_fastp.fq.gz ADL06_1_2_fastp.fq.gz
```

# Problem 2
- For ATACseq data, the trimming has larger effect than DNAseq. Especially for Adapter Content section, after trimming the contamination is removed evidently. I think one reason of this is because ATACseq reads are shorter than DNAseq and have more "read through" adapter contaminations, so through trimming we can remove such effects and improve the data quality.
- Running commands are as below:
```bash
cd /pub/renl6/ee283/data/ATACseq
fastqc A4_WD_1_R1.fq.gz A4_WD_1_R2.fq.gz

fastp -i A4_WD_1_R1.fq.gz -o A4_WD_1_R1_fastp.fq.gz -I A4_WD_1_R2.fq.gz -O A4_WD_1_R2_fastp.fq.gz

fastqc A4_WD_1_R1_fastp.fq.gz A4_WD_1_R2_fastp.fq.gz
```

# Problem 3
- The indexing script is as below: 
```bash
#!/usr/bin/env bash

#SBATCH --job-name=ee283_hw3
#SBATCH -A CLASS-ECOEVO283
#SBATCH -p standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1  
#SBATCH --error=log/slurm-%J.log
#SBATCH --output=log/slurm-%J.log

module load picard-tools/2.27.1
module load bwa/0.7.17
module load samtools/1.15.1

cd /pub/renl6/ee283/data/ref
ref=dmel-all-chromosome-r6.13.fasta

bwa index $ref
samtools faidx $ref
java -jar /opt/apps/picard-tools/2.27.1/picard.jar CreateSequenceDictionary -R $ref -O dmel-all-chromosome-r6.13.dict
```

# Problem 4
## DNAseq
- Generating prefixes command:
`ls /pub/renl6/ee283/data/DNAseq/*1.fq.gz | xargs -n 1 basename | sed 's/_1.fq.gz//' > /pub/renl6/ee283/data/DNAseq/prefixes.txt`

- Aligning script: 
```bash
#!/usr/bin/env bash

#SBATCH --job-name=ee283_hw3
#SBATCH -A CLASS-ECOEVO283
#SBATCH -p standard
#SBATCH --array 1-12
#SBATCH --cpus-per-task=2 
#SBATCH --error=log/slurm-%A_%a.log
#SBATCH --output=log/slurm-%A_%a.log

module load bwa/0.7.17
module load samtools/1.15.1

cd /pub/renl6/ee283/data/DNAseq

# make pathes
ref=/pub/renl6/ee283/data/ref/dmel-all-chromosome-r6.13.fasta
prefix_file=prefixes.txt

# get file prefix
prefix=$(head -n $SLURM_ARRAY_TASK_ID $prefix_file | tail -n 1) 
fastq_1=${prefix}_1.fq.gz
fastq_2=${prefix}_2.fq.gz
bam=${prefix}.bam
sorted_bam=${prefix}.sorted.bam

bwa mem -t 2 -M $ref $fastq_1 $fastq_2 | samtools view -bS - > $bam
samtools sort $bam -o $sorted_bam
```

## ATACseq
- Generating prefixes command: 
`ls /pub/renl6/ee283/data/ATACseq/*_R1.fq.gz | xargs -n 1 basename | sed 's/_R1.fq.gz//' > /pub/renl6/ee283/data/ATACseq/prefixes.txt`

- Aligning script:
```bash
#!/usr/bin/env bash

#SBATCH --job-name=ee283
#SBATCH -A CLASS-ECOEVO283
#SBATCH -p standard
#SBATCH --array 1-24
#SBATCH --cpus-per-task=2
#SBATCH --error=log/slurm-%A_%a.log
#SBATCH --output=log/slurm-%A_%a.log

module load bwa/0.7.17
module load samtools/1.15.1

# cd /pub/renl6/ee283/data/ATACseq
data_dir=/pub/renl6/ee283/data
results_dir=/pub/renl6/ee283/results

# make pathes
ref=$data_dir/ref/dmel-all-chromosome-r6.13.fasta
prefix_file=$data_dir/ATACseq/prefixes.txt

# get file prefix
prefix=$(head -n $SLURM_ARRAY_TASK_ID $prefix_file | tail -n 1) 
fastq_1=$data_dir/ATACseq/${prefix}_R1.fq.gz
fastq_2=$data_dir/ATACseq/${prefix}_R2.fq.gz

# bam saving path
bam=$results_dir/ATACseq_align_no_trim/${prefix}.bam
sorted_bam=$results_dir/ATACseq_align_no_trim/${prefix}.sorted.bam

bwa mem -t 2 -M $ref $fastq_1 $fastq_2 | samtools view -bS - > $bam
samtools sort $bam -o $sorted_bam
```

# problem 5
## Indexing
- The indexing script is as below: 
```bash
#!/usr/bin/env bash

#SBATCH --job-name=ee283_hw3
#SBATCH -A CLASS-ECOEVO283
#SBATCH -p standard
#SBATCH --cpus-per-task=8 
#SBATCH --error=log/slurm-%J.log
#SBATCH --output=log/slurm-%J.log

module load hisat2/2.2.1
cd /pub/renl6/ee283/data/ref

ref=dmel-all-chromosome-r6.13.fasta
gtf=dmel-all-r6.13.gtf

python hisat2_extract_splice_sites.py $gtf > dm6.ss
python hisat2_extract_exons.py $gtf > dm6.exon
hisat2-build -p 8 --exon dm6.exon --ss dm6.ss $ref dm6_trans
```

## Alignment
- Firstly write prefix file manually: 
```
21148_B_0
21148_E_0
21286_B_0
21286_E_0
22162_B_0
22162_E_0
21297_B_0
21297_E_0
21029_B_0
21029_E_0
22052_B_0
22052_E_0
22031_B_0
22031_E_0
21293_B_0
21293_E_0
22378_B_0
22378_E_0
22390_B_0
22390_E_0
```

- Then do alighment: 
```bash
#!/usr/bin/env bash

#SBATCH --job-name=ee283_hw3
#SBATCH -A CLASS-ECOEVO283
#SBATCH -p standard
#SBATCH --array 1-20
#SBATCH --cpus-per-task=2 
#SBATCH --error=log/slurm-%A_%a.log
#SBATCH --output=log/slurm-%A_%a.log

module load hisat2/2.2.1
module load samtools/1.15.1

data_dir=/pub/renl6/ee283/data
results_dir=/pub/renl6/ee283/results

# make pathes
ref=$data_dir/ref/dm6_trans
prefix_file=$data_dir/RNAseq/prefixes.txt

# get file prefix
prefix=$(head -n $SLURM_ARRAY_TASK_ID $prefix_file | tail -n 1) 

# aligning
hisat2 -p 2 -x $ref -1 $data_dir/RNAseq/${prefix}_R1.fastq.gz -2 $data_dir/RNAseq/${prefix}_R2.fastq.gz | samtools view -bS - > $results_dir/RNAseq_align/${prefix}.bam 
samtools sort $results_dir/RNAseq_align/${prefix}.bam -o $results_dir/RNAseq_align/${prefix}.sorted.bam 
samtools index $results_dir/RNAseq_align/${prefix}.sorted.bam 
rm $results_dir/RNAseq_align/${prefix}.bam
```
