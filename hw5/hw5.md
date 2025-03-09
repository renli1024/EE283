# Problem 1
- In this problem, we first use Samtools to merge the three replicates of each strain, then we use Picard to add read-group label to each strain and mark duplicated reads. Then we use gatk's `HaplotypeCaller` to call variants for each strain separately. The code can be found below:
```sh
#!/usr/bin/env bash

#SBATCH --job-name=ee283_hw5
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

# paths
data_dir=/pub/renl6/ee283/alignment/DNAseq
out_dir=/pub/renl6/ee283/hw5/problem1

# sample info
# A4 = ADL06
# A5 = ADL09
# A6 = ADL10
# A7 = ADL14
samples_arr=(ADL06 ADL09 ADL10 ADL14)

# get sample name
index=$(($SLURM_ARRAY_TASK_ID - 1))
sample=${samples_arr[$index]}
# echo "SLURM_ARRAY_TASK_ID: $SLURM_ARRAY_TASK_ID"
# echo "index: $(($SLURM_ARRAY_TASK_ID - 1))"
echo "Processing sample [$sample]..."


# merge sample replicates
echo "Merging sample replicates..."
sample_1=$data_dir/${sample}_1.sort.bam
sample_2=$data_dir/${sample}_2.sort.bam
sample_3=$data_dir/${sample}_3.sort.bam
sample_merge=$out_dir/${sample}.sort.bam
samtools merge $sample_1 $sample_2 $sample_3 -o $sample


# add read-groups
echo "Adding read-groups..."
sample_rg=$out_dir/${sample}.rg.bam
picard AddOrReplaceReadGroups -I $sample_merge -O $sample_rg -SORT_ORDER coordinate -RGID $sample -RGSM $sample -RGPL illumina -RGPU D109LACXX -RGLB Lib1 -VALIDATION_STRINGENCY LENIENT


# mark duplicates
echo "Marking duplicates..."
sample_dedup=$out_dir/${sample}.dedup.bam
dup_matrics=$out_dir/${sample}_dup_metrics.txt
picard MarkDuplicates -I $sample_rg -O $sample_dedup -M $dup_matrics --REMOVE_DUPLICATES true


# index processed bam files
echo "Indexing processed bam files..."
samtools index $sample_dedup


# call variants
echo "Calling vairants..."
ref=/pub/renl6/ee283/data/ref/dmel-all-chromosome-r6.13.fasta
sample_vcf=$out_dir/${sample}.g.vcf.gz
gatk HaplotypeCaller -R $ref -I $sample_dedup -O $sample_vcf --minimum-mapping-quality 30 -ERC GVCF

echo
echo "Done!"
```
- Then we combine each strain's GVCF results together by invoking gatk `CombineGVCFs` command, then re-split the merged results by chromosome arms. The script is as below: 
```sh
#!/usr/bin/env bash

#SBATCH --job-name=ee283_hw5
#SBATCH -A CLASS-ECOEVO283
#SBATCH -p standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2  
#SBATCH --error=log/slurm-%J.log
#SBATCH --output=log/slurm-%J.log

# activate conda env
source ~/miniconda3/etc/profile.d/conda.sh
conda activate bio

# paths
out_dir=/pub/renl6/ee283/hw5/problem1
ref=/pub/renl6/ee283/data/ref/dmel-all-chromosome-r6.13.fasta

# combine GVCFs
echo "Combing GVCF files..."
gatk CombineGVCFs -R $ref $(printf -- '-V %s ' $out_dir/*.g.vcf.gz) -O $out_dir/all_samples.g.vcf.gz

# cut ref genome by arms
echo "Cutting ref genome by arms..."
cat $ref | grep ">" | cut -f1 -d " " | tr -d ">" | head -n 7 > $out_dir/chrome.names.txt

echo
echo "Done!"
```
- Finally, we use gatk's `GenotypeGVCFs` command to do joint genotyping variant calling, and the code is as following: 
```sh
#!/usr/bin/env bash

#SBATCH --job-name=ee283_hw5
#SBATCH -A CLASS-ECOEVO283
#SBATCH -p standard
#SBATCH --array 1-7
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2  
#SBATCH --error=log/slurm-%A_%a.log
#SBATCH --output=log/slurm-%A_%a.log

# activate conda env
source ~/miniconda3/etc/profile.d/conda.sh
conda activate bio

# paths
out_dir=/pub/renl6/ee283/hw5/problem1
ref=/pub/renl6/ee283/data/ref/dmel-all-chromosome-r6.13.fasta
chr_names=${out_dir}/chrome.names.txt

# Call SNPs
echo "Joint genotying calling SNPs..."
chr=`head -n $SLURM_ARRAY_TASK_ID $chr_names | tail -n 1` 
gatk --java-options "-Xmx3g" GenotypeGVCFs -R $ref -V ${out_dir}/all_samples.g.vcf.gz --intervals $chr -stand-call-conf 5 -O ${out_dir}/variants.${chr}.vcf.gz

echo
echo "Done!"
```

# Problem 2
- In this problem, I follow the class document's QC instructions to do filtering to Problem 1's results, which include three parts: 1. filter low quality variants with criteria like strand bias, mapping quality, read position, etc; 2. filter variants based on individual quality like FMT/DP, FMT/GQ; 3. filter SNPs based on whether are close to indels, whether are multiallelic, etc. The corresponding code is as below: 
```sh
#!/usr/bin/env bash

#SBATCH --job-name=ee283_hw5
#SBATCH -A CLASS-ECOEVO283
#SBATCH -p standard
#SBATCH --array 1-7
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2  
#SBATCH --error=log/slurm-%A_%a.log
#SBATCH --output=log/slurm-%A_%a.log

# activate conda env
source ~/miniconda3/etc/profile.d/conda.sh
conda activate bio

# paths
data_dir=/pub/renl6/ee283/hw5/problem1
out_dir=/pub/renl6/ee283/hw5/problem2
ref=/pub/renl6/ee283/data/ref/dmel-all-chromosome-r6.13.fasta
chr_names=${data_dir}/chrome.names.txt

# get choromosome to filter
chr=`head $chr_names -n $SLURM_ARRAY_TASK_ID | tail -n 1` 
echo "Array ID: $SLURM_ARRAY_TASK_ID, Chromosome: $chr..."

# check raw data stats
echo "variants_raw stats: "
variants_raw=${data_dir}/variants.${chr}.vcf.gz
bcftools stats $variants_raw | grep "number of SNPs:\|number of indels:"

# filter with low quality
echo "Filter SNPs with low quality: vairants_1"
variants_1=${out_dir}/variants_1.${chr}.vcf.gz
bcftools filter $variants_raw -i 'FS<40.0 && SOR<3 && MQ>40.0 && MQRankSum>-5.0 && MQRankSum<5 && QD>2.0 && ReadPosRankSum>-4.0 && INFO/DP<16000' -O z -o $variants_1
bcftools stats $variants_1 | grep "number of SNPs:\|number of indels:"

# filter with bad stuff
echo "Filter SNPs with bad individual stuff: vairants_2"
variants_2=${out_dir}/variants_2.${chr}.vcf.gz
bcftools filter $variants_1 -S . -e 'FMT/DP<3 | FMT/GQ<20' -O z -o $variants_2
bcftools stats $variants_2 | grep "number of SNPs:\|number of indels:"

# filter with nearby INDELs
echo "Filter SNPs near INDELs: vairants_3"
variants_3=${out_dir}/variants_3.${chr}.vcf.gz
bcftools filter $variants_2 -e 'AC==0 || AC==AN' --SnpGap 10 -o $variants_3 
bcftools stats $variants_3 | grep "number of SNPs:\|number of indels:"

# extract out snps
echo "Extract SNPs: snps"
snps=${out_dir}/SNPs.${chr}.vcf.gz
bcftools view $variants_3 -m 2 -M 2 -v snps -O z -o $snps
bcftools stats $snps | grep "number of SNPs:\|number of indels:"

echo
echo "Done!"
```
- The filtering results are shown below: 
```sh
Array ID: 1, Chromosome: 2L...
variants_raw stats: 
SN	0	number of SNPs:	333663
SN	0	number of indels:	71710
Filter SNPs with low quality: vairants_1
SN	0	number of SNPs:	19639
SN	0	number of indels:	12075
Filter SNPs with bad individual stuff: vairants_2
SN	0	number of SNPs:	19639
SN	0	number of indels:	12075
Filter SNPs near INDELs: vairants_3
SN	0	number of SNPs:	15386
SN	0	number of indels:	9605
Extract SNPs: snps
SN	0	number of SNPs:	14979
SN	0	number of indels:	0

Array ID: 2, Chromosome: 2R...
variants_raw stats: 
SN	0	number of SNPs:	295846
SN	0	number of indels:	63355
Filter SNPs with low quality: vairants_1
SN	0	number of SNPs:	21832
SN	0	number of indels:	11717
Filter SNPs with bad individual stuff: vairants_2
SN	0	number of SNPs:	21832
SN	0	number of indels:	11717
Filter SNPs near INDELs: vairants_3
SN	0	number of SNPs:	17389
SN	0	number of indels:	9348
Extract SNPs: snps
SN	0	number of SNPs:	16956
SN	0	number of indels:	0

Array ID: 3, Chromosome: 3L...
variants_raw stats: 
SN	0	number of SNPs:	329977
SN	0	number of indels:	73673
Filter SNPs with low quality: vairants_1
SN	0	number of SNPs:	17202
SN	0	number of indels:	12644
Filter SNPs with bad individual stuff: vairants_2
SN	0	number of SNPs:	17202
SN	0	number of indels:	12644
Filter SNPs near INDELs: vairants_3
SN	0	number of SNPs:	12717
SN	0	number of indels:	9918
Extract SNPs: snps
SN	0	number of SNPs:	12374
SN	0	number of indels:	0

Array ID: 4, Chromosome: 3R...
variants_raw stats: 
SN	0	number of SNPs:	340826
SN	0	number of indels:	73005
Filter SNPs with low quality: vairants_1
SN	0	number of SNPs:	19566
SN	0	number of indels:	13554
Filter SNPs with bad individual stuff: vairants_2
SN	0	number of SNPs:	19566
SN	0	number of indels:	13554
Filter SNPs near INDELs: vairants_3
SN	0	number of SNPs:	15025
SN	0	number of indels:	10566
Extract SNPs: snps
SN	0	number of SNPs:	14652
SN	0	number of indels:	0

Array ID: 5, Chromosome: 4...
variants_raw stats: 
SN	0	number of SNPs:	3647
SN	0	number of indels:	1008
Filter SNPs with low quality: vairants_1
SN	0	number of SNPs:	311
SN	0	number of indels:	254
Filter SNPs with bad individual stuff: vairants_2
SN	0	number of SNPs:	311
SN	0	number of indels:	254
Filter SNPs near INDELs: vairants_3
SN	0	number of SNPs:	261
SN	0	number of indels:	219
Extract SNPs: snps
SN	0	number of SNPs:	256
SN	0	number of indels:	0

Array ID: 6, Chromosome: X...
variants_raw stats: 
SN	0	number of SNPs:	228538
SN	0	number of indels:	71337
Filter SNPs with low quality: vairants_1
SN	0	number of SNPs:	16821
SN	0	number of indels:	18931
Filter SNPs with bad individual stuff: vairants_2
SN	0	number of SNPs:	16821
SN	0	number of indels:	18931
Filter SNPs near INDELs: vairants_3
SN	0	number of SNPs:	11950
SN	0	number of indels:	14740
Extract SNPs: snps
SN	0	number of SNPs:	11589
SN	0	number of indels:	0

Array ID: 7, Chromosome: Y...
variants_raw stats: 
SN	0	number of SNPs:	1686
SN	0	number of indels:	269
Filter SNPs with low quality: vairants_1
SN	0	number of SNPs:	455
SN	0	number of indels:	84
Filter SNPs with bad individual stuff: vairants_2
SN	0	number of SNPs:	455
SN	0	number of indels:	84
Filter SNPs near INDELs: vairants_3
SN	0	number of SNPs:	387
SN	0	number of indels:	72
Extract SNPs: snps
SN	0	number of SNPs:	386
SN	0	number of indels:	0
```
- We could see that the most influential QC step is step 1, which excelue around 80%~90% records, which I guess should be kind of too strict? Or maybe the data quality is not so good, hence 80% may still be a resonable rate. 

# Problem 3 & 4
- For problem 3, we use vcftools's to select out X chromosome's 1~1M region and apply `--012` option to output a individual vs genotype matrix. The outputs include three files which are: `xx.012` (genotype matrix), `xx.012.indv` (individual info) and `xx.012.pos` (genotype position info). The code is as below: 
```sh
#!/usr/bin/env bash

#SBATCH --job-name=ee283_hw5
#SBATCH -A CLASS-ECOEVO283
#SBATCH -p standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2  
#SBATCH --error=log/slurm-%J.log
#SBATCH --output=log/slurm-%J.log

# activate conda env
source ~/miniconda3/etc/profile.d/conda.sh
conda activate bio

# paths
data_dir=/pub/renl6/ee283/hw5/problem2
out_dir=/pub/renl6/ee283/hw5/problem3

# convert format
x_variants=$data_dir/SNPs.X.vcf.gz
x_genotypes=$out_dir/genotypes.X
vcftools --gzvcf $x_variants --chr X --from-bp 1 --to-bp 1000000 --out $x_genotypes --012
```

- Then we use R to visualize problem 3 and select out homozygous genotypes to visualize problem 4. The code and results can be seen in another jupyter notebook file called `hw5_p3_p4.ipynb`.