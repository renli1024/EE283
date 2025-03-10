# Problem 1
- In this problem, we use dataframe subsetting operation and R `subset()` function to replace the tidyverse code, and then save the results (sample names) and dataframe to disk. The code can be found below: 
```r
library(tidyverse)

data_dir = '/pub/renl6/ee283/alignment/RNAseq'
out_dir = '/pub/renl6/ee283/hw7/problem1'
meta_path = file.path(data_dir, 'RNAseq384_SampleCoding.txt')
meta = read_tsv(meta_path)
meta

# aligned samples' name
# 21148_B_0, 21148_E_0, 21286_B_0, 21286_E_0
# 22162_B_0, 22162_E_0, 21297_B_0, 21297_E_0
# 21029_B_0, 21029_E_0, 22052_B_0, 22052_E_0
# 22031_B_0, 22031_E_0, 21293_B_0, 21293_E_0
# 22378_B_0, 22378_E_0, 22390_B_0, 22390_E_0

# select columns
meta_2 <- meta[, c("RILcode", "TissueCode", "Replicate", "FullSampleName")]

# filter RILcode
ril_filter <- c(21148, 21286, 22162, 21297, 21029, 22052, 22031, 21293, 22378, 22390)
meta_2 <- subset(meta_2, RILcode %in% ril_filter)

# filter tissue code
meta_2 <- subset(meta_2, TissueCode %in% c("B", "E"))

# filter replicates
meta_2 <- subset(meta_2, Replicate == "0")

# save data
for(i in 1:nrow(meta_2)){
  file_name = paste(meta_2$RILcode[i], meta_2$TissueCode[i],
                    meta_2$Replicate[i], sep='_')
  file_name = paste('/pub/renl6/ee283/alignment/RNAseq/', file_name, '.sort.bam\n', sep='')
  cat(file_name, 
      file=file.path(out_dir, 'shortRNAseq.names.txt'), append=TRUE)
}

write_tsv(meta_2, file.path(out_dir, 'shortRNAseq.txt'))
```
- Then we use `subread` package to calculate the counts for each gene in each sample, which is as following:
```sh
#!/usr/bin/env bash

#SBATCH --job-name=ee283_hw7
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

data_dir='/pub/renl6/ee283/hw7/problem1'
gtf='/pub/renl6/ee283/data/ref/dmel-all-r6.13.gtf'

# the program expects a space delimited set of files...
bam_names=`cat $data_dir/shortRNAseq.names.txt | tr "\n" " "`
featureCounts $bam_names -p -T 8 -t exon -g gene_id -Q 30 -F GTF -a $gtf -o $data_dir/fly_counts.txt
```

# Problem 2 & 3
In this problem, we first extract out the `subread` counting results, and then use `DESeq2` package to model the gene differential expression pattern (including fold-change and pvalue), then we use a set of plot packages to visualize the results. The code and plots are as below: 
```r
library( "DESeq2" )
library( "gplots" )
library( "RColorBrewer" )
library( "genefilter" )
library( "ggplot2" )

# read sample info
data_dir = '~/Code/test_R'
sampleInfo = read.table(file.path(data_dir, 'shortRNAseq.txt'), header=TRUE)
sampleInfo$FullSampleName = as.character(sampleInfo$FullSampleName)

# read count results
countdata = read.table(file.path(data_dir, 'fly_counts.txt'), header=TRUE, row.names=1)

# Remove first five columns (chr, start, end, strand, length)
countdata = countdata[ ,6:ncol(countdata)]

# Remove crap from colnames in countdata
# name: X.pub.renl6.ee283.alignment.RNAseq.22390_E_0.sort.bam
# after replacing: 22390E0
temp = colnames(countdata)
temp = gsub("X.pub.renl6.ee283.alignment.RNAseq.", "", temp)
temp = gsub(".sort.bam", "", temp)
temp = gsub("_", "", temp)
colnames(countdata) = temp

# check if everything match up...
# cbind(temp, sampleInfo$FullSampleName, temp == sampleInfo$FullSampleName)
cat('all names match up:', all(temp == sampleInfo$FullSampleName))


# create DEseq2 object & run DEseq
dds = DESeqDataSetFromMatrix(countData=countdata, colData=sampleInfo,
                             design=~TissueCode)
dds = DESeq(dds)
res = results( dds )
res


plotMA( res, ylim = c(-1, 1) )
plotDispEsts( dds )
hist( res$pvalue, breaks=20, col="grey" )

# log transform
rld = rlog( dds )
# this is where you could just extract the log transformed normalized data for each sample ID, and then roll your own analysis
head( assay(rld) )
mydata = assay(rld)
sampleDists = dist( t( assay(rld) ) )


# heat map
sampleDistMatrix = as.matrix( sampleDists )
rownames(sampleDistMatrix) = rld$TissueCode
colnames(sampleDistMatrix) = NULL
colours = colorRampPalette( rev(brewer.pal(9, "Blues")) )(255)
heatmap.2( sampleDistMatrix, trace="none", col=colours)

# PCs, which can tell tissue apart
print( plotPCA( rld, intgroup = "TissueCode") )

# heat map with gene clustering
# these are the top genes (that tell tissue apart no doubt)
topVarGenes <- head( order( rowVars( assay(rld) ), decreasing=TRUE ), 35 )
heatmap.2( assay(rld)[ topVarGenes, ], scale="row", trace="none", dendrogram="column", col = colorRampPalette( rev(brewer.pal(9, "RdBu")) )(255))

# volcano plot
# covert to dataframe
res_df <- as.data.frame(res)

# add significant labels
res_df$Significance <- "Not Significant"
res_df$Significance[res_df$padj < 0.05 & res_df$log2FoldChange > 1] <- "Upregulated"
res_df$Significance[res_df$padj < 0.05 & res_df$log2FoldChange < -1] <- "Downregulated"

ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), color = Significance)) +
  geom_point(alpha = 0.8, size = 1.5) +
  scale_color_manual(values = c("Downregulated" = "blue", "Not Significant" = "gray", "Upregulated" = "red")) +
  theme_minimal() +
  xlab("log2 Fold Change") +
  ylab("-log10 Adjusted P-value") +
  ggtitle("Volcano Plot of DESeq2 Results") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") 
```
- counts vs fold-change plot: 
<div align="center">
  <img src="figs/1_counts_vs_fc.png" alt="counts_vs_fc" width="800">
</div> 

- counts vs dispersion plot: 
<div align="center">
  <img src="figs/2_counts_vs_dispersion.png" alt="counts_vs_dispersion" width="800">
</div> 

- pvalue distribution plot: 
<div align="center">
  <img src="figs/3_pvalue_distribution.png" alt="pvalue_distribution" width="800">
</div> 

- gene heatmap plot: 
<div align="center">
  <img src="figs/4_gene_heatmap.png" alt="gene_heatmap" width="800">
</div> 

- gene cluster plot: 
<div align="center">
  <img src="figs/5_gene_cluster.png" alt="gene_cluster" width="800">
</div> 

- gene cluster heatmap plot: 
<div align="center">
  <img src="figs/5_gene_cluster_heatmap.png" alt="gene_cluster_heatmap" width="800">
</div> 

- volcano plot: 
<div align="center">
  <img src="figs/6_vocano_plot.png" alt="vocano_plot" width="800">
</div> 