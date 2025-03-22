# Problem 1
- In this problem we adjust the four plots' attributes to make the figure looks better. For the plot `P1`, we reduce the points' size and opacity, to make the large number of dots less crowding. For the plot `P2` and `P3`, we rotate the x-axis's tick labels and decrease the size, to make the labels look clearer. We also adjust the dot size and opacity of `P3` to make the points not covering the boxes. For the plot `P4`, we adjust the number of bins to make the histogram plot bars wider. The resulting code and figures can be seen below. 
```R
library(tidyverse) 
library(nycflights13)
library(gridExtra)
library(grid)
library(patchwork)
setwd('/Users/renli/Code/test_R/ee283_hw9')

P1 <- ggplot(flights, aes(x=distance,y=arr_delay)) +
  geom_point(size=1, alpha=0.5) + 
  geom_smooth(size=1)

temp_flights <- flights %>% 
  group_by(carrier) %>% 
  summarize(m_arr_delay = mean(arr_delay,na.rm=TRUE)) 

P2 <- ggplot(temp_flights, aes(x=carrier,y= m_arr_delay)) +
  geom_bar(stat="identity") +
  theme(axis.text.x = element_text(angle=90, hjust=1, size=5))

P3 <- ggplot(flights, aes(x=carrier, y=arr_delay)) +
  geom_boxplot(outlier.size=0.01, outlier.alpha=0.1)  + 
  theme(axis.text.x = element_text(angle=90, hjust=1, size=5))

P4 <- ggplot(flights, aes(x=arr_delay)) + 
  geom_histogram(bins=20)

png("patch.fig1.png", width = 7, height = 6, units="in", res = 600)
(P1 | P2) / (P3 | P4)
graphics.off()
```

<div align="center">
  <img src="figs/problem1.png" alt="problem1" width="800">
</div> 


# Problem 2
- We make a 4 panel figure for week 7's volcano plot. I randomly assign a 1~4 group label to each gene to simulate different gene groups, and use `facet_wrap()` function to subset and plot each subgroup's gene volcano plot. The code and figures can be seen below.
```r
library( "DESeq2" )
library( "gplots" )
library( "RColorBrewer" )
library( "genefilter" )
library( "ggplot2" )
library(gridExtra)
library(grid)

# read sample info
data_dir = '/Users/renli/Code/test_R/ee283_hw7'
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
# throw out lowly expressed genes?? ... I leave this as an exercise
# add external annotation to "gene ids"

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
res_df$Significance = "Not Significant"
res_df$Significance[res_df$padj < 0.05 & res_df$log2FoldChange > 1] <- "Upregulated"
res_df$Significance[res_df$padj < 0.05 & res_df$log2FoldChange < -1] <- "Downregulated"

# randomly group the genes
set.seed(123)
res_df$group <- sample(1:4, nrow(res_df), replace = TRUE)

ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), color = Significance)) +
  geom_point(alpha = 0.8, size = 1) +
  scale_color_manual(values = c("Downregulated" = "blue", "Not Significant" = "gray", "Upregulated" = "red")) +
  theme_minimal() +
  xlab("log2 Fold Change") +
  ylab("-log10 Adjusted P-value") +
  ggtitle("Volcano Plot of DESeq2 Results") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
  facet_wrap(~group)
```

<div align="center">
  <img src="figs/problem2.png" alt="problem2" width="800">
</div>

# Problem 3/4/5
- For these problems, we use week 8's p-value extraction code and rename the variables as the qqman format, which includes `CHR`, `BP` and `SNP` columns. Then we use qqman package's `manhattan()` function and myManhattan package's `myManhattan()` function to plot the figures. For the problem 5, we draw a scatter plot whose x-axis is model1's p-value and y-axis is model2's p-value, and then use `patchwork` package to put the plot together with the myManhattan's two plots. The code can be seen below.
```r
library(tidyverse)
library(qqman)
source('myManhattan/myManhattanFunction.R')
setwd('/Users/renli/Code/test_R/ee283_hw9')

# read in data
mal = read_tsv("allhaps.malathion.200kb.txt.gz")
mal

# define the funcs
my_model1 = function(df){
  # print(n_distinct(df$treat))
  # print(n_distinct(df$founder))
  # print(n_distinct(df$freq))
  # filter our 1 factor level variables (will cause error for lm model)
  if ((n_distinct(df$treat)==1) | (n_distinct(df$founder)==1) | n_distinct(df$freq)==1){
    return(NA)
  }
  else{
    out = anova(lm(asin(sqrt(freq)) ~ treat + founder + treat:founder, data=df))
    return(out) 
  }
}
extract_mod1_interac_pval = function(anova){
  # -log(anova[3,5]) / log(10)
  anova[3,5]
}

my_model2 = function(df){
  if ((n_distinct(df$treat)==1) | (n_distinct(df$founder)==1) | n_distinct(df$freq)==1){
    return(NA)
  }
  else{
    out = anova(lm(asin(sqrt(freq)) ~ founder + treat %in% founder, data=df))
    return(out)
  }
}
extract_mod2_interac_pval = function(anova){
  # -log(anova[2,5]) / log(10)
  anova[2,5]
}

# model 1 results
mod1_results = mal %>%
  mutate(treat=str_sub(pool,2,2)) %>%
  group_by(chr, pos) %>%
  nest() %>%
  mutate(myMod1 = map(data, my_model1)) %>%
  # remove NAs
  filter(!is.na(myMod1)) %>%
  mutate(P = map_dbl(myMod1, extract_mod1_interac_pval)) %>%
  select(-myMod1) %>%
  select(-data) %>%
  ungroup() %>%
  # Remove chr prefix
  mutate(CHR = gsub("chr", "", chr)) %>%
  # convert chr to numerical format
  mutate(CHR = case_when(
           CHR == "X"  ~ 23,
           CHR == "2L" ~ 2,
           CHR == "2R" ~ 2,
           CHR == "3L" ~ 3,
           CHR == "3R" ~ 3,
           TRUE ~ NA
         )) %>%
  filter(!is.na(CHR)) %>%
  mutate(BP=pos) %>%
  # SNP = row id
  mutate(SNP = row_number())
mod1_results

# model 2 results
mod2_results = mal %>%
  mutate(treat=str_sub(pool,2,2)) %>%
  group_by(chr, pos) %>%
  nest() %>%
  mutate(myMod2 = map(data, my_model2)) %>%
  # remove NAs
  filter(!is.na(myMod2)) %>%
  mutate(P = map_dbl(myMod2, extract_mod2_interac_pval)) %>%
  select(-myMod2) %>%
  select(-data) %>%
  ungroup() %>%
  # Remove chr prefix
  mutate(CHR = gsub("chr", "", chr)) %>%
  # convert chr to numerical format
  mutate(CHR = case_when(
    CHR == "X"  ~ 23,
    CHR == "2L" ~ 2,
    CHR == "2R" ~ 2,
    CHR == "3L" ~ 3,
    CHR == "3R" ~ 3,
    TRUE ~ NA
  )) %>%
  filter(!is.na(CHR)) %>%
  mutate(BP=pos) %>%
  # SNP = row id
  mutate(SNP = row_number())
mod2_results

manhattan(mod1_results)
manhattan(mod2_results)

my_p1 = myManhattan(mod1_results)
my_p2 = myManhattan(mod2_results)

# combine two model's results
results = tibble(mod1_P = mod1_results$P, 
                 mod2_P = mod2_results$P)
compare_p = ggplot(results, aes(x=mod1_P, y=mod2_P)) +
  geom_point()

# plot
library(patchwork)
(my_p1 / my_p2) | compare_p + 
  plot_layout(widths = c(2, 1))
```

- qqman package's plots are below (model1: top, model2: bottom). We can see that the two models' results are almost the same, which shows very similar significance trend.  
<div align="center">
  <img src="figs/problem3_1.png" alt="problem3_1" width="800">
</div>

<div align="center">
  <img src="figs/problem3_2.png" alt="problem3_2" width="800">
</div>

- myManhattan package's plots are below (model1: top, model2: bottom). We can see the similar plots with qqman's results.
<div align="center">
  <img src="figs/problem4_1.png" alt="problem4_1" width="800">
</div>

<div align="center">
  <img src="figs/problem4_2.png" alt="problem4_2" width="800">
</div>

- Model1 and model2's p-value comparison plot is as below. We could see that there is a nearly diagonal line on the plot, which verifies that our two models' results are consistent with each other.

<div align="center">
  <img src="figs/problem5.png" alt="problem5" width="800">
</div>