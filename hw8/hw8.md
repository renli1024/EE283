# Problem 1, 2 & 3
- For the three problems, we first read into the data by funciotn `read_tsv()`. Then we add the `treat` column using `mutate(treat=str_sub(pool,2,2))`, and do grouping by `chr` and `pos` columns. Then we use `nest()` function to make the tibble to column-list format. Since there seems a lot groups that have less than 2 factors and cause errors, we only select first 15 rows to run the code. By removing the outlier rows we should be able to run the code for the whole dataset. Then we use `map()` function to apply the fit model to each chr-pos group, and extract the p-value of treat:founder interaction. We run the two models separately and get the results, and then use `left_join()` function to concatenate into one single tibble. 

- The code can be seen below:
```r
library(tidyverse) 
setwd('/data/homezvol1/renl6/ee283/hw8')

# read in data
cat('\n')
cat('--- Reading data ---\n')
mal = read_tsv("allhaps.malathion.200kb.txt.gz")
mal

# # A tibble: 208,128 × 5
#    chr      pos pool  founder   freq
#    <chr>  <dbl> <chr> <chr>    <dbl>
#  1 chrX  316075 mcF   A1      0.0077
#  2 chrX  316075 mcF   A2      0.0003
#  3 chrX  316075 mcF   A3      0.0527
#  4 chrX  316075 mcF   A4      0.632 
#  5 chrX  316075 mcF   A5      0.0804
#  6 chrX  316075 mcF   A6      0.0338
#  7 chrX  316075 mcF   A7      0.17  
#  8 chrX  316075 mcF   AB8     0.0232
#  9 chrX  336075 mcF   A1      0.013 
# 10 chrX  336075 mcF   A2      0.0003

# define the functions
my_model1 = function(df){ 
  out = anova(lm(asin(sqrt(freq)) ~ treat + founder + treat:founder, data=df))
  out
}
extract_mod1_interac_pval = function(anova){
  -log(anova[3,5]) / log(10)
}

my_model2 = function(df){ 
  out = anova(lm(asin(sqrt(freq)) ~ founder + treat %in% founder, data=df))
  out
}
extract_mod2_interac_pval = function(anova){
  -log(anova[2,5]) / log(10)
}

# rows having <2 factors, which will cause errors
# `chr = "chr2R"` `pos = 288099`
# `chr = "chr3L"` `pos = 26228478
# `chr = "chr3L"` `pos = 26248478`
# `chr = "chr3L"` `pos = 26268478`
# `chr = "chr3L"` `pos = 26288478`
# ...

# model1 results
cat('\n')
cat('--- Running model 1 results... ---\n')
mod1_results = mal %>%
  mutate(treat=str_sub(pool,2,2)) %>%
  group_by(chr, pos) %>%
  nest() %>%
  head(15) %>%
  mutate(myMod1 = map(data, my_model1)) %>%
  mutate(interac_pval1 = map_dbl(myMod1, extract_mod1_interac_pval)) %>%
  select(-myMod1) %>%
  select(-data)
mod1_results

# # A tibble: 15 × 3
# # Groups:   chr, pos [15]
#    chr      pos interac_pval1
#    <chr>  <dbl>         <dbl>
#  1 chrX  316075         1.04 
#  2 chrX  336075         0.982
#  3 chrX  356075         1.17 
#  4 chrX  376075         1.04 
#  5 chrX  396075         0.869
#  6 chrX  416075         0.793
#  7 chrX  436075         0.820
#  8 chrX  456075         0.724
#  9 chrX  476075         0.643
# 10 chrX  496075         0.575
# 11 chrX  516075         0.525
# 12 chrX  536075         0.506
# 13 chrX  556075         0.507
# 14 chrX  576075         0.451
# 15 chrX  596075         0.404


# model2 results
cat('\n')
cat('--- Running model 2 results... ---\n')
mod2_results = mal %>%
  mutate(treat=str_sub(pool,2,2)) %>%
  group_by(chr, pos) %>%
  nest() %>%
  head(15) %>%
  mutate(myMod2 = map(data, my_model2)) %>%
  mutate(interac_pval2 = map_dbl(myMod2, extract_mod2_interac_pval)) %>%
  select(-myMod2) %>%
  select(-data)
mod2_results

# # A tibble: 15 × 3
# # Groups:   chr, pos [15]
#    chr      pos interac_pval2
#    <chr>  <dbl>         <dbl>
#  1 chrX  316075         0.923
#  2 chrX  336075         0.888
#  3 chrX  356075         1.08 
#  4 chrX  376075         0.952
#  5 chrX  396075         0.789
#  6 chrX  416075         0.676
#  7 chrX  436075         0.698
#  8 chrX  456075         0.610
#  9 chrX  476075         0.538
# 10 chrX  496075         0.479
# 11 chrX  516075         0.434
# 12 chrX  536075         0.417
# 13 chrX  556075         0.417
# 14 chrX  576075         0.367
# 15 chrX  596075         0.325


# join two models' results
cat('\n')
cat('--- Merging two models results... ---\n')
results = mod1_results %>% left_join(mod2_results)
results

# # A tibble: 15 × 4
# # Groups:   chr, pos [15]
#    chr      pos interac_pval1 interac_pval2
#    <chr>  <dbl>         <dbl>         <dbl>
#  1 chrX  316075         1.04          0.923
#  2 chrX  336075         0.982         0.888
#  3 chrX  356075         1.17          1.08 
#  4 chrX  376075         1.04          0.952
#  5 chrX  396075         0.869         0.789
#  6 chrX  416075         0.793         0.676
#  7 chrX  436075         0.820         0.698
#  8 chrX  456075         0.724         0.610
#  9 chrX  476075         0.643         0.538
# 10 chrX  496075         0.575         0.479
# 11 chrX  516075         0.525         0.434
# 12 chrX  536075         0.506         0.417
# 13 chrX  556075         0.507         0.417
# 14 chrX  576075         0.451         0.367
# 15 chrX  596075         0.404         0.325
```

- From the two models' results we can see that there are some positions showing high -log10(p-value) significance, which means the haplotypes are enriching at these loci and may be protective haplotypes.