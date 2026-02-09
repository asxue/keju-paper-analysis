library(tidyverse)
library(dplyr)
library(optparse)

option_list <- list(
  make_option(c('--data'), help='data filepath'),
  make_option(c('--dna_threshold'), help='minimum dna count', default=5),
  make_option(c('--rna_threshold'), help='minimum rna count', default=5),
  make_option(c('--barcode_threshold'), help='minimum number of barcodes to keep enhancer', default=10),
  make_option(c('--out'), help='output filepath')
)

opt <- parse_args(OptionParser(option_list=option_list))

df = read.csv(opt$data)
df$DNA_sample.id = df$DNA_sample_number %>% as.factor %>% as.integer
df[is.na(df)] = 0
# df = df[complete.cases(df), ]
# df = df[(df$DNA_count > opt$dna_threshold) & (df$RNA_count > opt$rna_threshold), ]

df$thresholded = (df$DNA_count < opt$dna_threshold) | (df$RNA_count < opt$rna_threshold)
barcode_table = table(df[c('architecture', 'thresholded')])
keep_barcode = barcode_table[, 'FALSE'] > (10 * length(df$RNA_sample_number %>% unique))
keep_barcode = (barcode_table[,1] %>% as.data.frame %>% rownames)[keep_barcode]
df = df[df$architecture %in% keep_barcode, ]
# counts_table = table(df[c('architecture', 'RNA_sample_number')]) 
# arch_to_keep = (counts_table[rowMeans(counts_table) > opt$barcode_threshold,] %>% as.data.frame)$architecture %>% unique 
# df = df[(df$architecture %in% arch_to_keep), ]
df['is_ctrl'] = df$class == 'scramble' | df$class == 'spacer'

# added afterwards
df['correction_factor'] = str_split_fixed(df$architecture, ', ', 4)[, 4]
df['tfbm'] = str_split_fixed(df$architecture, ':', 2)[, 1]
if ('run' %in% colnames(df)) {
    df$batch = paste0(as.character(df$run), ':', as.character(df$RNA_sample_number))
    df$dna_batch = paste0(as.character(df$run), ':', as.character(df$DNA_sample_number))
} else {
    df$batch = paste0(as.character(df$RNA_sample_number))
    df$dna_batch = as.character(df$DNA_sample_number)
}
df = df[order(df$architecture), ]

write.csv(df, opt$out, row.names=F)