library(optparse)
library(tidyverse, quietly=T)
library(dplyr, quietly=T)
library(reshape2)
library(stringr)

option_list <- list(
  make_option(c('--data'), help='filepath to data rds'),
  make_option(c('--index'), help='filepath to stan model'),
  make_option(c('--out'), help='filepath to output file')
)

opt <- parse_args(OptionParser(option_list=option_list))

df = read.csv(opt$data)

df['tfbm'] = str_split_fixed(df$architecture, '-', 2)[, 1]
df['tre'] = str_split_fixed(df$architecture, ',', 2)[, 1]

ctrl_tres = unique(df[c('tre', 'is.ctrl')])
ctrl_tres = ctrl_tres[ctrl_tres$is.ctrl, ]
set.seed(opt$index)

ctrl_tres_to_re_add = ctrl_tres$tre %>% sample(as.integer((nrow(ctrl_tres)) / 2))
df[df$tre %in% ctrl_tres_to_re_add, 'is.ctrl'] = FALSE
write.csv(df, opt$out, row.names=F)

