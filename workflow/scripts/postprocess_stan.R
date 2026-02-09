library(tidyverse)
library(dplyr)
library(cmdstanr)
library(optparse)

option_list <- list(
    make_option(c('--fit'), help='path to fit file'),
    make_option(c('--out'), help='path to output draws files')
)

opt <- parse_args(OptionParser(option_list=option_list))

fit = readRDS(opt$fit)

write.csv(fit$draws() %>% as.data.frame, opt$out)