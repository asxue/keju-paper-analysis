library(MPRAnalyze)
library(tidyverse)
library(dplyr)
library(optparse)

option_list <- list(
    make_option(c('--fit'), help='path to fit file'),
    make_option(c('--lrt'), help='path to output lrt file'),
    make_option(c('--disp'), help='path to output dispersion file'),
    make_option(c('--alpha'), help='path to output alpha file')
)

opt <- parse_args(OptionParser(option_list=option_list))
print(opt$fit)

fit = readRDS(opt$fit)
write.csv(testLrt(fit), opt$lrt)
write.csv(getAlpha(fit), opt$alpha)
write.csv(MPRAnalyze::getModelParameters_DNA(fit)[c('disp', '(Intercept)')], opt$disp)