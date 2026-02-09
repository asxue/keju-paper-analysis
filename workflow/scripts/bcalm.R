library(rjson)
library(BCalm)
library(optparse)
library(dplyr)
library(tidyverse)

option_list <- list(
    make_option(c('--df')),
    make_option(c('--datamap')),
    make_option(c('--out'))
)

opt <- parse_args(OptionParser(option_list=option_list))

df = read.csv(opt$df)
datamap = read.csv(opt$datamap)
var_df <- create_var_df(df, datamap)
dna_var <- create_dna_df(var_df)
rna_var <- create_rna_df(var_df)
BcVariantMPRASetExample <- MPRASet(DNA = dna_var, RNA = rna_var, eid = row.names(dna_var), barcode = NULL)

nr_reps = (length(colnames(df)) - 2) / 2
bcs <- ncol(dna_var) / nr_reps
design <- data.frame(intcpt = 1, alt = grepl("alt", colnames(BcVariantMPRASetExample)))
block_vector <- rep(1:nr_reps, each=bcs)
mpralm_fit_var <- mpralm(object = BcVariantMPRASetExample, design = design, aggregate = "none", normalize = TRUE, model_type = "corr_groups", plot = FALSE, block = block_vector)

top_var <- topTable(mpralm_fit_var, coef = 2, number = Inf)
write.csv(top_var, opt$out)