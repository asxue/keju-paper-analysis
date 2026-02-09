library(tidyverse)
library(dplyr)
library(MPRAnalyze)
library(binr)
library(pracma)
library(optparse)
library(matrixStats)
library(rjson)

# changelog: replaced treatment_n with treatment

option_list <- list(
  make_option(c('--data'), help='filepath to data file'),
  make_option(c('--dna'), help='filepath to output dna csv file'),
  make_option(c('--rna'), help='filepath to output rna csv file'),
  make_option(c('--dna_ano'), help='filepath to output dna annotation csv file'),
  make_option(c('--rna_ano'), help='filepath to output rna annotation csv file'),
  make_option(c('--controls'), help='filepath to output controls csv file'),
  make_option(c('--config'), help='filepath to config json')
  # make_option(c('--only_controls'), action='store_true', default=F, help='process only controls'),
)

opt <- parse_args(OptionParser(option_list=option_list))

cur_comp_data = read_csv(opt$data)
config = fromJSON(file=opt$config)

print(cur_comp_data %>% head)
dna_mat = cur_comp_data %>%
    select(DNA_count, architecture, barcode_n, dna_batch, treatment) %>%
    unique() %>%
    pivot_wider(id_cols = c("architecture"),
                values_from = c("DNA_count"),
                names_from = c("dna_batch", "barcode_n", "treatment"),
                names_sep = "-")

print(dna_mat %>% head)
#Create a rna df
rna_mat = cur_comp_data %>%
  select(RNA_count, architecture, barcode_n, treatment, batch, is_ctrl) %>%
  pivot_wider(id_cols = c("architecture", "is_ctrl"),
              values_from = c("RNA_count"),
              names_from = c("batch", "barcode_n", "treatment"),
              names_sep = "-")

#Extract control booleans
# controls = rna_mat$class == "scramble" | rna_mat$class == "spacer"
controls = rna_mat$is_ctrl

rna_mat %>% select(-is_ctrl) %>% column_to_rownames("architecture") -> ready_rna_mat
dna_mat %>% column_to_rownames("architecture") -> ready_dna_mat

dna_col_ano = str_split_fixed(colnames(ready_dna_mat), '-', 3) %>% as.data.frame
colnames(dna_col_ano) = c('batch', 'barcode', 'condition')

dna_col_ano$batch = as.factor(dna_col_ano$batch)
dna_col_ano$barcode = as.factor(dna_col_ano$barcode)
dna_col_ano$condition_n = match(dna_col_ano$condition, c(config$control_treatments, config$alts))

rna_col_ano = str_split_fixed(colnames(ready_rna_mat), '-', 3) %>% as.data.frame
colnames(rna_col_ano) = c('batch', 'barcode', 'condition')

rna_col_ano$batch = as.factor(rna_col_ano$batch)
rna_col_ano$barcode = as.factor(rna_col_ano$barcode)
rna_col_ano$condition_n = match(rna_col_ano$condition, c(config$control_treatments, config$alts))

ready_rna_mat[is.na(ready_rna_mat)] <- 0
ready_dna_mat[is.na(ready_dna_mat)] <- 0

dir.create(dirname(opt$dna), recursive=T)
write.csv(ready_dna_mat, opt$dna)
write.csv(ready_rna_mat, opt$rna)
write.csv(dna_col_ano, opt$dna_ano, row.names=F)
write.csv(rna_col_ano, opt$rna_ano, row.names=F)
write.csv(controls, opt$controls, row.names=T)