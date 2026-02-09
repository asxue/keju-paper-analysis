library(tidyverse)
library(dplyr)
library(MPRAnalyze)
library(BiocParallel)
library(optparse)
library(rjson)

option_list <- list(
    make_option(c('--dna'), help='filepath to input dna csv file'),
    make_option(c('--rna'), help='filepath to input rna csv file'),
    make_option(c('--dna_ano'), help='filepath to input dna annotation csv file'),
    make_option(c('--rna_ano'), help='filepath to input rna annotation csv file'),
    make_option(c('--out'), help='filepath to output rds file'),
    make_option(c('--cores'), type='integer', default=12, help='number of cores to use'),
    make_option(c('--label_controls'), action='store_true', 
                default=F, help='run mpranalyze by labeling controls'),
    make_option(c('--controls'), help='path to controls csv file'),
    make_option(c('--config'), help='path to config file')
)

opt <- parse_args(OptionParser(option_list=option_list))
config = fromJSON(file=opt$config)

#CHANGE FOR YOUR COMPUTER
param <- MulticoreParam(workers = opt$cores)

ready_dna_mat = read.csv(opt$dna, row.names=1)
ready_rna_mat = read.csv(opt$rna, row.names=1)

dna_col_ano = read.csv(opt$dna_ano)
dna_col_ano$barcode = dna_col_ano$barcode %>% as.factor

# if ("batch" %in% colnames(dna_col_ano)) {
#     dna_col_ano$batch = dna_col_ano$batch %>% as.factor
# }

if ("condition_n" %in% colnames(dna_col_ano)) {
    dna_col_ano$condition_n = dna_col_ano$condition_n %>% as.factor
}

rna_col_ano = read.csv(opt$rna_ano)
rna_col_ano$barcode = rna_col_ano$barcode %>% as.factor
rna_col_ano$batch = rna_col_ano$batch %>% as.factor
rna_col_ano$condition = rna_col_ano$condition %>% as.factor
rna_col_ano$condition_n = rna_col_ano$condition_n %>% as.factor

if (opt$label_controls) {
    controls = read.csv(opt$controls)$x %>% as.logical %>% as.vector
    obj <- MpraObject(dnaCounts = as.matrix(ready_dna_mat), 
                      rnaCounts = as.matrix(ready_rna_mat),
                      dnaAnnot = as.data.frame(dna_col_ano), 
                      rnaAnnot = as.data.frame(rna_col_ano), 
                      controls = controls, 
                      BPPARAM = param)
} else {
    obj <- MpraObject(dnaCounts = as.matrix(ready_dna_mat), 
                      rnaCounts = as.matrix(ready_rna_mat),
                      dnaAnnot = as.data.frame(dna_col_ano), 
                      rnaAnnot = as.data.frame(rna_col_ano), 
                      BPPARAM = param)
}

if ("condition_n" %in% colnames(dna_col_ano)) {
    obj <- estimateDepthFactors(obj, lib.factor = c("condition_n"),
                                which.lib = "dna", 
                                depth.estimator = "uq")
} else {
    obj <- estimateDepthFactors(obj,
                            which.lib = "dna", 
                            depth.estimator = "uq")
}
obj <- estimateDepthFactors(obj, lib.factor = c("batch", "condition_n"),
                            which.lib = "rna", 
                            depth.estimator = "uq")

if (config$paired) {
    quant_dna_design = ~ batch + condition_n
    dna_design = ~ barcode + batch + condition_n
} else {
    if ("condition_n" %in% colnames(dna_col_ano)) {
        # multiple dna batches
        dna_design = ~ barcode + condition_n
        quant_dna_design = ~ condition_n
    } else {
        # one dna batch
        dna_design = ~ barcode 
        quant_dna_design = ~ 1
    }
}

print(dna_design)

obj <- analyzeQuantification(obj,
    dnaDesign = quant_dna_design,
    rnaDesign = ~ 1,
    BPPARAM = param
)

obj <- analyzeComparative(obj = obj,
                        dnaDesign = dna_design,
                        rnaDesign = ~condition_n,
                        reducedDesign = ~1,
                        BPPARAM = param
                        )

saveRDS(obj, opt$out)
