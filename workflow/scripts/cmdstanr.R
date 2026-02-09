library(cmdstanr, quietly=T)
library(rjson)
library(tidyverse)
library(dplyr)
library(optparse)
# library(parallel)

option_list <- list(
    make_option(c('--input'), help='filepath to data json file'),
    make_option(c('--model'), help='filepath to stan modeling file'),
    make_option(c('--out'), help='filepath to output rds file'),
    make_option(c('--out_draws'), help='file to save draws to'),
    make_option(c('--save_object'), action='store_true', default=FALSE),
    make_option(c('--out_object'), help='file to save object to'),
    make_option(c('--save_draws'), action='store_true', 
            default=F, help='save draws of fit')
)

# print(parallel::detectCores())
opt <- parse_args(OptionParser(option_list=option_list))
set_cmdstan_path('/u/home/a/asxue/project-hjp/mambaforge/envs/cmdstanr/bin/cmdstan/')

data = fromJSON(file=opt$input)
# set_cmdstan_path('/u/home/a/asxue/project-hjp/cmdstan-2.35.0')
print(cmdstan_path())
# data$Np = data.matrix(data$Np)

mod <- cmdstan_model(opt$model)

fit <- mod$sample(
    data = data,
    seed = 1,
    chains = 4,
    parallel_chains = 4
)

# fit$save_object(file=opt$out)
fit_summary = fit$summary()
rownames(fit_summary) = fit_summary$variable
write.csv(fit_summary, opt$out)

print(fit$diagnostic_summary())

if (opt$save_draws) {
    write.csv(fit$draws() %>% as.data.frame, opt$out_draws)
}

if (opt$save_object) {
    fit$save_object(file=opt$out_object)
}
