import os 
import glob
from os.path import join

configfile: 'config/config.yml'

# model_files = glob.glob('./workflow/models/*.stan')

model_files = [
    'workflow/models/batch_dispersion.stan',
    # # 'workflow/models/correction_factor_dispersion.stan',
    # # 'workflow/models/batch_correction_factor_dispersion.stan',
    'workflow/models/no_motif.stan',
    'workflow/models/batch_sidispersion.stan',
    'workflow/models/batch_sidispersion_inverted.stan',
    'workflow/models/batch_promoter_sidispersion_inverted.stan',
    'workflow/models/batch_deseq.stan',
    'workflow/models/batch_promoter_deseq.stan',
    # 'workflow/models/no_motif_deseq.stan',
    'workflow/models/transcription_rate_no_motif.stan',
]

models = [os.path.basename(x).split('.stan')[0] for x in model_files]

model_dict = {
    os.path.basename(x).split('.stan')[0]: x for x in model_files
}

data_names = [
    'gfp_adbr2',
    'sf_aicar',
    'sf_atp',
    'htr2a_5ht2a',
    'par1_throm',
    'mrg_3573',
    'neuro2a-sf_neuro2a-fbs',
    'pcdna_thap',
    # 'inoue_kreimer_2018',
    # 'sf_all_compounds',
    # 'gfp_adrb12345',
    'gfp_adrb2-1_split',
    'gfp_adrb2-2_split',
    'gfp_adrb2-3_split',
    'gfp_adrb2-4_split',
    'gfp_adrb2-5_split',
    'sf_zns04_split',
    'sf_dfx_split',
    'sf_licl2_split',
    'sf_aicar_split',
    'sf_dex_split',
    'sf_cdcl2_split',
    # 'inoue_kircher_2017_wt',
    # 'inoue_kircher_2017_mt',
    'sf_pcdna',
    'gfp_pcdna'
]

half_ctrl_data_names = [
    'gfp_adbr2',
    'sf_aicar',
    'sf_atp',
    'htr2a_5ht2a',
    'par1_throm',
    'mrg_3573',
    'neuro2a-sf_neuro2a-fbs',
    'pcdna_thap',
    'inoue_kreimer_2018',
    'gfp_adrb2-1_split',
    'gfp_adrb2-2_split',
    'gfp_adrb2-3_split',
    'gfp_adrb2-4_split',
    'gfp_adrb2-5_split',
    'sf_zns04_split',
    'sf_dfx_split',
    'sf_licl2_split',
    'sf_aicar_split',
    'sf_dex_split',
    'sf_cdcl2_split'
]

standard_models = [
                   'no_motif', 
                   'batch_dispersion', 
                #    'batch_sidispersion', 
                #    'batch_sidispersion_inverted', 
                #    'batch_promoter_sidispersion_inverted',
                #    'batch_promoter_deseq',
                #    'batch_deseq'
                ]
# standard_models = ['no_motif', 'batch_dispersion', 'batch_sidispersion']

# standard_models = ['batch_sidispersion_inverted']
model_map = {
    'gfp_adbr2': standard_models,
    'sf_aicar': standard_models,
    'sf_atp': standard_models,
    'htr2a_5ht2a': standard_models,
    'par1_throm': standard_models,
    'mrg_3573': standard_models,
    'neuro2a-sf_neuro2a-fbs': standard_models,
    'pcdna_thap': standard_models,
    'sf_all_compounds': standard_models,
    'gfp_adrb12345': standard_models,
    'gfp_adrb2-1_split': standard_models,
    'gfp_adrb2-2_split': standard_models,
    'gfp_adrb2-3_split': standard_models,
    'gfp_adrb2-4_split': standard_models,
    'gfp_adrb2-5_split': standard_models,
    'sf_zns04_split': standard_models,
    'sf_dfx_split': standard_models,
    'sf_licl2_split': standard_models,
    'sf_aicar_split': standard_models,
    'sf_dex_split': standard_models,
    'sf_cdcl2_split': standard_models,
    'inoue_kreimer_2018': ['no_motif'],
    'inoue_kircher_2017_wt': ['transcription_rate_no_motif'],
    'inoue_kircher_2017_mt': ['transcription_rate_no_motif'],
    'sf_pcdna': standard_models,
    'gfp_pcdna': standard_models
}

mean_enhancer_model_map = {
    'gfp_adbr2': 'mean_enhancer_no_motif',
    'sf_aicar': 'mean_enhancer_no_motif',
    'sf_atp': 'mean_enhancer_no_motif',
    'htr2a_5ht2a': 'mean_enhancer_no_motif',
    'par1_throm': 'mean_enhancer_no_motif',
    'mrg_3573': 'mean_enhancer_no_motif',
    'neuro2a-sf_neuro2a-fbs': 'mean_enhancer_no_motif',
    'pcdna_thap': 'mean_enhancer_no_motif',
    'sf_all_compounds': 'mean_enhancer_no_motif',
    'gfp_adrb12345': 'mean_enhancer_no_motif',
    'gfp_adrb2-1_split': 'mean_enhancer_no_motif',
    'gfp_adrb2-2_split': 'mean_enhancer_no_motif',
    'gfp_adrb2-3_split': 'mean_enhancer_no_motif',
    'gfp_adrb2-4_split': 'mean_enhancer_no_motif',
    'gfp_adrb2-5_split': 'mean_enhancer_no_motif',
    'sf_zns04_split': 'mean_enhancer_no_motif',
    'sf_dfx_split': 'mean_enhancer_no_motif',
    'sf_licl2_split': 'mean_enhancer_no_motif',
    'sf_aicar_split': 'mean_enhancer_no_motif',
    'sf_dex_split': 'mean_enhancer_no_motif',
    'sf_cdcl2_split': 'mean_enhancer_no_motif',
    'inoue_kreimer_2018': 'mean_enhancer_no_motif',
    # 'inoue_kircher_2017_wt': 'transcription_rate_no_motif',
    # 'inoue_kircher_2017_mt': 'transcription_rate_no_motif',
    'sf_pcdna': 'mean_enhancer_no_motif',
    'gfp_pcdna': 'mean_enhancer_no_motif'
}

model_dict['mean_enhancer_no_motif'] = 'workflow/models/mean_enhancer_no_motif.stan'

single_fits = []
half_ctrl_fits = []

for model in models:
    if 'batch_sidispersion' in model:
        single_fits += expand('workflow/out/fit/{data}/m1/' + model + '_draws.csv', 
                    data=[x for x in data_names if model in model_map[x]],
                )

        half_ctrl_fits += expand('workflow/out/half_ctrls/{data}/fits/sim_{i}_m1_stan_' + model + '.csv',
                    data=[x for x in data_names if model in model_map[x]],
                    i=range(config['n_rep']),
                    model=models
                )
    else:
        single_fits += expand('workflow/out/fit/{data}/m{group_size}/' + model + '_draws.csv', 
                    data=[x for x in data_names if model in model_map[x]],
                    group_size=[1, 10, 25, 50]
                )

        half_ctrl_fits += expand('workflow/out/half_ctrls/{data}/fits/sim_{i}_m{group_size}_stan_' + model + '.csv',
                    data=[x for x in data_names if model in model_map[x]],
                    i=range(config['n_rep']),
                    model=models, 
                    group_size=config['group_sizes'])

    # # motif shrinkage ablation 
    # if model == 'barcode_specific':
    #     single_fits += expand('workflow/out/fit/{data}/m{group_size}/' + 'no_motif' + '_draws.csv', 
    #             data=[x for x in data_names if model in model_map[x]],
    #             group_size=config['group_sizes']
    #         )

    #     half_ctrl_fits += expand('workflow/out/half_ctrls/{data}/fits/sim_{i}_m25_stan_' + 'no_motif' + '.csv',
    #             data=[x for x in data_names if model in model_map[x]],
    #             i=range(config['n_rep']),
    #         ),

mean_enhancer_fits = []
simulation_fits = []

for data in data_names:
    if data in ['gfp_adrb12345', 'sf_all_compounds']:
        continue

    data_model = mean_enhancer_model_map[data]
    mean_enhancer_fits += ['workflow/out/simulations/original_fit/' + data + '/m1/' + data_model + '.csv']

    # if data not in to_simulate:
    #     continue

    for simulation_model in model_map[data]:
        if 'batch_sidispersion' in 'simulation_model':
            simulation_fits += expand('workflow/out/simulations/fits/' + data + '/m1/sim_{i}_stan_' + simulation_model + '.csv',
                                i=range(config['n_sims']),
                            )
        else:
            simulation_fits += expand('workflow/out/simulations/fits/' + data + '/m{group_size}/sim_{i}_stan_' + simulation_model + '.csv',
                                i=range(config['n_sims']),
                                group_size=config['simulation_groupsizes'])


cutoffs = [10, 25, 40, 60, 80, 100]

rule all:
    input:
        # expand('workflow/out/fit/{data}/{label_status}_{test}.csv', 
        #         data=data_names,
        #         label_status=['labeled', 'unlabeled'],
        #         test=['lrt', 'disp', 'alpha']
        #     ),
        # single_fits,
        # half_ctrl_fits, 
        # simulation_fits, 
        # expand('workflow/out/half_ctrls/{data}/fits/sim_{i}_{label_status}_{test}.csv',
        #         data=data_names,
        #         i=range(config['n_rep']),
        #         label_status=['labeled', 'unlabeled'],
        #         test=['lrt', 'disp', 'alpha']
        #     ),
        # expand('workflow/out/simulations/fits/{data}/mpranalyze/sim_{i}_labeled_{test}.csv',
        #        data=data_names,
        #        i=range(config['n_sims']),
        #        test=['lrt', 'disp', 'alpha']
        #        )
        # mean_enhancer_fits,
        # expand('workflow/out/joslin_sobreira_21/fit/m{groupsize}_{data}.csv',
        #         groupsize=config['joslin_group_sizes'],
        #         data=['adipocyte', 'preadipocyte']),
        # expand('workflow/out/joslin_sobreira_21/fit/{data}/mpranalyze.rds',
        #         data=['adipocyte', 'preadipocyte'])
        # expand('workflow/out/barcode_experiment/fit/{data}/sim_{sim}/m{group_size}/{model}_barcode_{cutoff}.csv',
        #         data=['par1_throm'],
        #         sim=range(config['n_rep']),
        #         group_size=[1, 10, 25, 50],
        #         model=['batch_dispersion'],
        #         cutoff=cutoffs)
        expand('workflow/out/fit/{data}/bcalm.csv', 
                data=data_names,
            ),
        expand('workflow/out/half_ctrls/{data}/fits/bcalm_{i}.csv',
                data=data_names,
                i=range(config['n_rep']),
            ),
        expand('workflow/out/simulations/fits/{data}/bcalm/bcalm_{i}.csv',
               data=data_names,
               i=range(config['n_sims']),
               )

include: 'workflow/rules/simulations.smk'
include: 'workflow/rules/fit.smk'
include: 'workflow/rules/preprocess.smk'
include: 'workflow/rules/half_ctrls.smk'
include: 'workflow/rules/js21.smk'
include: 'workflow/rules/barcode_experiment.smk'
# include: 'workflow/rules/full_data.smk'