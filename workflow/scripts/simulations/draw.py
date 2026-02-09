import numpy as np
import pandas as pd 

import json
import formulaic

import itertools
import os

from scipy.stats import nbinom

import argparse

def nb_reparameterize(mu, phi):
    s2 = mu + mu ** 2 / phi
    p = mu / s2
    n = mu ** 2 / (s2 - mu)
    
    return n, p

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--df', type=str, help='path to input data')
    parser.add_argument('--data', type=str, help='path to input json file')
    parser.add_argument('--draws', type=str, help='path to output fit draws file')
    parser.add_argument('--dna', type=str, help='path to output processed dna file')
    parser.add_argument('--root', type=str, help='path to output root folder')
    parser.add_argument('--n_sims', type=int, help='sim id')

    args = parser.parse_args()


    with open(args.data, 'r') as f:
        data = dict(json.load(f))
        
    df = pd.read_csv(args.df, index_col=0)

    # this is for mrg_3573
    df.loc[~df['treatment_model_matrix'].isna(), 'treatment_model_matrix'] = df.loc[~df['treatment_model_matrix'].isna(), 'treatment_model_matrix'].astype(str)

    dna = pd.read_csv(args.dna, index_col=0)

    draws_original = pd.read_csv(args.draws, index_col=0)

    draws = np.concatenate([draws_original.iloc[:, ::4].values,
                    draws_original.iloc[:, 1::4].values,
                    draws_original.iloc[:, 2::4].values,
                    draws_original.iloc[:, 3::4].values,
                    ])
    draws = pd.DataFrame(draws, columns = draws_original.columns[::4])
    draws.columns = draws.columns.map(lambda x: x.split('1.')[1])

    X = formulaic.Formula('~0 + architecture_model_matrix : treatment_model_matrix').get_model_matrix(
                                                                    df, 
                                                                    ensure_full_rank=False,
                                                                    na_action='ignore',
                                                                    output='sparse'
                    )
    X = X.tocsr()

    Y = formulaic.Formula('~0 + correction_factor : treatment_model_matrix').get_model_matrix(
                                                                    df, 
                                                                    ensure_full_rank=False,
                                                                    na_action='ignore',
                                                                    output='sparse'
                    )

    Y = Y.tocsr()

    # check to see if batch dna assignment is valid. throw assertion error if not
    for batch in df['batch'].unique():
        dna_batch = df[['dna_batch', 'batch']].drop_duplicates().loc[df['batch'] == batch, 'dna_batch'].values[0]

        mini_dna = dna.loc[dna['dna_batch'] == dna_batch, ]
        mini_df = df.loc[df['batch'] == batch ,]
        assert((mini_df['DNA_count'].values == mini_df['DNA_count'].values).mean())

    n_sim = args.n_sims
    # print(n_sim)
    np.random.seed(1)
    indices = np.random.choice(range(4000), n_sim, replace=False)
    # print(indices)

    for i, index in enumerate(indices):
    #     index = np.random.choice(range(4000)) 
        np.random.seed(i)   
        draw = draws.loc[index]    
        
        intercept = draw.loc[draw.index.str.startswith('intercept[')].values
        disp_d = draw.loc[draw.index.str.startswith('disp_d[')].values
        disp_r = draw.loc[draw.index.str.startswith('disp_r[')].values

        alpha = draw.loc[draw.index.str.startswith('alpha[')].values
        beta = draw.loc[draw.index.str.startswith('beta[')].values
        correction_factor = draw.loc[draw.index.str.startswith('correction_factor[')].values

        to_tre_and_batch_dna = np.asarray(data['to_tre_and_batch_dna']) - 1
        to_tre_dna = np.asarray(data['to_tre_dna']) - 1
        to_tre_and_batch_rna = np.asarray(data['to_tre_and_batch_rna']) - 1
        to_tre = np.asarray(data['to_tre']) - 1

        dna_mean = np.exp(np.log(data['S_d']) + \
                        intercept[to_tre_and_batch_dna])

        dna_disp = disp_d[to_tre_dna]

        rna_mean = np.exp(np.log(data['S_r']) + 
                        intercept[to_tre_and_batch_rna] +
                        alpha[to_tre] +
                        X.dot(beta) + 
                        Y.dot(correction_factor)
                        )
        rna_disp = disp_r[to_tre]
        
        dna_params = nb_reparameterize(dna_mean, dna_disp)
        rna_params = nb_reparameterize(rna_mean, rna_disp)
        
        sim = df.copy(deep=True)
        sim_dna = dna.copy(deep=True)
        
        sim_dna['DNA_count'] = nbinom.rvs(n=dna_params[0], p=dna_params[1], random_state=i)
        sim['RNA_count'] = nbinom.rvs(n=rna_params[0], p=rna_params[1], random_state=i)
        
        for batch in sim['batch'].unique():
            dna_batch = sim[['dna_batch', 'batch']].drop_duplicates().loc[sim['batch'] == batch, 'dna_batch'].values[0]

            mini_dna = sim_dna.loc[sim_dna['dna_batch'] == dna_batch, ]
            sim.loc[sim['batch'] == batch, 'DNA_count'] = pd.merge(left=sim.loc[sim['batch'] == batch, ], 
                            right=mini_dna[['barcode', 'architecture', 'DNA_count']], 
                            on=['barcode'],
                            suffixes=('', '_simdna'),
                        how='left')['DNA_count_simdna'].values

        sim['DNA_count'] += 1

        sim = sim.loc[sim['barcode_n'] <= 25]
        os.makedirs(args.root, exist_ok=True)
        sim.to_csv(os.path.join(args.root, f'sim_{i}.csv'))
