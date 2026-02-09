import argparse
import os 
import numpy as np
import pandas as pd

import json
import formulaic
import itertools

def one_indexed(df, colname):
    return df[colname].factorize()[0] + 1

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--data', type=str, help='path to input stan data file')
    parser.add_argument('--config', type=str, help='path to config file')
    parser.add_argument('--out_json', type=str, help='path to output json data file')
    parser.add_argument('--group_size', type=int, help='size of dispersion groupings')
    parser.add_argument('--out_data', type=str, help='path to output data csv file')
    parser.add_argument('--effect_to_motif', type=str, help='path linking effects and tfbm')
    parser.add_argument('--effects', type=str, help='path to csv file describing effect names')
    parser.add_argument('--correction_factors', type=str, help='path to csv file describing effect names')

    args = parser.parse_args()

    GROUP_SIZE = args.group_size
    with open(args.config, 'r') as f:
        config = json.load(f)

    df = pd.read_csv(args.data)
    df = df.sort_values(by='architecture')


    # factors = ['batch', 'correction_factor']
    factors_list = [['batch'], ['correction_factor'], ['batch', 'correction_factor']]

    for factors in factors_list:
        factor_instances = {f: list(df[f].unique()) for f in factors}
        factor_products = list(itertools.product(*factor_instances.values()))
        
        

        rna_sorted = df.groupby(factors + ['architecture'])['RNA_count'].mean().sort_values().reset_index()
        rna_sorted = rna_sorted.sort_values(by=factors + ['RNA_count'])
        rna_sorted = rna_sorted.set_index(factors)

        i = 0

        for f in df[factors].drop_duplicates().iterrows():
            mini_factors = tuple(f[1].values)

            rna_sorted.loc[mini_factors, 'dispersion_index'] = range(i, i + rna_sorted.loc[mini_factors].shape[0])                
            rna_sorted.loc[mini_factors, 'dispersion_index'] = (rna_sorted.loc[mini_factors, 'dispersion_index'] / GROUP_SIZE).astype(int) + 1
            i = int(GROUP_SIZE * rna_sorted['dispersion_index'].max())

        rna_sorted['dispersion_index'] = rna_sorted['dispersion_index'].astype(int)

        for factor_product in factor_products:
        #                 print(factor_product)

            factor_rna_sorted = rna_sorted.loc[factor_product]
            df.loc[(df[factors] == factor_product).all(axis=1), '_'.join(factors) + '_dispersion_index'] = df.loc[(df[factors] == factor_product).all(axis=1), 'architecture'].apply(lambda x: factor_rna_sorted.loc[factor_rna_sorted['architecture'] == x, 'dispersion_index'].values[0])    
        #     df.loc[(df[factors] == factor_product).all(axis=1), 'dispersion_index'] = df.apply(lambda x: rna_sorted.loc[factor_product, ''])
        # df['dispersion_index'] = df['dispersion_index'].astype(int)




    control_treatments = config['control_treatments']

    df.loc[~df['is_ctrl'], 'architecture_model_matrix'] = df.loc[~df['is_ctrl'], 'architecture']
    df.loc[~(df['treatment'].isin(control_treatments)), 'treatment_model_matrix'] = df.loc[~(df['treatment'].isin(control_treatments)), 'treatment']

    X = formulaic.Formula('~0 + architecture_model_matrix : treatment_model_matrix').get_model_matrix(
                                                                    df, 
                                                                    ensure_full_rank=False,
                                                                    na_action='ignore',
                                                                    output='sparse'
                    )

    X_csr = X.tocsr()
    Xw = X_csr.data
    Xv = X_csr.indices + 1
    Xu = X_csr.indptr + 1

    beta_effects = X.model_spec.column_names

    effect_to_motif_x_treatment = [x.split('architecture_model_matrix[T.')[1].split(']:treatment_model_matrix')[0].split(':')[0] + \
                ':' + \
                x.split('treatment_model_matrix[T.')[1].split(']')[0] for x in beta_effects]
    motif_x_treatments = np.unique(np.asarray(effect_to_motif_x_treatment))
    effect_to_motif_x_treatment = np.asarray([np.where(motif_x_treatments == x)[0][0] for x in effect_to_motif_x_treatment])
    effect_to_motif_x_treatment += 1

    df['tre_id'] = one_indexed(df, 'architecture')
    df['tfbm_id'] = one_indexed(df, 'tfbm')
    df['correction_id'] = one_indexed(df, 'correction_factor')
    df['batch_id'] = one_indexed(df, 'batch')

    tre_to_motif = df[['architecture', 'tfbm', 'tre_id', 'tfbm_id', 'correction_id', 'correction_factor']].drop_duplicates()
    tre_to_motif = tre_to_motif.sort_values(by='tre_id')

    S_d = df.groupby('dna_batch')['DNA_count'].quantile(.75)
    df['d_emb'] = df.apply(lambda x: x['DNA_count'] / S_d[x['dna_batch']], axis=1)
    df['S_d'] = df['dna_batch'].map(lambda x: S_d[x])

    S_r = df.groupby('batch')['RNA_count'].quantile(.75)
    df['S_r'] = df['batch'].apply(lambda x: S_r[x])


    Y = formulaic.Formula('~0 + correction_factor : treatment_model_matrix').get_model_matrix(
                                                                    df, 
                                                                    ensure_full_rank=False,
                                                                    na_action='ignore',
                                                                    output='sparse'
                    )

    Y_csr = Y.tocsr()
    Yw = Y_csr.data
    Yv = Y_csr.indices + 1
    Yu = Y_csr.indptr + 1

    correction_effects = Y.model_spec.column_names

    data = {
        'P': len(correction_effects),
        'E': len(df['architecture'].unique()),
        'B': len(df['batch'].unique()),
        'to_batch': df['batch_id'].tolist(),
        'N': df.shape[0],
        'N_ALPHA_MOTIF': len(tre_to_motif['tfbm'].unique()),
        'N_EFFECTS': len(beta_effects),
        'N_EFFECT_MOTIF': np.unique(effect_to_motif_x_treatment).shape[0],
    #     'N_DISPERSION_GROUPS': int(df['dispersion_index'].max()),
        'tre_to_motif': tre_to_motif['tfbm_id'].tolist(),
        'to_tre': df['tre_id'].tolist(),
        'effect_to_motif_x_treatment': effect_to_motif_x_treatment.tolist(),
        'tre_to_correction_factor': tre_to_motif['correction_id'].tolist(),
    #     'to_dispersion_index': df['dispersion_index'].tolist(),
        'R': df['RNA_count'].tolist(),
        'd': df['d_emb'].tolist(),
        'S_r': df['S_r'].tolist(),
        'n_w': len(Xw),
        'n_v': len(Xv),
        'n_u': len(Xu),
        'Xw': Xw.tolist(),
        'Xv': Xv.tolist(),
        'Xu': Xu.tolist(),
        'Xm': X.shape[0],
        'Xn': X.shape[1],
        'y_n_w': len(Yw),
        'y_n_v': len(Yv),
        'y_n_u': len(Yu),
        'Yw': Yw.tolist(),
        'Yv': Yv.tolist(),
        'Yu': Yu.tolist(),
        'Ym': Y.shape[0],
        'Yn': Y.shape[1]
    }

    for factors in factors_list:
        name = '_'.join(factors)
        data['N_DISPERSION_GROUPS_' + name] = int(df[name + '_dispersion_index'].max())
        data['to_dispersion_index_' + name] = df[name + '_dispersion_index'].astype(int).tolist()
        
    data['to_dispersion_index'] = df['batch_dispersion_index'].astype(int).tolist()
    data['N_DISPERSION_GROUPS'] = int(df['batch_dispersion_index'].max())
    
    os.makedirs(os.path.dirname(args.out_json), exist_ok=True)
    with open(args.out_json, 'w') as f:
        json.dump(data, f)

    np.savetxt(args.effects, np.asarray(beta_effects), fmt='%s')
    np.savetxt(args.correction_factors, np.asarray(correction_effects), fmt='%s')

    df.to_csv(args.out_data)
    tre_to_motif.to_csv(args.effect_to_motif)
