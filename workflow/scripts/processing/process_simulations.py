import numpy as np
import pandas as pd 

import json
import formulaic

import itertools
import argparse
import os

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--df', type=str, help='path to input data')
    parser.add_argument('--data', type=str, help='path to input json file')
    parser.add_argument('--out_df', type=str, help='path to output json file'),
    parser.add_argument('--out_data', type=str, help='path to output df file'),
    parser.add_argument('--out_dna', type=str, help='path to output dna file')
    args = parser.parse_args()

    with open(args.data, 'r') as f:
        data = dict(json.load(f))
    
    df = pd.read_csv(args.df, index_col=0)

    dna = df[['barcode', 'DNA_count', 'architecture',
            'is_ctrl', 'correction_factor', 
            'tfbm', 'dna_batch', 'tre_id', 'tfbm_id',
            'd_emb', 'S_d']].drop_duplicates()

    tre_and_batch = dna[['architecture', 'tre_id', 'dna_batch']].drop_duplicates()
    tre_and_batch['to_tre_and_batch'] = 1 + pd.factorize(pd._libs.lib.fast_zip([tre_and_batch.tre_id.values, tre_and_batch.dna_batch.values]))[0]
    tre_and_batch_dict = {
        (row['architecture'], row['tre_id'], row['dna_batch']): row['to_tre_and_batch'] for _, row in tre_and_batch.iterrows()
    }

    dna['to_tre_and_batch'] = dna.apply(lambda x: tre_and_batch_dict[(x.architecture, x.tre_id, x.dna_batch)], axis=1)
    df['to_tre_and_batch'] = df.apply(lambda x: tre_and_batch_dict[(x.architecture, x.tre_id, x.dna_batch)], axis=1)

    data['N_d'] = dna.shape[0]
    data['M'] = len(dna['dna_batch'].unique())
    data['D'] = dna['DNA_count'].values.tolist()
    data['S_d'] = dna['S_d'].values.tolist()
    data['to_tre_and_batch_dna'] = dna['to_tre_and_batch'].tolist()
    data['to_tre_and_batch_rna'] = df['to_tre_and_batch'].tolist()
    data['to_tre_dna'] = dna['tre_id'].values.tolist()

    os.makedirs(os.path.dirname(args.out_df), exist_ok=True)
    os.makedirs(os.path.dirname(args.out_data), exist_ok=True)

    with open(args.out_data, 'w') as f:
        json.dump(data, f)

    df.to_csv(args.out_df)
    dna.to_csv(args.out_dna)