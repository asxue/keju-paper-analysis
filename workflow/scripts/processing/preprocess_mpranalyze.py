import numpy as np
import pandas as pd 

import os 
import json
import argparse

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--data', type=str, help='path to input stan data file')
    parser.add_argument('--dna', type=str, help='path to output dna file')
    parser.add_argument('--rna', type=str, help='path to output rna file')
    parser.add_argument('--dna_ano', type=str, help='path to output dna annotation file')
    parser.add_argument('--rna_ano', type=str, help='path to output rna annotation file')
    parser.add_argument('--controls', type=str, help='path to controls')
    parser.add_argument('--config', type=str, help='path to config file')
    # parser.add_argument('--dna_treatment', action='store_true', help='include treatment into the dna processing')
    args = parser.parse_args()

    df = pd.read_csv(args.data)

    with open(args.config, 'r') as f:
        config = json.load(f)

    same_dna = len(df['dna_batch'].unique()) == 1
    
    if same_dna:
        dna = df[['DNA_count', 'architecture', 'barcode_n']].drop_duplicates()
        dna = dna.pivot(columns=['barcode_n'], index='architecture', values='DNA_count')
        dna[dna.isna()] = 0

        dna_col_ano = pd.DataFrame(columns=['barcode'])
        dna_col_ano['barcode'] = dna.columns
    else:
        dna = df[['DNA_count', 'architecture', 'barcode_n','treatment']].drop_duplicates()
        dna = dna.pivot(columns=['barcode_n', 'treatment'], index='architecture', values='DNA_count')
        dna.columns = ['.'.join([str(y) for y in x]) for x in dna.columns]
        dna[dna.isna()] = 0

        dna_col_ano = pd.DataFrame(columns=['barcode'])
        dna_col_ano['barcode'] = dna.columns.map(lambda x: x.split('.')[0])
        dna_col_ano['condition'] = dna.columns.map(lambda x: x.split('.')[1])
        dna_col_ano['condition_n'] = dna_col_ano['condition'].map(lambda x: 1 + (config['control_treatments'] + config['alts']).index(x))

    rna = df[['RNA_count', 'architecture', 'barcode_n', 'treatment', 'batch', 'is_ctrl']]
    rna = rna.pivot(columns=['batch', 'barcode_n', 'treatment'], index=['architecture', 'is_ctrl'], values='RNA_count')
    rna.columns = ['.'.join([str(y) for y in x]) for x in rna.columns]
    rna[rna.isna()] = 0
    rna = rna.reset_index()

    controls = rna['is_ctrl'].values
    rna = rna.set_index('architecture')
    rna = rna.drop('is_ctrl', axis=1)

    # dna_col_ano = pd.DataFrame(columns=['batch', 'barcode'])
    # dna_col_ano['batch'] = dna.columns.map(lambda x: x.split('.')[0])
    # dna_col_ano['barcode'] = dna.columns.map(lambda x: x.split('.')[1])
    # if args.dna_treatment:
    #     dna_col_ano['condition'] = dna.columns.map(lambda x: x.split('.')[2])
    #     dna_col_ano['condition_n'] = dna_col_ano['condition'].map(lambda x: 1 + (config['control_treatments'] + config['alts']).index(x))   

    rna_col_ano = pd.DataFrame(columns=['batch', 'barcode', 'condition', 'condition_n'])
    rna_col_ano['batch'] = rna.columns.map(lambda x: x.split('.')[0])
    rna_col_ano['barcode'] = rna.columns.map(lambda x: x.split('.')[1])
    rna_col_ano['condition'] = rna.columns.map(lambda x: x.split('.')[2])
    rna_col_ano['condition_n'] = rna_col_ano['condition'].map(lambda x: 1 + (config['control_treatments'] + config['alts']).index(x))

    os.makedirs(os.path.dirname(args.dna), exist_ok=True)
    dna.to_csv(args.dna)
    rna.to_csv(args.rna)
    dna_col_ano.to_csv(args.dna_ano, index=False)
    rna_col_ano.to_csv(args.rna_ano, index=False)
    pd.DataFrame(controls, columns=['x']).to_csv(args.controls)
