import numpy as np
import pandas as pd 

import json
import os, argparse

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--df', type=str)
    parser.add_argument('--config', type=str)
    parser.add_argument('--out_df', type=str)
    parser.add_argument('--out_map', type=str)
    args = parser.parse_args()

    df = pd.read_csv(args.df)
    df['Barcode'] = df['barcode']

    with open(args.config, 'r') as f:
        config = json.load(f)

    ss = df[['DNA_count', 'RNA_count', 'architecture', 'treatment', 'Barcode', 'batch']]
    ss['treatment_pretty'] = ss['treatment'].map(lambda x: 'REF' if x in config['control_treatments'] else 'ALT' if x in config['alts'] else None)
    ss['name'] = ss['architecture'] + ', ' + ss['treatment_pretty'] 

    pivoted = ss.pivot_table(values=['DNA_count', 'RNA_count'], 
                index=['name', 'Barcode'], 
                columns=['batch'])
    pivoted.columns = [x[0].lower() + '_' + str(df['batch'].unique().tolist().index(x[1]) + 1) for x in pivoted.columns]
    os.makedirs(os.path.dirname(args.out_df), exist_ok=True)
    pivoted.to_csv(args.out_df)

    map_ = ss[['architecture', 'name', 'treatment_pretty']].drop_duplicates().pivot(index='architecture',
                                                                            columns='treatment_pretty',
                                                                            values='name')
    map_.index = map_.index.rename('ID')
    os.makedirs(os.path.dirname(args.out_map), exist_ok=True)
    map_.to_csv(args.out_map)