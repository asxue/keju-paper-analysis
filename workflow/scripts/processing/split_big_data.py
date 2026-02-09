import numpy as np
import pandas as pd 

import os
import json

import argparse

parser = argparse.ArgumentParser()
parser.add_argument('--data', type=str, help='path to input stan data file')
parser.add_argument('--config', type=str, help='path to config file')
parser.add_argument('--root', type=str, help='path to output root folder')
parser.add_argument('--json_root', type=str, help='path to output json root folder')
args = parser.parse_args()

df = pd.read_csv(args.data)

with open(args.config, 'r') as f:
    config = json.load(f)

controls = config['control_treatments']
treatments = config['alts']

for treatment in treatments:
    selected = df.loc[df['treatment'].isin(controls + [treatment])]
    
    new_config = {
        'control_treatments': controls,
        'alts': [treatment],
        'paired': False
    }
    name = '_'.join([x.lower() for x in controls] + [treatment.lower()] + ['split'])

    selected.to_csv(os.path.join(args.root, f'{name}.csv'))
    with open(os.path.join(args.json_root, f'{name}.json'), 'w') as f:
        json.dump(new_config, f)

    
#     selected.to_csv('')