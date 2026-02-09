import numpy as np
import pandas as pd
import os

import argparse

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--data', type=str, help='path to input data file')
    parser.add_argument('--name', type=str, help='name of data')
    parser.add_argument('--output_root', type=str, help='path to output directory for simulations')
    parser.add_argument('--n_sims', type=int, help='number of total simulations')
    args = parser.parse_args()

    df = pd.read_csv(args.data)
    control_architectures = df.loc[df['is_ctrl'], 'architecture'].unique()
    n_half = int(len(control_architectures) / 2)

    for i in range(args.n_sims):
        np.random.seed(i)
        np.random.shuffle(control_architectures)
        
        
        resampled_controls = control_architectures[:n_half]
        sim = df.copy()
        sim.loc[sim['architecture'].isin(resampled_controls), 'is_ctrl'] = False

        sim.to_csv(os.path.join(args.output_root, args.name, f'sim_{i}.csv'))
