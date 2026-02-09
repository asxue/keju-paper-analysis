import numpy as np
import pandas as pd

import os, glob, argparse

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--df', type=str)
    parser.add_argument('--out_root', type=str)
    args = parser.parse_args()

    df = pd.read_csv(args.df)
    for cutoff in [10, 25, 40, 60, 80, 100]:
        subsampled = df.loc[df['barcode_n'] <= cutoff]

        os.makedirs(args.out_root, exist_ok=True)
        subsampled.to_csv(os.path.join(args.out_root, f'barcode_{cutoff}.csv'))