import pandas as pd
import os
import re
import numpy as np
import warnings
warnings.simplefilter(action='ignore', category=pd.errors.PerformanceWarning)


## Prepare same_mean distance data for statistical tests

BASE_PATH_ORIG = "/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/rips"
BASE_PATH_NEW  = "/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/rips_grupos/distancias_grupos"

def get_type(val):
    parts = val.split('_')
    return 'float' if all('.' in p for p in parts) else 'int'

def load_and_melt(path, value_name):
    df = pd.read_csv(path, index_col=0)
    mask = np.tril(np.ones(df.shape), k=-1).astype(bool)
    df = df.where(mask)
    df.index.name = 'row_sim'
    df = df.reset_index().melt(id_vars='row_sim', var_name='col_sim', value_name=value_name)
    df.dropna(inplace=True)
    for col in ['row_sim', 'col_sim']:
        df[col] = df[col].str.replace(r'_30500_centroides(?:_[AB])?\.csv$', '', regex=True)
    return df

def process_pair(path_h0, path_h1, adh_comb, celltype):
    if not (os.path.exists(path_h0) and os.path.exists(path_h1)):
        print(f"Warning: missing files for adh_comb='{adh_comb}', celltype='{celltype}', skipping.")
        return None

    df_h0 = load_and_melt(path_h0, 'h0_distance')
    df_h1 = load_and_melt(path_h1, 'h1_distance')
    df = pd.merge(df_h0, df_h1, on=['row_sim', 'col_sim'])

    needs_swap = df['row_sim'].map(get_type).eq('float') & df['col_sim'].map(get_type).eq('int')
    df['sim1'] = np.where(needs_swap, df['col_sim'], df['row_sim'])
    df['sim2'] = np.where(needs_swap, df['row_sim'], df['col_sim'])
    df.drop(columns=['row_sim', 'col_sim'], inplace=True)

    df['comparison'] = df.apply(
        lambda r: 'homo-homo'     if get_type(r['sim1']) == get_type(r['sim2']) == 'int'
             else 'hetero-hetero' if get_type(r['sim1']) == get_type(r['sim2']) == 'float'
             else 'homo-hetero',
        axis=1
    )

    df.insert(0, 'celltype', celltype)
    df.insert(0, 'adh_comb', adh_comb)

    df = df.melt(
        id_vars=['adh_comb', 'celltype', 'sim1', 'sim2', 'comparison'],
        value_vars=['h0_distance', 'h1_distance'],
        var_name='dimension',
        value_name='distance')
    df['dimension'] = df['dimension'].str.replace('_distance', '', regex=False)
    
    return df

all_dfs = []

# --- Original data (celltype = X) ---
for subfolder in os.listdir(BASE_PATH_ORIG):
    subfolder_path = os.path.join(BASE_PATH_ORIG, subfolder)
    if not os.path.isdir(subfolder_path):
        continue
    match = re.search(r'same_mean_(.+)', subfolder)
    if not match:
        continue
    adh_comb = match.group(1)

    wass_path = os.path.join(subfolder_path, "distancias_wasserstein")
    df = process_pair(
        os.path.join(wass_path, "wasserstein_dim0.csv"),
        os.path.join(wass_path, "wasserstein_dim1.csv"),
        adh_comb, celltype='X'
    )
    if df is not None:
        all_dfs.append(df)
        print(f"Loaded: {subfolder}  →  adh_comb='{adh_comb}'  celltype='X'  ({len(df)} rows)")

# --- New data (celltype = A or B) ---
for subfolder in os.listdir(BASE_PATH_NEW):
    subfolder_path = os.path.join(BASE_PATH_NEW, subfolder)
    if not os.path.isdir(subfolder_path):
        continue
    match = re.search(r'same_mean_(.+)', subfolder)
    if not match:
        continue
    adh_comb = match.group(1)

    for ct in ['A', 'B']:
        df = process_pair(
            os.path.join(subfolder_path, f"wasserstein_dim0_{ct}.csv"),
            os.path.join(subfolder_path, f"wasserstein_dim1_{ct}.csv"),
            adh_comb, celltype=ct
        )
        if df is not None:
            all_dfs.append(df)
            print(f"Loaded: {subfolder}  →  adh_comb='{adh_comb}'  celltype='{ct}'  ({len(df)} rows)")

df_all = pd.concat(all_dfs, ignore_index=True)
print(df_all.head())
df_all.to_csv('/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/matrix_distances.csv', index=False)
