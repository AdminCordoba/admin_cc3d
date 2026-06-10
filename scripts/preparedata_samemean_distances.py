import pandas as pd
import os
import re
import numpy as np
import warnings
warnings.simplefilter(action='ignore', category=pd.errors.PerformanceWarning)
import pydoc


## Prepare same_mean distance data for statistical tests

BASE_PATH = "/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/rips"

all_dfs = []

for subfolder in os.listdir(BASE_PATH):
    subfolder_path = os.path.join(BASE_PATH, subfolder)

    # Only process directories that match the expected pattern
    if not os.path.isdir(subfolder_path):
        continue

    # Extract the adh_comb label, e.g. "1_1_100" from "same_mean_1_1_100"
    match = re.search(r'same_mean_(.+)', subfolder)
    if not match:
        continue
    adh_comb = match.group(1)

    wasserstein_path = os.path.join(subfolder_path, "distancias_wasserstein")
    path_h0 = os.path.join(wasserstein_path, "wasserstein_dim0.csv")
    path_h1 = os.path.join(wasserstein_path, "wasserstein_dim1.csv")

    if not (os.path.exists(path_h0) and os.path.exists(path_h1)):
        print(f"Warning: missing files in {subfolder}, skipping.")
        continue

    # --- Read and melt H0 ---
    df_h0 = pd.read_csv(path_h0, index_col=0)
    # print(all(df_h0.index == df_h0.columns))
    # print(df_h0.shape)
    # print(df_h0.isna().any().any())

    # Create a boolean mask of the lower triangle (including or excluding the diagonal)
    # Use np.tril() for lower triangle, or np.triu() for upper triangle
    mask = np.tril(np.ones(df_h0.shape), k=-1).astype(bool) # k=-1 excludes the diagonal

    # 2. Apply the mask and drop NaN values
    df_h0 = df_h0.where(mask)
    df_h0.reset_index(drop=False, inplace=True)
    df_h0.rename(columns={'index': 'sim1'}, inplace=True)
    
    df_h0 = df_h0.melt(id_vars=['sim1'], var_name='sim2', value_name='h0_distance')
    df_h0.dropna(inplace=True)

    # --- Read and melt H1 ---
    df_h1 = pd.read_csv(path_h1, index_col=0)
    mask = np.tril(np.ones(df_h1.shape), k=-1).astype(bool)
    df_h1 = df_h1.where(mask)
    df_h1.reset_index(drop=False, inplace=True)
    df_h1.rename(columns={'index': 'sim1'}, inplace=True)
    df_h1 = df_h1.melt(id_vars=['sim1'], var_name='sim2', value_name='h1_distance')
    df_h1.dropna(inplace=True)
 
    # --- Merge H0 and H1 on sim1 + sim2 ---
    df_merged = pd.merge(df_h0, df_h1, on=['sim1', 'sim2'])
    df_merged.insert(0, 'adh_comb', adh_comb)

    all_dfs.append(df_merged)
    print(f"Loaded: {subfolder}  →  adh_comb='{adh_comb}'  ({len(df_merged)} rows)")

# --- Combine everything ---
df_all = pd.concat(all_dfs, ignore_index=True)
df_all['sim1'] = df_all['sim1'].str.replace('_30500_centroides.csv', '', regex=False)
df_all['sim2'] = df_all['sim2'].str.replace('_30500_centroides.csv', '', regex=False)

# Add column homo-homo, homo-hetero, hetero-hetero
def get_type(val):
    parts = val.split('_')
    return 'float' if all('.' in p for p in parts) else 'int'

def get_comparison(row):
    t1 = get_type(row['sim1'])
    t2 = get_type(row['sim2'])
    if t1 == 'float' and t2 == 'float':
        return 'hetero-hetero'
    elif t1 == 'int' and t2 == 'int':
        return 'homo-homo'
    else:
        return 'homo-hetero'

df_all['comparison'] = df_all.apply(get_comparison, axis=1)

print((df_all['adh_comb'] == '50_25_1').sum())
print(len(df_all.iloc[(df_all['adh_comb'] == '50_25_1'),]))
print(df_all.loc[df_all['adh_comb'] == '50_25_1', 'sim1'].nunique())
print(df_all.loc[df_all['adh_comb'] == '50_25_1', 'sim2'].nunique())
print(df_all.loc[(df_all['adh_comb'] == '50_25_1') & (df_all['comparison'] == 'hetero-hetero'), 'sim1'].nunique())
print(df_all.loc[(df_all['adh_comb'] == '50_25_1') & (df_all['comparison'] == 'hetero-hetero'), 'sim2'].nunique())
print(df_all.loc[(df_all['adh_comb'] == '50_25_1') & (df_all['comparison'] == 'homo-homo'), 'sim1'].nunique())
print(df_all.loc[(df_all['adh_comb'] == '50_25_1') & (df_all['comparison'] == 'homo-homo'), 'sim2'].nunique())
print(df_all.loc[(df_all['adh_comb'] == '50_25_1') & (df_all['comparison'] == 'homo-hetero'), 'sim1'].nunique())
print(df_all.loc[(df_all['adh_comb'] == '50_25_1') & (df_all['comparison'] == 'homo-hetero'), 'sim2'].nunique())


'''
print(df_all.columns)
sim1sim2 = df_all.loc[(df_all['adh_comb'] == '50_50_50') & (df_all['comparison'] == 'homo-hetero'), ['sim1', 'sim2', 'h0_distance']].drop_duplicates()
# Converts the dataframe to a full text layout and opens an interactive terminal viewer
pydoc.pager(sim1sim2.to_string())

df_all.to_csv(BASE_PATH + '/matrix_distances.csv', index=False)
'''

