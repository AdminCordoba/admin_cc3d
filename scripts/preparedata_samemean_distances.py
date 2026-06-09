import pandas as pd
import os
import re

## Prepare same_mean distance data for statistical tests

BASE_PATH = "/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/rips"

all_dfs = []

for subfolder in os.listdir(BASE_PATH):
    print(subfolder)
    subfolder_path = os.path.join(BASE_PATH, subfolder)
    print(subfolder_path)

    # Only process directories that match the expected pattern
    if not os.path.isdir(subfolder_path):
        continue

    # Extract the adh_comb label, e.g. "1_1_100" from "same_mean_1_1_100"
    match = re.search(r'same_mean_(.+)', subfolder)
    if not match:
        continue
    adh_comb = match.group(1)
    print(adh_comb)

    wasserstein_path = os.path.join(subfolder_path, "distancias_wasserstein")
    path_h0 = os.path.join(wasserstein_path, "wasserstein_dim0.csv")
    path_h1 = os.path.join(wasserstein_path, "wasserstein_dim1.csv")

    if not (os.path.exists(path_h0) and os.path.exists(path_h1)):
        print(f"Warning: missing files in {subfolder}, skipping.")
        continue

    # --- Read and melt H0 ---
    df_h0 = pd.read_csv(path_h0)
    df_h0.rename(columns={df_h0.columns[0]: 'sim1'}, inplace=True)
    df_h0 = df_h0.melt(id_vars=['sim1'], var_name='sim2', value_name='h0_distance')
 
    # --- Read and melt H1 ---
    df_h1 = pd.read_csv(path_h1)
    df_h1.rename(columns={df_h1.columns[0]: 'sim1'}, inplace=True)
    df_h1 = df_h1.melt(id_vars=['sim1'], var_name='sim2', value_name='h1_distance')
 
    # --- Merge H0 and H1 on sim1 + sim2 ---
    df_merged = pd.merge(df_h0, df_h1, on=['sim1', 'sim2'])
    df_merged.insert(0, 'adh_comb', adh_comb)

    all_dfs.append(df_merged)
    print(f"Loaded: {subfolder}  →  adh_comb='{adh_comb}'  ({len(df_merged)} rows)")

# --- Combine everything ---
df_all = pd.concat(all_dfs, ignore_index=True)
df_all['sim1'] = df_all['sim1'].str.replace('_30500_centroides.csv', '', regex=False)
df_all['sim2'] = df_all['sim2'].str.replace('_30500_centroides.csv', '', regex=False)

df_all.drop_duplicates(inplace = True)
df_all.to_csv(BASE_PATH + '/matrix_distances.csv', index=False)

print(f"\nFinal dataframe shape: {df_all.shape}")
print(df_all.head(10))
