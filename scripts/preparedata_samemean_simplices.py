import pandas as pd
import os

## Prepare same mean H0 and H1 data for statistical tests

BASE_PATH = "/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/resultados_topologicos_same_mean"

all_dfs = []

for file in os.listdir(BASE_PATH):
    print(file)
    path = os.path.join(BASE_PATH, file)

    df = pd.read_csv(path)
    all_dfs.append(df)

# --- Combine everything ---
df_all = pd.concat(all_dfs, ignore_index=True)
df_all.drop('tipo_radio', axis=1, inplace=True)
df_all.rename(columns={'param_combo': 'adh_comb',
                       'sim_type': 'morphospace_type', 
                       'PID': 'sim_id',
                       'radio': 'radius',
                       'pvalor': 'pval'}, inplace=True)
print(df_all.columns.to_list())
df_all.drop_duplicates(inplace = True)

df_all.to_csv(BASE_PATH + '/simplices.csv', index=False)
print(f"\nFinal dataframe shape: {df_all.shape}")
print(df_all.head(10))

