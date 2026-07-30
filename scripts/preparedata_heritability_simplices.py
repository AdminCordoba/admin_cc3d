import pandas as pd
import os

## Prepare heritability data for statistical tests

BASE_PATH = "/home/adminc/Documents/admin_cc3d/Output/topkat_heritability/resultados_topologicos_grupos"

all_dfs = []

for file in os.listdir(BASE_PATH):
    print(file)
    path = os.path.join(BASE_PATH, file)

    # Only process CSV files
    if not file.endswith('.csv'):
        continue

    df = pd.read_csv(path)
    all_dfs.append(df)

# --- Combine everything ---
df_all = pd.concat(all_dfs, ignore_index=True)
df_all.drop('tipo', axis=1, inplace=True)
df_all.rename(columns={'parametros': 'adh_comb',
                       'grupo_global': 'morphospace_type', 
                       'id': 'sim_id',
                       'generation': 'cohort',
                       'radio': 'radius',
                       'pvalor': 'pval'}, inplace=True)
df_all['adh_comb'] = df_all['adh_comb'].str.extract(r'(\d+_\d+_\d+)$')
df_all['sim_id'] = df_all['sim_id'].str.extract(r'(\d+)')
df_all.drop_duplicates(inplace = True)

df_all.to_csv(BASE_PATH + '/simplices.csv', index=False)
print(f"\nFinal dataframe shape: {df_all.shape}")
print(df_all.head(10))
