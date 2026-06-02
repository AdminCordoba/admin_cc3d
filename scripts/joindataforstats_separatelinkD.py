import pandas as pd
import numpy as np

## Clean separate_linkD dataframes for statistical tests
separate_linkD_global = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/separate_linkD_global.csv')
separate_linkD_global.columns = ['morphospace_id', 'case', 'dim', 'linkage', 'clusters', 'linkage_distance']
separate_linkD_global['celltype'] = 'X'
# print(separate_linkD_global.head())
# print(separate_linkD_global.shape)

separate_linkD_celltypes = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/separate_linkD_celltypes.csv')
separate_linkD_celltypes.columns = ['morphospace_id', 'case', 'dimension', 'linkage', 'clusters', 'linkage_distance']
# print(separate_linkD_celltypes.shape)
# print(separate_linkD_celltypes['dimension'].unique())

# Split the dim column in separate_linkD_celltypes
separate_linkD_celltypes[['dim', 'celltype']] = separate_linkD_celltypes['dimension'].str.split('_', expand=True)
separate_linkD_celltypes.drop(columns=['dimension'], inplace=True)
# print(separate_linkD_celltypes.head())

# Produce joint dataframe
separate_linkD = pd.concat([separate_linkD_global, separate_linkD_celltypes], ignore_index=True)
print(separate_linkD.head())
print(separate_linkD.shape)
separate_linkD.to_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/separate_linkD.csv', index=False)

# print(separate_linkD['celltype'].unique())
# print(separate_linkD['dim'].unique())
# print(separate_linkD['linkage'].unique())
print(separate_linkD['linkage_distance'].dtype)
print(separate_linkD['linkage_distance'].nunique())
print(separate_linkD['linkage_distance'].min())
print(separate_linkD['linkage_distance'].max())
print(separate_linkD.isna().any().any())

# Split dataframe by combinations of data (X-dim0, X-dim1, A-dim0, A-dim1, B-dim0, B-dim1)
sep_linkD_X_dim0 = separate_linkD.query("celltype == 'X' and dim == 'dim0' and linkage == 'average'")
sep_linkD_X_dim1 = separate_linkD.query("celltype == 'X' and dim == 'dim1' and linkage == 'average'")
sep_linkD_A_dim0 = separate_linkD.query("celltype == 'A' and dim == 'dim0' and linkage == 'average'")
sep_linkD_A_dim1 = separate_linkD.query("celltype == 'A' and dim == 'dim1' and linkage == 'average'")
sep_linkD_B_dim0 = separate_linkD.query("celltype == 'B' and dim == 'dim0' and linkage == 'average'")
sep_linkD_B_dim1 = separate_linkD.query("celltype == 'B' and dim == 'dim1' and linkage == 'average'")
dfs = {
    'X-dim0': sep_linkD_X_dim0,
    'X-dim1': sep_linkD_X_dim1,
    'A-dim0': sep_linkD_A_dim0,
    'A-dim1': sep_linkD_A_dim1,
    'B-dim0': sep_linkD_B_dim0,
    'B-dim1': sep_linkD_B_dim1,
}

base_path = '/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/'
for name, df in dfs.items():
    df.to_csv(base_path + f'{name}.csv', index=False)


# Complete dataframes. Currently there is only 1 observation per distance, since linkage distances were different among all dendrograms.
are_there_distance_dups = [df['linkage_distance'].duplicated().any() for df in dfs.values()]
print(are_there_distance_dups)

def completedf (df, save_path):
    sorted_distances = sorted(df['linkage_distance'].unique())
    morphospaces = sorted(df['morphospace_id'].unique())
    empty = pd.DataFrame(columns=morphospaces, index=sorted_distances)
    for s in sorted_distances:
        m = df.loc[df['linkage_distance'] == s, ['morphospace_id', 'clusters']]
        m = m.values.flatten().tolist()

        empty.loc[s, m[0]] = m[1]
    empty.iloc[0] = empty.iloc[0].fillna(1331)
    empty = empty.ffill()

    empty.index.name = 'linkage_distance'
    empty.reset_index(inplace=True)
    df_complete = empty.melt(id_vars=['linkage_distance'], var_name='morphospace_id', value_name='clusters')
    df_complete['case'] = df_complete['morphospace_id'].str.extract('([a-z]+)')
    df_complete.to_csv(save_path, index=False)
    print(df_complete)

for name, df in dfs.items():
    completedf(df, base_path + f'{name}_complete.csv')