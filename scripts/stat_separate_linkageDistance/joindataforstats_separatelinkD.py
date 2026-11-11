import pandas as pd
import numpy as np
import os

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

## Linkage methods to analyse (each one gets the same pipeline and its own output folder)
LINKAGES = sorted(separate_linkD['linkage'].unique())   # ['average', 'complete', 'single', 'ward']

# Split dataframe by combinations of data (X-dim0, X-dim1, A-dim0, A-dim1, B-dim0, B-dim1) for one linkage
def split_by_combination(df, linkage):
    """Return {'X-dim0': ..., 'X-dim1': ..., ..., 'B-dim1': ...} filtered by `linkage`."""
    dfs = {}
    for celltype in ['X', 'A', 'B']:
        for dim in ['dim0', 'dim1']:
            dfs[f'{celltype}-{dim}'] = df.query(
                "celltype == @celltype and dim == @dim and linkage == @linkage")
    return dfs

base_path = '/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/'   # one subfolder per linkage


# Complete dataframes. Currently there is only 1 observation per distance, since linkage distances were different among all dendrograms.
def completedf (df, save_path):
    sorted_distances = sorted(df['linkage_distance'].unique())
    morphospaces = sorted(df['morphospace_id'].unique())
    empty = pd.DataFrame(columns=morphospaces, index=sorted_distances)
    for s in sorted_distances:
        m = df.loc[df['linkage_distance'] == s, ['morphospace_id', 'clusters']]
        if len(m) != 1:
            raise ValueError(f'{save_path}: {len(m)} rows share linkage_distance = {s}; completedf assumes 1 per distance')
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


## Run for every linkage method
for linkage in LINKAGES:
    print(f'\n===== Linkage: {linkage} =====')
    out_dir = os.path.join(base_path, linkage) + '/'
    os.makedirs(out_dir, exist_ok=True)

    dfs = split_by_combination(separate_linkD, linkage)
    for name, df in dfs.items():
        df.to_csv(out_dir + f'{name}.csv', index=False)

    are_there_distance_dups = [df['linkage_distance'].duplicated().any() for df in dfs.values()]
    print(are_there_distance_dups)

    for name, df in dfs.items():
        completedf(df, out_dir + f'{name}_complete.csv')
