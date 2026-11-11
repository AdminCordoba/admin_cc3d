import pandas as pd
import numpy as np
import os

# Normalize distances
# for each dendrogram (morphospace) find first distance where clusters become 1, that distance make it 1, las otras dividirlas entre la distancia más grande
base_path = '/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/'   # one subfolder per linkage
LINKAGES = ['average', 'complete', 'single', 'ward']
NAMES = ['X-dim0', 'X-dim1', 'A-dim0', 'A-dim1', 'B-dim0', 'B-dim1']

def normalize_distance (df):
    df['normalized_distance'] = np.nan
    morphospaces = df['morphospace_id'].unique()
    storing_list = []
    for m in morphospaces:
        subset = df[df['morphospace_id'] == m]
        maxD = (subset.loc[subset['clusters'] == 1, 'linkage_distance']).min()
        subset['normalized_distance'] = subset['linkage_distance']/maxD
        storing_list.append(subset)
    normalized_df = pd.concat(storing_list, ignore_index=True)
    print(((normalized_df['normalized_distance'] > 1) & (normalized_df['clusters'] > 1)).any())
    #normalized_df = normalized_df[normalized_df['normalized_distance'] <= 1]
    return normalized_df


def completedf (df, save_path):
    print((df['normalized_distance'].value_counts()).unique())
    sorted_distances = sorted(df['normalized_distance'].unique())
    morphospaces = sorted(df['morphospace_id'].unique())
    empty = pd.DataFrame(columns=morphospaces, index=sorted_distances)
    for s in sorted_distances:
        m = df.loc[df['normalized_distance'] == s, ['morphospace_id', 'clusters']]
        # Several morphospaces can share a distance (all of them reach 1 cluster at normalized_distance = 1.0),
        # so assign every morphospace present at this distance, not just the first one.
        for morphospace, clusters in m.itertuples(index=False):
            empty.loc[s, morphospace] = clusters
    empty.iloc[0] = empty.iloc[0].fillna(1331)
    empty = empty.ffill()

    empty.index.name = 'normalized_distance'
    empty.reset_index(inplace=True)
    df_complete = empty.melt(id_vars=['normalized_distance'], var_name='morphospace_id', value_name='clusters')
    df_complete['case'] = df_complete['morphospace_id'].str.extract('([a-z]+)')
    df_complete.to_csv(save_path, index=False)
    print(df_complete)

## Run for every linkage method
for linkage in LINKAGES:
    print(f'\n===== Linkage: {linkage} =====')
    out_dir = os.path.join(base_path, linkage) + '/'
    dfs = {name: pd.read_csv(out_dir + f'{name}.csv') for name in NAMES}

    are_there_distance_dups = [df['linkage_distance'].duplicated().any() for df in dfs.values()]
    print(are_there_distance_dups)

    for name, df in dfs.items():
        norm_df = normalize_distance(df)
        completedf(norm_df, out_dir + f'{name}_normalized.csv')
