import pandas as pd
import numpy as np

# Normalize distances
# for each dendrogram (morphospace) find first distance where clusters become 1, that distance make it 1, las otras dividirlas entre la distancia más grande
sep_linkD_X_dim0 = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/X-dim0.csv')
sep_linkD_X_dim1 = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/X-dim1.csv')
sep_linkD_A_dim0 = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/A-dim0.csv')
sep_linkD_A_dim1 = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/A-dim1.csv')
sep_linkD_B_dim0 = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/B-dim0.csv')
sep_linkD_B_dim1 = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/B-dim1.csv')
dfs = {
    'X-dim0': sep_linkD_X_dim0,
    'X-dim1': sep_linkD_X_dim1,
    'A-dim0': sep_linkD_A_dim0,
    'A-dim1': sep_linkD_A_dim1,
    'B-dim0': sep_linkD_B_dim0,
    'B-dim1': sep_linkD_B_dim1,
}

are_there_distance_dups = [df['linkage_distance'].duplicated().any() for df in dfs.values()]
print(are_there_distance_dups)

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


base_path = '/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/'

def completedf (df, save_path):
    print((df['normalized_distance'].value_counts()).unique())
    sorted_distances = sorted(df['normalized_distance'].unique())
    morphospaces = sorted(df['morphospace_id'].unique())
    empty = pd.DataFrame(columns=morphospaces, index=sorted_distances)
    for s in sorted_distances:
        m = df.loc[df['normalized_distance'] == s, ['morphospace_id', 'clusters']]
        m = m.values.flatten().tolist()

        empty.loc[s, m[0]] = m[1]
    empty.iloc[0] = empty.iloc[0].fillna(1331)
    empty = empty.ffill()

    empty.index.name = 'normalized_distance'
    empty.reset_index(inplace=True)
    df_complete = empty.melt(id_vars=['normalized_distance'], var_name='morphospace_id', value_name='clusters')
    df_complete['case'] = df_complete['morphospace_id'].str.extract('([a-z]+)')
    df_complete.to_csv(save_path, index=False)
    print(df_complete)

for name, df in dfs.items():
    norm_df = normalize_distance(df)
    completedf(norm_df, base_path + f'{name}_normalized.csv')