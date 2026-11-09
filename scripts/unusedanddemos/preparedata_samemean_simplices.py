import pandas as pd
import os
# pd.set_option('display.max_columns', None)
# pd.set_option('display.max_colwidth', None)
# pd.set_option('display.width', 1000)
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg')
import numpy as np
from collections import Counter
import math


'''
## Prepare same mean H0 and H1 data for statistical tests

BASE_PATH = "/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/resultados_topologicos_same_mean"

all_dfs = []

for file in os.listdir(BASE_PATH):
    print(file)
    path = os.path.join(BASE_PATH, file)

    df = pd.read_csv(path)
    all_dfs.append(df)

samemean_topological = pd.concat(all_dfs, ignore_index=True)
samemean_topological.drop('tipo_radio', axis=1, inplace=True)
samemean_topological.rename(columns={'param_combo': 'adh_comb',
                       'sim_type': 'morphospace_type', 
                       'PID': 'sim_id',
                       'radio': 'radius',
                       'pvalor': 'pval'}, inplace=True)
print(samemean_topological.columns.to_list())
samemean_topological['adh_comb'] = samemean_topological['adh_comb'].str.replace('same_mean_', '', regex=False)
#print(len(samemean_topological))
#print(samemean_topological.duplicated().sum())
samemean_topological.drop_duplicates(inplace = True)
#print(len(samemean_topological))

samemean_topological.to_csv(BASE_PATH + '/simplices.csv', index=False)
print(f"\nFinal dataframe shape: {samemean_topological.shape}")
'''

samemean_topological = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/resultados_topologicos_same_mean/simplices.csv')
print(samemean_topological.head(10))
# print(samemean_topological['adh_comb'].unique())
# print(samemean_topological.groupby(['adh_comb', 'morphospace_type'])['sim_id'].nunique())
# print(samemean_topological.value_counts(['adh_comb', 'morphospace_type']))
# print(samemean_topological.groupby(['adh_comb', 'morphospace_type'])['radius'].unique())
radii = pd. DataFrame(samemean_topological.groupby(['adh_comb', 'morphospace_type'])['radius'].unique())
radii.reset_index(level=['adh_comb', 'morphospace_type'], inplace=True)
print(radii)
# comparison = radii.pivot(index='adh_comb', columns='morphospace_type', values='radius')
# hetero_tuples = comparison['hetero'].apply(tuple)
# homo_tuples = comparison['homo'].apply(tuple)
# print(hetero_tuples == homo_tuples)

flat_radii = np.array(np.concatenate(radii['radius']), dtype=float)
# print(flat_radii)
# sns.histplot(flat_radii, bins=60)
# plt.savefig('/home/adminc/Documents/admin_cc3d/Figures/stats/samemean_topo/radii_hist.png')

print(pd.Series(flat_radii).value_counts())
top_vals = Counter(flat_radii).most_common(6)
# print(top_vals)


samemean_topo_bd = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/birth_death.csv')
samemean_topo_bd =samemean_topo_bd[['adh_comb', 'morphospace_type', 'sim_name', 'celltype', 'dimension', 'birth', 'death']]
print(samemean_topo_bd)


# Get Betti numbers and plot histograms
def plot_betti_histograms(df, save_path, title="Distributions of Betti numbers", bins=20):
    group_cols = ["adh_comb", "morphospace_type", "celltype", "dimension"]
    groups = list(df.groupby(group_cols))
    n = len(groups)

    ncols = 6
    nrows = math.ceil(n / ncols)

    fig, axes = plt.subplots(nrows, ncols, figsize=(ncols * 3.5, nrows * 3.2), squeeze=False)
    axes_flat = axes.flatten()

    for ax, (key, sub) in zip(axes_flat, groups):
        adh, morpho, celltype, dim = key
        sns.histplot(sub["Betti"], bins=bins, ax=ax, color="steelblue")
        ax.set_title(f"{adh} | {morpho} | {celltype} | dim={dim}", fontsize=8)
        ax.set_xlabel("Betti")
        ax.set_ylabel("Count")

    # hide unused axes
    for ax in axes_flat[n:]:
        ax.axis("off")

    fig.suptitle(title, fontsize=14)
    fig.tight_layout(rect=[0, 0, 1, 0.97])

    fig.savefig(save_path, dpi=150)
    plt.close(fig)


for i, v in enumerate(top_vals):
    r = v[0]
    smtopobd = samemean_topo_bd[(samemean_topo_bd['birth'] < r) & (samemean_topo_bd['death'] > r)]

    # For each sim_name, celltype, dimension, sum num of rows
    smtopobd = smtopobd.groupby(
        ['adh_comb', 'morphospace_type', 'sim_name', 'celltype', 'dimension']
    ).size().reset_index().rename(columns={0: 'Betti'})
    print(smtopobd)

    # Save the dataframe
    smtopobd.to_csv(f'/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/bd_r{i}.csv')

    # Plot and save the histogram grid for this r value
    plot_betti_histograms(
        smtopobd,
        save_path=f'/home/adminc/Documents/admin_cc3d/Figures/stats/samemean_topo/betti_hist_r{i}.png',
        title=f"Betti distributions — r{i} (r={r:.4g})"
    )
