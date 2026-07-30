import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import mannwhitneyu


#### Statistical test for heritability matrix distances ####
distances_df = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_heritability/heritability_tdaDistances_filtered.csv')
print(distances_df.head())
# print(distances_df.shape)
# print(distances_df['adh_comb'].unique())
# print(distances_df['celltype'].unique())
# print(distances_df['sim1'].unique())
# print(distances_df['sim2'].unique())
# print(distances_df['comparison'].unique())
# print(distances_df['dimension'].unique())
# print(distances_df['cohort_sim1'].unique())
# print(distances_df['cohort_sim2'].unique())
# print(distances_df['cohort-comparison'].unique())
# print(distances_df['distance'].dtype)
# print(distances_df.isna().any().any())

# # ordena sim1 y sim2 dentro de cada fila para crear una llave sim1-sim2 == sim2-sim1
# pares_ordenados = np.sort(distances_df[['sim1', 'sim2']].values, axis=1)
# distances_df['par_key'] = list(zip(pares_ordenados[:, 0], pares_ordenados[:, 1]))

# # marca todas las filas que tienen algún duplicado (incluyendo la fila original)
# cols_grupo = ['celltype', 'dimension']
# distances_df['par_duplicado'] = distances_df.duplicated(subset=cols_grupo + ['par_key'], keep=False)

# print(distances_df['par_duplicado'].sum(), "filas están involucradas en pares repetidos")


base_path = '/home/adminc/Documents/admin_cc3d/Figures/stats/heritability_distances/'
my_palette = {'homo-homo': 'dodgerblue', 'hetero-hetero': 'limegreen'}

adh_categories = sorted(distances_df['adh_comb'].unique())

## Boxplots ##
# 1 figure per adh_comb, x = X0, X1, A0, A1, B0, B1, y = distance, hue = homohomo, heterohetero

# Combine celltype and dimension columns into a single temporary series
distances_df['celltype-dimension'] = distances_df['celltype'].astype(str) + "-" + distances_df['dimension'].astype(str)
ctdim_categories = distances_df['celltype-dimension'].unique()

for adh in adh_categories:
    plt.figure(figsize=(12, 6))

    subset = distances_df[distances_df['adh_comb'] == adh]
    sns.boxplot(data=subset, x="celltype-dimension", y="distance", hue="comparison", 
                hue_order=['homo-homo', 'hetero-hetero'],
                palette=my_palette,
                fliersize=1)
    plt.title(adh)
    plt.tight_layout()
    plt.savefig(base_path + f'boxplot_{adh}.png', bbox_inches='tight')
    plt.close()
    print(f'Saved: boxplot_{adh}.png')


## Mann Whitney tests ##
# at each adh_comb, then at each combined_axis = X0, X1, A0, A1, B0, B1
# homohomo vs heterohetero (azul vs verde)
results = []

for adh in adh_categories:
    subset = distances_df[distances_df['adh_comb'] == adh]

    for ctdim in ctdim_categories:
        ctd_subset = subset[subset['celltype-dimension'] == ctdim]

        hoho = ctd_subset[ctd_subset['comparison'] == 'homo-homo']['distance']
        hehe = ctd_subset[ctd_subset['comparison'] == 'hetero-hetero']['distance']

        stat, p_value = mannwhitneyu(x=hoho, y=hehe, alternative='less')
        results.append({
            'adh_comb': adh,
            'celltype-dim': ctdim,
            'test': 'homo-homo < hetero-hetero',
            'U_stat': stat,
            'p_value': p_value
        })

mw_results_samemean_distances = pd.DataFrame(results)

# Plot p-values
def assign_category(p):
    if p <= 0.01:
        return '≤ 0.01'
    elif p <= 0.05:
        return '0.01 < p ≤ 0.05'
    else:
        return '> 0.05'

mw_results_samemean_distances['significance'] = mw_results_samemean_distances['p_value'].apply(assign_category)
mw_results_samemean_distances.to_csv(base_path + 'mw_results.csv')
print(mw_results_samemean_distances.head())

pval_palette = {
    '≤ 0.01':          'red',
    '0.01 < p ≤ 0.05': 'orange',
    '> 0.05':          'steelblue'
}

for adh in adh_categories:
    plt.figure(figsize=(10, 5))

    subset = mw_results_samemean_distances[mw_results_samemean_distances['adh_comb'] == adh]
    sns.scatterplot(data=subset, x='celltype-dim', y='p_value',
                    hue='significance', 
                    hue_order=['≤ 0.01', '0.01 < p ≤ 0.05', '> 0.05'],
                    palette=pval_palette,
                    alpha=1, s=50)
    #plt.yscale('log')
    plt.axhline(y=0.05, color='orange', linestyle='--', linewidth=1)
    plt.axhline(y=0.01, color='red',    linestyle='--', linewidth=1)
    plt.title(adh, fontsize=14, fontweight="bold")
    plt.legend(fontsize='xx-small', title_fontsize='xx-small')
    plt.tight_layout()
    plt.savefig(base_path + f'pval_{adh}.png', dpi=150, bbox_inches='tight')
    plt.close()
    print(f'Saved: pval_{adh}.png')

