import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import mannwhitneyu


#######################################################
######## Evaluation of morphogenetic potential ########
#######################################################

#### Statistical test for same_mean matrix distances ####
distances_df = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/5x5x5/matrix_distances.csv')
# print(distances_df.head())
# print(distances_df.shape)
# print(distances_df['adh_comb'].unique())
# print(distances_df['celltype'].unique())
# print(distances_df['sim1'].unique())
# print(distances_df['sim2'].unique())
# print(distances_df['comparison'].unique())
# print(distances_df['dimension'].unique())
# print(distances_df['distance'].dtype)
# print(distances_df.isna().any().any())

base_path = '/home/adminc/Documents/admin_cc3d/Figures/stats/4_samemean_distances/5x5x5/'
my_palette = {'hetero-hetero': 'limegreen', 'homo-homo': 'dodgerblue', 'homo-hetero': 'tomato'}

adh_categories = sorted(distances_df['adh_comb'].unique())

'''
## Histograms ## <- Warning: this is only for global (X), it does not include A and B
distances_df = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/rips/matrix_distances_onlyglobal.csv')

fig, axes = plt.subplots(5, 4, figsize=(20, 25))
axes = axes.flatten()

for i, adh in enumerate(adh_categories):
    subset = distances_df[distances_df['adh_comb'] == adh]

    sns.histplot(data=subset, x='h0_distance', hue='comparison', multiple='dodge', ax=axes[i * 2],
                alpha=0.6, bins=20, palette=my_palette)
    axes[i * 2].set_title(f'{adh} — h0_distance')

    sns.histplot(data=subset, x='h1_distance', hue='comparison', multiple='dodge', ax=axes[i * 2 + 1],
                alpha=0.6, bins=20, palette=my_palette)
    axes[i * 2 + 1].set_title(f'{adh} — h1_distance')

    # remove individual legends except for the last pair
    if i < len(adh_categories) - 1:
        axes[i * 2].get_legend().remove()
        axes[i * 2 + 1].get_legend().remove()

# move the last legend to outside the plot as a shared legend
legend = axes[-1].get_legend()
handles, labels = axes[-1].get_legend_handles_labels()
legend.remove()
fig.legend(handles=handles, labels=labels, loc='lower center', ncol=3,
        fontsize=12, bbox_to_anchor=(0.5, -0.02))

plt.suptitle('h0 and h1 distances', fontsize=16, y=1.01)
plt.tight_layout()
plt.savefig(base_path + 'histograms.png', bbox_inches='tight')
plt.close()
'''

## Boxplots ##
# 1 figure per adh_comb, x = X0, X1, A0, A1, B0, B1, y = distance, hue = homohomo, heterohetero, homohetero

# Combine celltype and dimension columns into a single temporary series
distances_df['celltype-dimension'] = distances_df['celltype'].astype(str) + "-" + distances_df['dimension'].astype(str)
ctdim_categories = distances_df['celltype-dimension'].unique()

for adh in adh_categories:
    plt.figure(figsize=(12, 6))

    subset = distances_df[distances_df['adh_comb'] == adh]
    sns.boxplot(data=subset, x="celltype-dimension", y="distance", hue="comparison", 
                hue_order=['homo-homo', 'hetero-hetero', 'homo-hetero'],
                palette=my_palette,
                fliersize=1)
    plt.title(adh)
    plt.tight_layout()
    plt.savefig(base_path + f'boxplot_{adh}.png', bbox_inches='tight')
    plt.close()
    print(f'Saved: boxplot_{adh}.png')


## Mann Whitney tests ##
# at each adh_comb, then at each combined_axis = X0, X1, A0, A1, B0, B1
# homohomo vs heterohetero (azul vs verde), homohomo vs homohetero (azul vs naranja), heterohetero vs homohetero (verde vs naranja)
results = []

for adh in adh_categories:
    subset = distances_df[distances_df['adh_comb'] == adh]

    for ctdim in ctdim_categories:
        ctd_subset = subset[subset['celltype-dimension'] == ctdim]

        hoho = ctd_subset[ctd_subset['comparison'] == 'homo-homo']['distance']
        hohe = ctd_subset[ctd_subset['comparison'] == 'homo-hetero']['distance']
        hehe = ctd_subset[ctd_subset['comparison'] == 'hetero-hetero']['distance']

        stat, p_value = mannwhitneyu(x=hoho, y=hehe, alternative='less')
        results.append({
            'adh_comb': adh,
            'celltype-dim': ctdim,
            'test': 'homo-homo < hetero-hetero',
            'U_stat': stat,
            'p_value': p_value
        })

        stat, p_value = mannwhitneyu(x=hoho, y=hohe, alternative='less')
        results.append({
            'adh_comb': adh,
            'celltype-dim': ctdim,
            'test': 'homo-homo < homo-hetero',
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
    sns.scatterplot(data=subset, x='celltype-dim', y='p_value', style='test',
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
