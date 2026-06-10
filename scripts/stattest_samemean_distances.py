import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns


#######################################################
######## Evaluation of morphogenetic potential ########
#######################################################

#### Statistical test for same_mean matrix distances ####

distances_df = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/rips/matrix_distances.csv')
print(distances_df.head())
print(distances_df.shape)
print(distances_df['adh_comb'].unique())
print(distances_df['sim1'].unique())
print(distances_df['sim2'].unique())
print(distances_df['h0_distance'].dtype)
print(distances_df['h1_distance'].dtype)
print(distances_df.isna().any().any())

## Histograms
base_path = '/home/adminc/Documents/admin_cc3d/Figures/stats/samemean_distances/'
my_palette = {'hetero-hetero': 'limegreen', 'homo-homo': 'dodgerblue', 'homo-hetero': 'tomato'}

adh_categories = sorted(distances_df['adh_comb'].unique())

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


## Mann Whitney tests
# homohomo vs hetero hetero (azul vs verde), homohomo vs homohetero (azul vs naranja), heterohetero vs homohetero (verde vs naranja)
def mannwhitney_per_K(df, name):
    results = []

    for adh in adh_categories:
        subset = df[df['adh_comb'] == adh]

        subset = df[df['normalized_distance'] == d]

        homo = subset[subset['case'] == 'homo']['clusters']
        hetero = subset[subset['case'] == 'hetero']['clusters']
        
        stat, p_value = mannwhitneyu(x=homo, y=hetero, alternative='less')
        
        results.append({
            'dataset': name,
            'normalized_distance': d,
            'U_stat': stat,
            'p_value': p_value
        })

    return pd.DataFrame(results)

alldfs_results = []
for name, df in dataframes.items():
    result = mannwhitney_per_K(df, name)
    alldfs_results.append(result)

mw_results_separate_normD = pd.concat(alldfs_results, ignore_index=True)
mw_results_separate_normD.to_csv(base_path + 'mw_separate_normD.csv')

mw_results_separate_normD = pd.read_csv('/home/adminc/Documents/admin_cc3d/Figures/stats/separate_normD/mw_separate_normD.csv', index_col=0)
print(mw_results_separate_normD.head())

def assign_category(p):
    if p <= 0.01:
        return '≤ 0.01'
    elif p <= 0.05:
        return '0.01 < p ≤ 0.05'
    else:
        return '> 0.05'

mw_results_separate_normD['significance'] = mw_results_separate_normD['p_value'].apply(assign_category)

# Plot Mann Whitney p-values
mw_sepnormD_Xdim0 = mw_results_separate_normD[mw_results_separate_normD['dataset'] == 'X-dim0']
mw_sepnormD_Xdim1 = mw_results_separate_normD[mw_results_separate_normD['dataset'] == 'X-dim1']
mw_sepnormD_Adim0 = mw_results_separate_normD[mw_results_separate_normD['dataset'] == 'A-dim0']
mw_sepnormD_Adim1 = mw_results_separate_normD[mw_results_separate_normD['dataset'] == 'A-dim1']
mw_sepnormD_Bdim0 = mw_results_separate_normD[mw_results_separate_normD['dataset'] == 'B-dim0']
mw_sepnormD_Bdim1 = mw_results_separate_normD[mw_results_separate_normD['dataset'] == 'B-dim1']

pvals_dfs = {
    'X-dim0': mw_sepnormD_Xdim0,
    'X-dim1': mw_sepnormD_Xdim1,
    'A-dim0': mw_sepnormD_Adim0,
    'A-dim1': mw_sepnormD_Adim1,
    'B-dim0': mw_sepnormD_Bdim0,
    'B-dim1': mw_sepnormD_Bdim1
}

pval_palette = {
    '≤ 0.01':          'red',
    '0.01 < p ≤ 0.05': 'orange',
    '> 0.05':          'steelblue'
}

def plot_pvals(dfs):
    for name, df in dfs.items():
        fig, ax = plt.subplots(figsize=(8, 6))
        sns.scatterplot(data=df, x='normalized_distance', y='p_value', 
                        hue='significance', 
                        hue_order=['≤ 0.01', '0.01 < p ≤ 0.05', '> 0.05'],
                        palette=pval_palette,
                        alpha=1, s=15, ax=ax)
        ax.set_yscale('log')
        ax.axhline(y=0.05, color='orange', linestyle='--', linewidth=1)
        ax.axhline(y=0.01, color='red',    linestyle='--', linewidth=1)
        #ax.legend()
        plt.title(name, fontsize=14, fontweight="bold")
        ax.xaxis.set_major_locator(ticker.MultipleLocator(5))
        # ax.yaxis.set_major_locator(ticker.MultipleLocator(0.01))
        ax.xaxis.set_major_formatter(ticker.FormatStrFormatter('%.2f'))
        # ax.yaxis.set_major_formatter(ticker.FormatStrFormatter('%.2f'))
        for i, label in enumerate(ax.xaxis.get_ticklabels()):
            if i % 50 != 0: 
                label.set_visible(False)
        # for i, label in enumerate(ax.yaxis.get_ticklabels()):
        #     if i % 10 != 0: 
        #         label.set_visible(False)
        plt.savefig(base_path + f'pval_log_{name}.png', dpi=150, bbox_inches='tight')
        plt.close()
        print(f'Saved: pval_{name}.png')

plot_pvals(dfs = pvals_dfs)
'''
