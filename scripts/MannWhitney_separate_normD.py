import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import mannwhitneyu
import matplotlib.ticker as ticker


#######################################################
######## Evaluation of morphogenetic potential ########
#######################################################

#### Mann Whitney test for Overall morphospaces comparison - Separate-normalizedD dataset ####
sep_normD_X_dim0 = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/X-dim0_normalized.csv')
sep_normD_X_dim1 = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/X-dim1_normalized.csv')
sep_normD_A_dim0 = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/A-dim0_normalized.csv')
sep_normD_A_dim1 = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/A-dim1_normalized.csv')
sep_normD_B_dim0 = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/B-dim0_normalized.csv')
sep_normD_B_dim1 = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/B-dim1_normalized.csv')
dataframes = {
    'X-dim0': sep_normD_X_dim0,
    'X-dim1': sep_normD_X_dim1,
    'A-dim0': sep_normD_A_dim0,
    'A-dim1': sep_normD_A_dim1,
    'B-dim0': sep_normD_B_dim0,
    'B-dim1': sep_normD_B_dim1,
}

## Global histograms
base_path = '/home/adminc/Documents/admin_cc3d/Figures/stats/separate_normD/'
my_palette = {
    'homo': 'dodgerblue',
    'hetero': 'limegreen'
}
'''
def plot_global_histograms(dfs, title, save_path, n_bins=30):
    fig, axes = plt.subplots(nrows=2, ncols=3, figsize=(15, 10))
    axes_flat = axes.ravel('F')

    for ax, (name, df) in zip(axes_flat, dfs.items()):
        sns.histplot(data=df, x='clusters', hue='case', bins=n_bins, multiple='dodge', palette=my_palette, ax=ax)
        ax.set_xlabel(name)
        ax.grid(True)

    handles, labels = axes_flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='upper center', ncol=2, bbox_to_anchor=(0.5, 1.02))
    fig.suptitle(title)

    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'Saved: {save_path}')

plot_global_histograms(
    dfs=dataframes,
    title='Global Histograms',
    save_path=base_path + 'global_hist.png'
)


## Plot a grid of histograms for a subset of K values
def plot_K_histograms(df, title, save_path, n_bins=30, step=300, ncols=4):
    k_values = sorted(df['normalized_distance'].unique())[::step]
    nrows = -(-(len(k_values)) // ncols)
    fig, axes = plt.subplots(nrows=nrows, ncols=ncols, figsize=(20, nrows * 3))
    axes_flat = axes.flatten()

    for ax, k in zip(axes_flat, k_values):
        subset = df[df['normalized_distance'] == k]
        sns.histplot(data=subset, x='clusters', hue='case', bins=n_bins, multiple='dodge', palette=my_palette, ax=ax)
        ax.set_title(f'normalized_distance = {k}')
        ax.grid(True)
        legend = ax.get_legend()
        if legend is not None:
            legend.remove()

    for ax in axes_flat[len(k_values):]:
        ax.set_visible(False)

    handles, labels = axes_flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='upper center', ncol=2, bbox_to_anchor=(0.5, 1.01))
    fig.suptitle(title, fontsize=14, y=1.03)

    plt.tight_layout()
    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'Saved: {save_path}')

for name, df in dataframes.items():
    plot_K_histograms(df, name, base_path + f'hist_{name}.png')
'''

## Data visualization: K vs clusters
def plot_Kvsclusters(dfs, title, save_path):
    fig, axes = plt.subplots(nrows=2, ncols=3, figsize=(15, 10))
    axes_flat = axes.ravel('F')

    for ax, (name, df) in zip(axes_flat, dfs.items()):
        sns.scatterplot(data=df, x='normalized_distance', y='clusters', hue='case', palette=my_palette, alpha=1, s=15, ax=ax)
        ax.set_yscale('log')
        ax.set_xlabel(name)
        ax.grid(True)

    handles, labels = axes_flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='upper center', ncol=2, bbox_to_anchor=(0.5, 1.02))
    fig.suptitle(title)

    for ax in axes.flat:
        ax.get_legend().remove()

    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'Saved: {save_path}')

plot_Kvsclusters(
    dfs=dataframes,
    title='Global K vs clusters',
    save_path=base_path + 'global_scatter_log.png'
)

'''
## Mann Whitney tests
def mannwhitney_per_K(df, name):
    """
    Performs a Mann-Whitney U test for each unique distance value.
    Returns a dataframe with the results.
    
    Parameters
    ----------
    df   : dataframe with columns 'normalized_distance', 'clusters', 'case'
    name : label for this dataframe (used in the output)
    """
    results = []
    distances = sorted(df['normalized_distance'].unique())

    for d in distances:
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
'''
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
