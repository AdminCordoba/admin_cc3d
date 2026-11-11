import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import mannwhitneyu
import matplotlib.ticker as ticker
import os


#######################################################
######## Evaluation of morphogenetic potential ########
#######################################################

#### Mann Whitney test for Overall morphospaces comparison - Separate-normalizedD dataset ####
data_path = '/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_distance/'   # one subfolder per linkage
LINKAGES = ['average', 'complete', 'single', 'ward']
NAMES = ['X-dim0', 'X-dim1', 'A-dim0', 'A-dim1', 'B-dim0', 'B-dim1']

## Global histograms
base_path = '/home/adminc/Documents/admin_cc3d/Figures/stats/3_separate_normD/'   # one subfolder per linkage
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

def assign_category(p):
    if p <= 0.01:
        return '≤ 0.01'
    elif p <= 0.05:
        return '0.01 < p ≤ 0.05'
    else:
        return '> 0.05'

pval_palette = {
    '≤ 0.01':          'red',
    '0.01 < p ≤ 0.05': 'orange',
    '> 0.05':          'steelblue'
}

def plot_pvals(dfs, out_dir, title_prefix=''):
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
        plt.title(f'{title_prefix}{name}', fontsize=14, fontweight="bold")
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
        plt.savefig(out_dir + f'pval_log_{name}.png', dpi=150, bbox_inches='tight')
        plt.close()
        print(f'Saved: {out_dir}pval_log_{name}.png')


## Run the full pipeline for every linkage method
all_linkage_results = []

for linkage in LINKAGES:
    print(f'\n===== Linkage: {linkage} =====')
    in_dir = os.path.join(data_path, linkage) + '/'
    out_dir = os.path.join(base_path, linkage) + '/'
    os.makedirs(out_dir, exist_ok=True)

    dataframes = {name: pd.read_csv(in_dir + f'{name}_normalized.csv') for name in NAMES}

    # Data visualization: K vs clusters
    plot_Kvsclusters(
        dfs=dataframes,
        title=f'Global K vs clusters ({linkage} linkage)',
        save_path=out_dir + 'global_scatter_log.png'
    )

    # Mann Whitney tests
    mw_results = pd.concat([mannwhitney_per_K(df, name) for name, df in dataframes.items()],
                           ignore_index=True)
    mw_results.insert(0, 'linkage', linkage)
    mw_results.to_csv(out_dir + 'mw_separate_normD.csv')
    print(mw_results.head())

    mw_results['significance'] = mw_results['p_value'].apply(assign_category)
    all_linkage_results.append(mw_results)

    # Plot Mann Whitney p-values
    pvals_dfs = {name: mw_results[mw_results['dataset'] == name] for name in NAMES}
    plot_pvals(dfs=pvals_dfs, out_dir=out_dir, title_prefix=f'{linkage} - ')

# All linkages together in a single table
mw_all = pd.concat(all_linkage_results, ignore_index=True)
mw_all.to_csv(os.path.join(base_path, 'mw_separate_normD_all_linkages.csv'))
print(f'Saved: {os.path.join(base_path, "mw_separate_normD_all_linkages.csv")}')
