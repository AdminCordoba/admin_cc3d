import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import mannwhitneyu
import numpy as np

#### Evaluation of morphogenetic potential ####
## Mann Whitney test for Overall morphospaces comparison - Separate-linkageD dataset ##
sep_linkD_X_dim0 = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_linkDistance/X-dim0.csv')
sep_linkD_X_dim1 = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_linkDistance/X-dim1.csv')
sep_linkD_A_dim0 = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_linkDistance/A-dim0.csv')
sep_linkD_A_dim1 = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_linkDistance/A-dim1.csv')
sep_linkD_B_dim0 = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_linkDistance/B-dim0.csv')
sep_linkD_B_dim1 = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_linkDistance/B-dim1.csv')
dfs = {
    'X-dim0': sep_linkD_X_dim0,
    'X-dim1': sep_linkD_X_dim1,
    'A-dim0': sep_linkD_A_dim0,
    'A-dim1': sep_linkD_A_dim1,
    'B-dim0': sep_linkD_B_dim0,
    'B-dim1': sep_linkD_B_dim1,
}

## Global histograms
base_path = '/home/adminc/Documents/admin_cc3d/Figures/stats/separate_linkD/'
fig, axes = plt.subplots(nrows=2, ncols=3, figsize=(15, 10))
my_palette = {
    'homo': 'dodgerblue',
    'hetero': 'limegreen'
}
n_bins = 30

# --- Row 0 ---
sns.histplot(data=sep_linkD_X_dim0, x='clusters', hue='case', bins=n_bins, multiple='dodge', palette=my_palette, ax=axes[0, 0])
axes[0, 0].set_xlabel('X-dim0')
axes[0, 0].grid(True)

sns.histplot(data=sep_linkD_A_dim0, x='clusters', hue='case', bins=n_bins, multiple='dodge', palette=my_palette, ax=axes[0, 1])
axes[0, 1].set_xlabel('A-dim0')
axes[0, 1].grid(True)

sns.histplot(data=sep_linkD_B_dim0, x='clusters', hue='case', bins=n_bins, multiple='dodge', palette=my_palette, ax=axes[0, 2])
axes[0, 2].set_xlabel('B-dim0')
axes[0, 2].grid(True)

# --- Row 1 ---
sns.histplot(data=sep_linkD_X_dim1, x='clusters', hue='case', bins=n_bins, multiple='dodge', palette=my_palette, ax=axes[1, 0])
axes[0, 0].set_xlabel('X-dim1')
axes[0, 0].grid(True)

sns.histplot(data=sep_linkD_A_dim1, x='clusters', hue='case', bins=n_bins, multiple='dodge', palette=my_palette, ax=axes[1, 1])
axes[0, 1].set_xlabel('A-dim1')
axes[0, 1].grid(True)

sns.histplot(data=sep_linkD_B_dim1, x='clusters', hue='case', bins=n_bins, multiple='dodge', palette=my_palette, ax=axes[1, 2])
axes[0, 2].set_xlabel('B-dim1')
axes[0, 2].grid(True)

plt.savefig(base_path + 'global_hist.png', dpi=150, bbox_inches='tight')
plt.close()


## Plot a grid of histograms for a subset of K values
def plot_K_histograms(df, title, save_path, n_bins=30, step=300, ncols=5):
    """
    Plots a grid of histograms for each sampled K value in the dataframe.

    Parameters
    ----------
    df          : dataframe with columns 'linkage_distance', 'clusters_homo', 'clusters_hetero'
    title       : figure title
    save_path   : full path to save the figure (e.g. '.../my_plot.png')
    step        : spacing between sampled K values (default: every 100th)
    ncols       : number of columns in the grid (default: 5)
    """
    k_values = sorted(df['linkage_distance'].unique())[::step]
    n = len(k_values)
    nrows = -(-n // ncols)

    fig, axes = plt.subplots(nrows=nrows, ncols=ncols, figsize=(20, nrows * 3))
    axes_flat = axes.flatten()

    for ax, k in zip(axes_flat, k_values):
        subset = df[df['linkage_distance'] == k]
        sns.histplot(data=subset, x='clusters', hue='case', bins=n_bins, multiple='dodge', palette=my_palette, ax=ax)
        ax.set_title(f'linkage_distance = {k}')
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

for name, df in dfs.items():
    plot_K_histograms(df, name, base_path + f'hist_{name}.png')


## Data visualization: K vs clusters
fig, axes = plt.subplots(nrows=2, ncols=3, figsize=(15, 10))

# --- Row 0 ---
sns.scatterplot(data=sep_linkD_X_dim0, x='linkage_distance', y='clusters', hue='case', palette=my_palette, alpha=1, s=15, ax=axes[0, 0])
axes[0, 0].set_xlabel('X-dim0')
axes[0, 0].grid(True)

sns.scatterplot(data=sep_linkD_A_dim0, x='linkage_distance', y='clusters', hue='case', palette=my_palette, alpha=1, s=15, ax=axes[0, 1])
axes[0, 1].set_xlabel('A-dim0')
axes[0, 1].grid(True)

sns.scatterplot(data=sep_linkD_B_dim0, x='linkage_distance', y='clusters', hue='case', palette=my_palette, alpha=1, s=15, ax=axes[0, 2])
axes[0, 2].set_xlabel('B-dim0')
axes[0, 2].grid(True)

# --- Row 1 ---
sns.scatterplot(data=sep_linkD_X_dim1, x='linkage_distance', y='clusters', hue='case', palette=my_palette, alpha=1, s=15, ax=axes[1, 0])
axes[1, 0].set_xlabel('X-dim1')
axes[1, 0].grid(True)

sns.scatterplot(data=sep_linkD_A_dim1, x='linkage_distance', y='clusters', hue='case', palette=my_palette, alpha=1, s=15, ax=axes[1, 1])
axes[1, 1].set_xlabel('A-dim1')
axes[1, 1].grid(True)

sns.scatterplot(data=sep_linkD_B_dim1, x='linkage_distance', y='clusters', hue='case', palette=my_palette, alpha=1, s=15, ax=axes[1, 2])
axes[1, 2].set_xlabel('B-dim1')
axes[1, 2].grid(True)

# --- Single legend for the whole figure ---
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc='upper center', ncol=2, bbox_to_anchor=(0.5, 1.02))

# --- Remove individual legends seaborn adds automatically ---
for ax in axes.flat:
    ax.get_legend().remove()

plt.savefig('/home/adminc/Documents/admin_cc3d/Figures/stats/separate_linkD/global_scatter.png', dpi=150, bbox_inches='tight')
plt.close()


## Mann Whitney tests
def mannwhitney_per_K(df, name):
    """
    Performs a Mann-Whitney U test for each unique distance value.
    Returns a dataframe with the results.
    
    Parameters
    ----------
    df   : dataframe with columns 'linkage_distance', 'clusters', 'case'
    name : label for this dataframe (used in the output)
    """
    results = []
    k_values = sorted(df['linkage_distance'].unique())

    for k in k_values:
        subset = df[df['linkage_distance'] == k]

        homo = subset[subset['case'] == 'homo']['clusters']
        hetero = subset[subset['case'] == 'hetero']['clusters']
        
        stat, p_value = mannwhitneyu(x=homo, y=hetero, alternative='less')
        
        results.append({
            'dataset': name,
            'linkage_distance':       k,
            'U_stat':  stat,
            'p_value': p_value
        })

    return pd.DataFrame(results)

all_results = []
for name, df in dfs.items():
    result_df = mannwhitney_per_K(df, name)
    all_results.append(result_df)

mw_results_separate_linkD = pd.concat(all_results, ignore_index=True)
mw_results_separate_linkD.to_csv(base_path + 'mw_separate_linkD.csv')