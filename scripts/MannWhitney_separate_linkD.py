import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import mannwhitneyu
import numpy as np

#### Evaluation of morphogenetic potential ####
## Mann Whitney test for Overall morphospaces comparison - Separate-linkageD dataset ##
separate_linkD = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/separate_linkDistance/separate_linkD.csv')
separate_linkD.columns = ['morphospace_id', 'case', 'dim', 'linkage', 'clusters', 'linkage_distance']
print(separate_linkD.head())
print(separate_linkD.shape)
# print(separate_linkD['celltype'].unique())
# print(separate_linkD['dim'].unique())
# print(separate_linkD['linkage'].unique())
print(separate_linkD['linkage_distance'].dtype)
print(separate_linkD['linkage_distance'].nunique())
print(separate_linkD['linkage_distance'].min())
print(separate_linkD['linkage_distance'].max())
print(separate_linkD.isna().any().any())

maxD = separate_linkD['linkage_distance'].max()

# Split dataframe by combinations of data (X-dim0, X-dim1, A-dim0, A-dim1, B-dim0, B-dim1)
sep_linkD_X_dim0 = separate_linkD.query("celltype == 'X' and dim == 'dim0' and linkage == 'average'")
# print(sep_linkD_X_dim0.head())
# print(sep_linkD_X_dim0.shape)

sep_linkD_X_dim1 = separate_linkD.query("celltype == 'X' and dim == 'dim1' and linkage == 'average'")
# print(sep_linkD_X_dim1.head())
# print(sep_linkD_X_dim1.shape)

sep_linkD_A_dim0 = separate_linkD.query("celltype == 'A' and dim == 'dim0' and linkage == 'average'")
# print(sep_linkD_A_dim0.head())
# print(sep_linkD_A_dim0.shape)

sep_linkD_A_dim1 = separate_linkD.query("celltype == 'A' and dim == 'dim1' and linkage == 'average'")
# print(sep_linkD_A_dim1.head())
# print(sep_linkD_A_dim1.shape)

sep_linkD_B_dim0 = separate_linkD.query("celltype == 'B' and dim == 'dim0' and linkage == 'average'")
# print(sep_linkD_B_dim0.head())
# print(sep_linkD_B_dim0.shape)

sep_linkD_B_dim1 = separate_linkD.query("celltype == 'B' and dim == 'dim1' and linkage == 'average'")
# print(sep_linkD_B_dim1.head())
# print(sep_linkD_B_dim1.shape)

dataframes = {
    'X-dim0': sep_linkD_X_dim0,
    'X-dim1': sep_linkD_X_dim1,
    'A-dim0': sep_linkD_A_dim0,
    'A-dim1': sep_linkD_A_dim1,
    'B-dim0': sep_linkD_B_dim0,
    'B-dim1': sep_linkD_B_dim1,
}

## Global histograms
fig, axes = plt.subplots(nrows=2, ncols=3, figsize=(15, 10))
color_homo = 'dodgerblue'
color_hetero = 'limegreen'
label_homo = 'clusters_homo'
label_hetero = 'clusters_hetero'
n_bins = 30
base_path = '/home/adminc/Documents/admin_cc3d/Figures/stats/separate_linkD/'

# --- Row 0 ---
sns.histplot(data=sep_linkD_X_dim0, x='clusters_homo', color=color_homo, label=label_homo, bins=n_bins, ax=axes[0, 0])
sns.histplot(data=sep_linkD_X_dim0, x='clusters_hetero', color=color_hetero, label=label_hetero, bins=n_bins, alpha=0.7, ax=axes[0, 0])
axes[0, 0].set_xlabel('X-dim0')
axes[0, 0].grid(True)

sns.histplot(data=sep_linkD_A_dim0, x='clusters_homo', color=color_homo, label=label_homo, bins=n_bins, ax=axes[0, 1])
sns.histplot(data=sep_linkD_A_dim0, x='clusters_hetero', color=color_hetero, label=label_hetero, bins=n_bins, alpha=0.7, ax=axes[0, 1])
axes[0, 1].set_xlabel('A-dim0')
axes[0, 1].grid(True)

sns.histplot(data=sep_linkD_B_dim0, x='clusters_homo', color=color_homo, label=label_homo, bins=n_bins, ax=axes[0, 2])
sns.histplot(data=sep_linkD_B_dim0, x='clusters_hetero', color=color_hetero, label=label_hetero, bins=n_bins, alpha=0.7, ax=axes[0, 2])
axes[0, 2].set_xlabel('B-dim0')
axes[0, 2].grid(True)

# --- Row 1 ---
sns.histplot(data=sep_linkD_X_dim1, x='clusters_homo', color=color_homo, label=label_homo, bins=n_bins, ax=axes[1, 0])
sns.histplot(data=sep_linkD_X_dim1, x='clusters_hetero', color=color_hetero, label=label_hetero, bins=n_bins, alpha=0.7, ax=axes[1, 0])
axes[1, 0].set_xlabel('X-dim1')
axes[1, 0].grid(True)

sns.histplot(data=sep_linkD_A_dim1, x='clusters_homo', color=color_homo, label=label_homo, bins=n_bins, ax=axes[1, 1])
sns.histplot(data=sep_linkD_A_dim1, x='clusters_hetero', color=color_hetero, label=label_hetero, bins=n_bins, alpha=0.7, ax=axes[1, 1])
axes[1, 1].set_xlabel('A-dim1')
axes[1, 1].grid(True)

sns.histplot(data=sep_linkD_B_dim1, x='clusters_homo', color=color_homo, label=label_homo, bins=n_bins, ax=axes[1, 2])
sns.histplot(data=sep_linkD_B_dim1, x='clusters_hetero', color=color_hetero, label=label_hetero, bins=n_bins, alpha=0.7, ax=axes[1, 2])
axes[1, 2].set_xlabel('B-dim1')
axes[1, 2].grid(True)

# --- Single legend for the whole figure ---
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc='upper center', ncol=2, bbox_to_anchor=(0.5, 1.02))

plt.savefig('/home/adminc/Documents/admin_cc3d/Figures/stats/separate_linkD/global_hist.png', dpi=150, bbox_inches='tight')
plt.close()


## Plot a grid of histograms for a subset of K values
def plot_K_histograms(df, title, save_path, color_homo, color_hetero, label_homo, label_hetero, n_bins=30, nvals=200, ncols=5):
    """
    Plots a grid of histograms for each sampled K value in the dataframe.

    Parameters
    ----------
    df          : dataframe with columns 'linkage_distance', 'clusters_homo', 'clusters_hetero'
    title       : figure title
    save_path   : full path to save the figure (e.g. '.../my_plot.png')
    nvals       : number of K vals (default: 200)
    ncols       : number of columns in the grid (default: 5)
    """
    k_values = np.linspace(0, maxD, nvals)
    n = len(k_values)
    nrows = -(-n // ncols)

    fig, axes = plt.subplots(nrows=nrows, ncols=ncols, figsize=(20, nrows * 3))
    axes_flat = axes.flatten()

    for ax, k in zip(axes_flat, k_values):
        subset = df[df['linkage_distance'] == k]
        sns.histplot(data=subset, x='clusters_homo', color=color_homo, label=label_homo, bins=n_bins, ax=ax, alpha=1)
        sns.histplot(data=subset, x='clusters_hetero', color=color_hetero, label=label_hetero, bins=n_bins, ax=ax, alpha=0.7)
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

for name, df in dataframes.items():
    plot_K_histograms(df, name, base_path + f'hist_{name}.png', color_homo, color_hetero, label_homo, label_hetero)


## Data visualization: K vs clusters
fig, axes = plt.subplots(nrows=2, ncols=3, figsize=(15, 10))

# --- Row 0 ---
sns.scatterplot(data=sep_linkD_X_dim0, x='linkage_distance', y='clusters_homo', color=color_homo, alpha=1, s=15, label=label_homo, ax=axes[0, 0])
sns.scatterplot(data=sep_linkD_X_dim0, x='linkage_distance', y='clusters_hetero', color=color_hetero, alpha=1, s=15, label=label_hetero, ax=axes[0, 0])
axes[0, 0].set_xlabel('X-dim0')
axes[0, 0].grid(True)

sns.scatterplot(data=sep_linkD_A_dim0, x='linkage_distance', y='clusters_homo', color=color_homo, alpha=1, s=15, label=label_homo, ax=axes[0, 1])
sns.scatterplot(data=sep_linkD_A_dim0, x='linkage_distance', y='clusters_hetero', color=color_hetero, alpha=1, s=15, label=label_hetero, ax=axes[0, 1])
axes[0, 1].set_xlabel('A-dim0')
axes[0, 1].grid(True)

sns.scatterplot(data=sep_linkD_B_dim0, x='linkage_distance', y='clusters_homo', color=color_homo, alpha=1, s=15, label=label_homo, ax=axes[0, 2])
sns.scatterplot(data=sep_linkD_B_dim0, x='linkage_distance', y='clusters_hetero', color=color_hetero, alpha=1, s=15, label=label_hetero, ax=axes[0, 2])
axes[0, 2].set_xlabel('B-dim0')
axes[0, 2].grid(True)

# --- Row 1 ---
sns.scatterplot(data=sep_linkD_X_dim1, x='linkage_distance', y='clusters_homo', color=color_homo, alpha=1, s=15, label=label_homo, ax=axes[1, 0])
sns.scatterplot(data=sep_linkD_X_dim1, x='linkage_distance', y='clusters_hetero', color=color_hetero, alpha=1, s=15, label=label_hetero, ax=axes[1, 0])
axes[1, 0].set_xlabel('X-dim1')
axes[1, 0].grid(True)

sns.scatterplot(data=sep_linkD_A_dim1, x='linkage_distance', y='clusters_homo', color=color_homo, alpha=1, s=15, label=label_homo, ax=axes[1, 1])
sns.scatterplot(data=sep_linkD_A_dim1, x='linkage_distance', y='clusters_hetero', color=color_hetero, alpha=1, s=15, label=label_hetero, ax=axes[1, 1])
axes[1, 1].set_xlabel('A-dim1')
axes[1, 1].grid(True)

sns.scatterplot(data=sep_linkD_B_dim1, x='linkage_distance', y='clusters_homo', color=color_homo, alpha=1, s=15, label=label_homo, ax=axes[1, 2])
sns.scatterplot(data=sep_linkD_B_dim1, x='linkage_distance', y='clusters_hetero', color=color_hetero, alpha=1, s=15, label=label_hetero, ax=axes[1, 2])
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
def mannwhitney_per_K(df, name, nvals=200):
    """
    Performs a Mann-Whitney U test for each unique K value.
    Returns a dataframe with the results.
    
    Parameters
    ----------
    df   : dataframe with columns 'linkage_distance', 'clusters_homo', 'clusters_hetero'
    name : label for this dataframe (used in the output)
    """
    results = []
    k_values = np.linspace(0, maxD, nvals)

    for k in k_values:
        subset = df[df['linkage_distance'] == k]
        
        homo   = subset['clusters_homo']
        hetero = subset['clusters_hetero']
        
        stat, p_value = mannwhitneyu(x=homo, y=hetero, alternative='less')
        
        results.append({
            'dataset': name,
            'linkage_distance':       k,
            'U_stat':  stat,
            'p_value': p_value
        })

    return pd.DataFrame(results)

all_results = []
for name, df in dataframes.items():
    result_df = mannwhitney_per_K(df, name)
    all_results.append(result_df)

mw_results_separate_linkD = pd.concat(all_results, ignore_index=True)
mw_results_separate_linkD.to_csv(base_path + 'mw_separate_linkD.csv')