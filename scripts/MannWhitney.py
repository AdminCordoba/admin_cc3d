import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import mannwhitneyu

#### Evaluation of morphogenetic potential ####
## Mann Whitney test for Overall morphospaces comparison ##
combined_K = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/combined_K/combined_K.csv')
print(combined_K.head())
print(combined_K.shape)
# print(combined_K['celltype'].unique())
# print(combined_K['dim'].unique())
# print(combined_K['linkage'].unique())
# print(combined_K['K'].dtype)
# print(combined_K['K'].unique())
print(combined_K.isna().any().any())

# Split dataframe by combinations of data (X-dim0, X-dim1, A-dim0, A-dim1, B-dim0, B-dim1)
comb_K_X_dim0 = combined_K.query("celltype == 'X' and dim == 'dim0' and linkage == 'average'")
# print(comb_K_X_dim0.head())
# print(comb_K_X_dim0.shape)

comb_K_X_dim1 = combined_K.query("celltype == 'X' and dim == 'dim1' and linkage == 'average'")
# print(comb_K_X_dim1.head())
# print(comb_K_X_dim1.shape)

comb_K_A_dim0 = combined_K.query("celltype == 'A' and dim == 'dim0' and linkage == 'average'")
# print(comb_K_A_dim0.head())
# print(comb_K_A_dim0.shape)

comb_K_A_dim1 = combined_K.query("celltype == 'A' and dim == 'dim1' and linkage == 'average'")
# print(comb_K_A_dim1.head())
# print(comb_K_A_dim1.shape)

comb_K_B_dim0 = combined_K.query("celltype == 'B' and dim == 'dim0' and linkage == 'average'")
# print(comb_K_B_dim0.head())
# print(comb_K_B_dim0.shape)

comb_K_B_dim1 = combined_K.query("celltype == 'B' and dim == 'dim1' and linkage == 'average'")
# print(comb_K_B_dim1.head())
# print(comb_K_B_dim1.shape)

# # Global histograms
# fig, axes = plt.subplots(nrows=2, ncols=3, figsize=(15, 10))
# color_homo = 'dodgerblue'
# color_hetero = 'limegreen'
# label_homo = 'clusters_homo'
# label_hetero = 'clusters_hetero'
# n_bins = 30
base_path = '/home/adminc/Documents/admin_cc3d/Figures/stats/combined_K/'

# # --- Row 0 ---
# sns.histplot(data=comb_K_X_dim0, x='clusters_homo', color=color_homo, label=label_homo, bins=n_bins, ax=axes[0, 0])
# sns.histplot(data=comb_K_X_dim0, x='clusters_hetero', color=color_hetero, label=label_hetero, bins=n_bins, ax=axes[0, 0])
# axes[0, 0].set_xlabel('X-dim0')
# axes[0, 0].grid(True)

# sns.histplot(data=comb_K_A_dim0, x='clusters_homo', color=color_homo, label=label_homo, bins=n_bins, ax=axes[0, 1])
# sns.histplot(data=comb_K_A_dim0, x='clusters_hetero', color=color_hetero, label=label_hetero, bins=n_bins, ax=axes[0, 1])
# axes[0, 1].set_xlabel('A-dim0')
# axes[0, 1].grid(True)

# sns.histplot(data=comb_K_B_dim0, x='clusters_homo', color=color_homo, label=label_homo, bins=n_bins, ax=axes[0, 2])
# sns.histplot(data=comb_K_B_dim0, x='clusters_hetero', color=color_hetero, label=label_hetero, bins=n_bins, ax=axes[0, 2])
# axes[0, 2].set_xlabel('B-dim0')
# axes[0, 2].grid(True)

# # --- Row 1 ---
# sns.histplot(data=comb_K_X_dim1, x='clusters_homo', color=color_homo, label=label_homo, bins=n_bins, ax=axes[1, 0])
# sns.histplot(data=comb_K_X_dim1, x='clusters_hetero', color=color_hetero, label=label_hetero, bins=n_bins, ax=axes[1, 0])
# axes[1, 0].set_xlabel('X-dim1')
# axes[1, 0].grid(True)

# sns.histplot(data=comb_K_A_dim1, x='clusters_homo', color=color_homo, label=label_homo, bins=n_bins, ax=axes[1, 1])
# sns.histplot(data=comb_K_A_dim1, x='clusters_hetero', color=color_hetero, label=label_hetero, bins=n_bins, ax=axes[1, 1])
# axes[1, 1].set_xlabel('A-dim1')
# axes[1, 1].grid(True)

# sns.histplot(data=comb_K_B_dim1, x='clusters_homo', color=color_homo, label=label_homo, bins=n_bins, ax=axes[1, 2])
# sns.histplot(data=comb_K_B_dim1, x='clusters_hetero', color=color_hetero, label=label_hetero, bins=n_bins, ax=axes[1, 2])
# axes[1, 2].set_xlabel('B-dim1')
# axes[1, 2].grid(True)

# # --- Single legend for the whole figure ---
# handles, labels = axes[0, 0].get_legend_handles_labels()
# fig.legend(handles, labels, loc='upper center', ncol=2, bbox_to_anchor=(0.5, 1.02))

# plt.savefig('/home/adminc/Documents/admin_cc3d/Figures/stats/combined_K/global_hist.png', dpi=150, bbox_inches='tight')
# plt.close()


# # Plot a grid of histograms for a subset of K values (every 100th)
# def plot_K_histograms(df, title, save_path, color_homo, color_hetero, label_homo, label_hetero, n_bins=30, step=100, ncols=5):
#     """
#     Plots a grid of histograms for each sampled K value in the dataframe.

#     Parameters
#     ----------
#     df          : dataframe with columns 'K', 'clusters_homo', 'clusters_hetero'
#     title       : figure title
#     save_path   : full path to save the figure (e.g. '.../my_plot.png')
#     step        : spacing between sampled K values (default: every 100th)
#     ncols       : number of columns in the grid (default: 5)
#     """
#     k_values = sorted(df['K'].unique())[::step]
#     n = len(k_values)
#     nrows = -(-n // ncols)

#     fig, axes = plt.subplots(nrows=nrows, ncols=ncols, figsize=(20, nrows * 3))
#     axes_flat = axes.flatten()

#     for ax, k in zip(axes_flat, k_values):
#         subset = df[df['K'] == k]
#         sns.histplot(data=subset, x='clusters_homo', color=color_homo, label=label_homo, bins=n_bins, ax=ax, alpha=1)
#         sns.histplot(data=subset, x='clusters_hetero', color=color_hetero, label=label_hetero, bins=n_bins, ax=ax, alpha=0.7)
#         ax.set_title(f'K = {k}')
#         ax.grid(True)
#         legend = ax.get_legend()
#         if legend is not None:
#             legend.remove()

#     for ax in axes_flat[len(k_values):]:
#         ax.set_visible(False)

#     handles, labels = axes_flat[0].get_legend_handles_labels()
#     fig.legend(handles, labels, loc='upper center', ncol=2, bbox_to_anchor=(0.5, 1.01))
#     fig.suptitle(title, fontsize=14, y=1.03)

#     plt.tight_layout()
#     plt.savefig(save_path, dpi=150, bbox_inches='tight')
#     plt.close()
#     print(f'Saved: {save_path}')

dataframes = {
    'X-dim0': comb_K_X_dim0,
    'X-dim1': comb_K_X_dim1,
    'A-dim0': comb_K_A_dim0,
    'A-dim1': comb_K_A_dim1,
    'B-dim0': comb_K_B_dim0,
    'B-dim1': comb_K_B_dim1,
}

# for name, df in dataframes.items():
#     plot_K_histograms(df, name, base_path + f'hist_{name}.png', color_homo, color_hetero, label_homo, label_hetero)


# # Data visualization: K vs clusters
# fig, axes = plt.subplots(nrows=2, ncols=3, figsize=(15, 10))

# # --- Row 0 ---
# sns.scatterplot(data=comb_K_X_dim0, x='K', y='clusters_homo', color=color_homo, alpha=1, s=15, label=label_homo, ax=axes[0, 0])
# sns.scatterplot(data=comb_K_X_dim0, x='K', y='clusters_hetero', color=color_hetero, alpha=1, s=15, label=label_hetero, ax=axes[0, 0])
# axes[0, 0].set_xlabel('X-dim0')
# axes[0, 0].grid(True)

# sns.scatterplot(data=comb_K_A_dim0, x='K', y='clusters_homo', color=color_homo, alpha=1, s=15, label=label_homo, ax=axes[0, 1])
# sns.scatterplot(data=comb_K_A_dim0, x='K', y='clusters_hetero', color=color_hetero, alpha=1, s=15, label=label_hetero, ax=axes[0, 1])
# axes[0, 1].set_xlabel('A-dim0')
# axes[0, 1].grid(True)

# sns.scatterplot(data=comb_K_B_dim0, x='K', y='clusters_homo', color=color_homo, alpha=1, s=15, label=label_homo, ax=axes[0, 2])
# sns.scatterplot(data=comb_K_B_dim0, x='K', y='clusters_hetero', color=color_hetero, alpha=1, s=15, label=label_hetero, ax=axes[0, 2])
# axes[0, 2].set_xlabel('B-dim0')
# axes[0, 2].grid(True)

# # --- Row 1 ---
# sns.scatterplot(data=comb_K_X_dim1, x='K', y='clusters_homo', color=color_homo, alpha=1, s=15, label=label_homo, ax=axes[1, 0])
# sns.scatterplot(data=comb_K_X_dim1, x='K', y='clusters_hetero', color=color_hetero, alpha=1, s=15, label=label_hetero, ax=axes[1, 0])
# axes[1, 0].set_xlabel('X-dim1')
# axes[1, 0].grid(True)

# sns.scatterplot(data=comb_K_A_dim1, x='K', y='clusters_homo', color=color_homo, alpha=1, s=15, label=label_homo, ax=axes[1, 1])
# sns.scatterplot(data=comb_K_A_dim1, x='K', y='clusters_hetero', color=color_hetero, alpha=1, s=15, label=label_hetero, ax=axes[1, 1])
# axes[1, 1].set_xlabel('A-dim1')
# axes[1, 1].grid(True)

# sns.scatterplot(data=comb_K_B_dim1, x='K', y='clusters_homo', color=color_homo, alpha=1, s=15, label=label_homo, ax=axes[1, 2])
# sns.scatterplot(data=comb_K_B_dim1, x='K', y='clusters_hetero', color=color_hetero, alpha=1, s=15, label=label_hetero, ax=axes[1, 2])
# axes[1, 2].set_xlabel('B-dim1')
# axes[1, 2].grid(True)

# # --- Single legend for the whole figure ---
# handles, labels = axes[0, 0].get_legend_handles_labels()
# fig.legend(handles, labels, loc='upper center', ncol=2, bbox_to_anchor=(0.5, 1.02))

# # --- Remove individual legends seaborn adds automatically ---
# for ax in axes.flat:
#     ax.get_legend().remove()

# plt.savefig('/home/adminc/Documents/admin_cc3d/Figures/stats/combined_K/global_scatter.png', dpi=150, bbox_inches='tight')
# plt.close()


# Mann Whitney tests
def mannwhitney_per_K(df, name):
    """
    Performs a Mann-Whitney U test for each unique K value.
    Returns a dataframe with the results.
    
    Parameters
    ----------
    df   : dataframe with columns 'K', 'clusters_homo', 'clusters_hetero'
    name : label for this dataframe (used in the output)
    """
    results = []

    for k in sorted(df['K'].unique()):
        subset = df[df['K'] == k]
        
        homo   = subset['clusters_homo']
        hetero = subset['clusters_hetero']
        
        stat, p_value = mannwhitneyu(x=homo, y=hetero, alternative='less')
        
        results.append({
            'dataset': name,
            'K':       k,
            'U_stat':  stat,
            'p_value': p_value
        })

    return pd.DataFrame(results)

# dataframes = {
#     'X-dim0': comb_K_X_dim0,
#     'X-dim1': comb_K_X_dim1,
#     'A-dim0': comb_K_A_dim0,
#     'A-dim1': comb_K_A_dim1,
#     'B-dim0': comb_K_B_dim0,
#     'B-dim1': comb_K_B_dim1,
# }

all_results = []
for name, df in dataframes.items():
    result_df = mannwhitney_per_K(df, name)
    all_results.append(result_df)

mw_results_combined_K = pd.concat(all_results, ignore_index=True)
mw_results_combined_K.to_csv(base_path + 'mw_combined_K.csv')