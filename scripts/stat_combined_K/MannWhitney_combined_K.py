import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import mannwhitneyu
import matplotlib.ticker as ticker
import matplotlib.colors as mcolors
import numpy as np

# Evaluation of morphogenetic potential

# Mann Whitney test for Overall morphospaces comparison - Combined-K dataset ####

combined_K = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/combined_K/combined_K.csv')
print(combined_K.head())
print(combined_K.shape)
print(combined_K['celltype'].unique())
print(combined_K['dim'].unique())
print(combined_K['linkage'].unique())
print(combined_K['K'].dtype)
print(combined_K['K'].unique())
print(combined_K.isna().any().any())

## Split dataframe by combinations of data (X-dim0, X-dim1, A-dim0, A-dim1, B-dim0, B-dim1)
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

dataframes = {
    'X-dim0': comb_K_X_dim0,
    'X-dim1': comb_K_X_dim1,
    'A-dim0': comb_K_A_dim0,
    'A-dim1': comb_K_A_dim1,
    'B-dim0': comb_K_B_dim0,
    'B-dim1': comb_K_B_dim1
}

## Figure configurations
base_path = '/home/adminc/Documents/admin_cc3d/Figures/stats/1_combined_K/'

FIGSIZE = (12, 7)
DPI = 300

COLOR_HOMO = 'dodgerblue'
COLOR_HETERO = 'limegreen'

LABEL_HOMO = 'Number of clusters in homogeneous morphospaces'
LABEL_HETERO = 'Number of clusters in heterogeneous morphospaces'

MARKER_SIZE = 22
MARKER_ALPHA = 1
EDGE_DARKEN = 1.0        # 1.0 = same as fill, lower = darker edge
MARKER_EDGE_WIDTH = 0.01

XLABEL = 'Bifurcation points'
YLABEL = 'Number of clusters'
TITLE_FONTSIZE = 12
LABEL_FONTSIZE = 12


'''
## Global histograms
def plot_global_histograms(dfs, title, save_path, color_homo, color_hetero, label_homo, label_hetero, n_bins=30):
    fig, axes = plt.subplots(nrows=2, ncols=3, figsize=(15, 10))
    axes_flat = axes.ravel('F')

    for ax, (name, df) in zip(axes_flat, dfs.items()):
        sns.histplot(data=df, x='clusters_homo', color=color_homo, label=label_homo, bins=n_bins, ax=ax)
        sns.histplot(data=df, x='clusters_hetero', color=color_hetero, label=label_hetero, bins=n_bins, ax=ax)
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
    save_path=base_path + 'global_hist.png',
    color_homo=color_homo,
    color_hetero=color_hetero,
    label_homo=label_homo,
    label_hetero=label_hetero
)


## Plot a grid of histograms for a subset of K values (every 100th)
def plot_K_histograms(df, title, save_path, color_homo, color_hetero, label_homo, label_hetero, n_bins=30, step=100, ncols=4):
    k_values = sorted(df['K'].unique())[::step]
    nrows = -(-(len(k_values)) // ncols)
    fig, axes = plt.subplots(nrows=nrows, ncols=ncols, figsize=(20, nrows * 3))
    axes_flat = axes.flatten()

    for ax, k in zip(axes_flat, k_values):
        subset = df[df['K'] == k]
        sns.histplot(data=subset, x='clusters_homo', color=color_homo, label=label_homo, bins=n_bins, ax=ax, alpha=1)
        sns.histplot(data=subset, x='clusters_hetero', color=color_hetero, label=label_hetero, bins=n_bins, ax=ax, alpha=0.7)
        ax.set_title(f'K = {k}')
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
'''


## Scatterplots K vs clusters
def darken(color, factor=EDGE_DARKEN):
    """Return a darker shade of `color` by scaling its RGB channels."""
    r, g, b = mcolors.to_rgb(color)
    return (r * factor, g * factor, b * factor)

def draw_Kvsclusters_panel(ax, df, title, color_homo, color_hetero, label_homo, label_hetero):
    """Draw one K vs clusters panel on the given `ax`."""
    for col, color, label in [('clusters_homo', color_homo, label_homo),
                              ('clusters_hetero', color_hetero, label_hetero)]:
        ax.scatter(df['K'], df[col], color=color, label=label,
                   s=MARKER_SIZE, alpha=MARKER_ALPHA,
                   edgecolor=darken(color), linewidth=MARKER_EDGE_WIDTH)
    ax.set_title(title, fontsize=TITLE_FONTSIZE)
    ax.grid(False)

def plot_Kvsclusters(dfs, title, save_path, color_homo, color_hetero, label_homo, label_hetero):
    fig, axes = plt.subplots(nrows=2, ncols=3, figsize=FIGSIZE,
                             sharex=True, sharey=True, constrained_layout=True)
    axes_flat = axes.ravel('F')

    for ax, (name, df) in zip(axes_flat, dfs.items()):
        draw_Kvsclusters_panel(ax, df, name, color_homo, color_hetero, label_homo, label_hetero)

    axes[1, 1].set_xlabel(XLABEL, fontsize=LABEL_FONTSIZE)
    fig.supylabel(YLABEL, fontsize=LABEL_FONTSIZE)
    fig.suptitle(title)

    handles, labels = axes_flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='outside lower center', ncol=2, frameon=False)

    fig.savefig(save_path, dpi=DPI, bbox_inches='tight')
    plt.close(fig)
    print(f'Saved: {save_path}')

plot_Kvsclusters(
    dfs=dataframes,
    title='Number of clusters along bifurcation points',
    save_path=base_path + 'global_scatter.png',
    color_homo=COLOR_HOMO,
    color_hetero=COLOR_HETERO,
    label_homo=LABEL_HOMO,
    label_hetero=LABEL_HETERO
)


## Scatterplots ratios heterogeneous/homogeneous
COLOR_RATIO = 'darkorange'

SHOW_REFERENCE_LINE = True  # horizontal line at ratio = 1 (hetero == homo)
REFERENCE_LINE_COLOR = 'gray'
REFERENCE_LINE_STYLE = '--'
REFERENCE_LINE_WIDTH = 0.8

XLABEL = 'Bifurcation points'
YLABEL = 'Ratio'
TITLE = 'Heterogeneous/Homogeneous cluster ratio along bifurcation points'
TITLE_FONTSIZE = 12
LABEL_FONTSIZE = 12

def darken(color, factor=EDGE_DARKEN):
    """Return a darker shade of `color` by scaling its RGB channels."""
    r, g, b = mcolors.to_rgb(color)
    return (r * factor, g * factor, b * factor)

def compute_ratio(df):
    """hetero/homo quotient. Rows where clusters_homo == 0 become NaN (not plotted)."""
    return df['clusters_hetero'] / df['clusters_homo'].replace(0, np.nan)

def draw_ratio_panel(ax, df, title):
    """Draw one K vs hetero/homo panel on the given `ax`."""
    ax.scatter(df['K'], compute_ratio(df), color=COLOR_RATIO,
               s=MARKER_SIZE, alpha=MARKER_ALPHA,
               edgecolor=darken(COLOR_RATIO), linewidth=MARKER_EDGE_WIDTH)
    if SHOW_REFERENCE_LINE:
        ax.axhline(1, color=REFERENCE_LINE_COLOR, linestyle=REFERENCE_LINE_STYLE,
                   linewidth=REFERENCE_LINE_WIDTH, zorder=0)
    ax.set_title(title, fontsize=TITLE_FONTSIZE)
    ax.grid(False)

def plot_ratio(dfs, title):
    fig, axes = plt.subplots(nrows=2, ncols=3, figsize=FIGSIZE,
                             sharex=True, sharey=True, constrained_layout=True)
    axes_flat = axes.ravel('F')

    for ax, (name, df) in zip(axes_flat, dfs.items()):
        draw_ratio_panel(ax, df, name)

    fig.supxlabel(XLABEL, fontsize=LABEL_FONTSIZE)
    fig.supylabel(YLABEL, fontsize=LABEL_FONTSIZE)
    fig.suptitle(title)

    fig.savefig(base_path + 'global_scatter_ratio.png', dpi=DPI, bbox_inches='tight')
    plt.close(fig)
    print(f'Saved: {base_path + "global_scatter_ratio.png"}')

plot_ratio(dfs=dataframes, title=TITLE)


'''
## Mann Whitney tests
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

alldfs_results = []
for name, df in dataframes.items():
    result = mannwhitney_per_K(df, name)
    alldfs_results.append(result)

mw_results_combined_K = pd.concat(alldfs_results, ignore_index=True)
mw_results_combined_K.to_csv(base_path + 'mw_combined_K.csv')

mw_results_combined_K = pd.read_csv('/home/adminc/Documents/admin_cc3d/Figures/stats/combined_K/mw_combined_K.csv', index_col=0)
print(mw_results_combined_K.head())
base_path = '/home/adminc/Documents/admin_cc3d/Figures/stats/combined_K/'

def assign_category(p):
    if p <= 0.01:
        return '≤ 0.01'
    elif p <= 0.05:
        return '0.01 < p ≤ 0.05'
    else:
        return '> 0.05'

mw_results_combined_K['significance'] = mw_results_combined_K['p_value'].apply(assign_category)

# Plot Mann Whitney p-values
mw_combK_Xdim0 = mw_results_combined_K[mw_results_combined_K['dataset'] == 'X-dim0']
mw_combK_Xdim1 = mw_results_combined_K[mw_results_combined_K['dataset'] == 'X-dim1']
mw_combK_Adim0 = mw_results_combined_K[mw_results_combined_K['dataset'] == 'A-dim0']
mw_combK_Adim1 = mw_results_combined_K[mw_results_combined_K['dataset'] == 'A-dim1']
mw_combK_Bdim0 = mw_results_combined_K[mw_results_combined_K['dataset'] == 'B-dim0']
mw_combK_Bdim1 = mw_results_combined_K[mw_results_combined_K['dataset'] == 'B-dim1']

pvals_dfs = {
    'X-dim0': mw_combK_Xdim0,
    'X-dim1': mw_combK_Xdim1,
    'A-dim0': mw_combK_Adim0,
    'A-dim1': mw_combK_Adim1,
    'B-dim0': mw_combK_Bdim0,
    'B-dim1': mw_combK_Bdim1
}

pval_palette = {
    '≤ 0.01':          'red',
    '0.01 < p ≤ 0.05': 'orange',
    '> 0.05':          'steelblue'
}

def plot_pvals(dfs):
    for name, df in dfs.items():
        fig, ax = plt.subplots(figsize=(8, 6))
        sns.scatterplot(data=df, x='K', y='p_value',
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
        plt.savefig(base_path + f'pval_{name}.png', dpi=150, bbox_inches='tight')
        plt.close()
        print(f'Saved: pval_{name}.png')

plot_pvals(dfs = pvals_dfs)
'''