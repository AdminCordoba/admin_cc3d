import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import mannwhitneyu

# ======================================================
# CONFIG
# ======================================================
DISTANCES_CSV = '/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/5x5x5/matrix_distances.csv'
OUT_DIR = '/home/adminc/Documents/admin_cc3d/Figures/stats/4_samemean_distances/5x5x5/'
MW_RESULTS_CSV = OUT_DIR + 'mw_results.csv'

# Data
USE_COLS = ['adh_comb', 'celltype', 'comparison', 'dimension', 'distance']
CAT_COLS = ['adh_comb', 'celltype', 'comparison', 'dimension']
CELLTYPE_ORDER = ['X', 'A', 'B']
DIMENSION_ORDER = ['h0', 'h1']
CTDIM_ORDER = [f'{c}-{d}' for c in CELLTYPE_ORDER for d in DIMENSION_ORDER]

# Mann-Whitney: (x, y) -> H1: x < y
TESTS = [('homo-homo', 'hetero-hetero'),
         ('homo-homo', 'homo-hetero')]
ALTERNATIVE = 'less'

# Boxplots
BOX_HUE_ORDER = ['homo-homo', 'hetero-hetero', 'homo-hetero']
BOX_PALETTE = {'hetero-hetero': 'limegreen', 'homo-homo': 'dodgerblue', 'homo-hetero': 'tomato'}
BOX_FIGSIZE = (12, 6)
BOX_FLIERSIZE = 1

# Heatmaps (common)
HEATMAP_FIGSIZE = (7, 30)       # 125 rows -> tall figure
HEATMAP_DPI = 150
HEATMAP_YTICK_FONTSIZE = 6
HEATMAP_XTICK_FONTSIZE = 10
HEATMAP_LINEWIDTH = 0.2
HEATMAP_LINECOLOR = 'white'
HEATMAP_CBAR_SHRINK = 0.3

# Significance categories (only for the 'significance' column in the CSV)
PVAL_HUE_ORDER = ['≤ 0.01', '0.01 < p ≤ 0.05', '> 0.05']

# Heatmaps: p-values (continuous, log10 scale)
PVAL_FLOOR = 1e-10   # lower limit of the color scale; smaller p-values saturate to red
# (p-value, color) nodes of the gradient
PVAL_CMAP_NODES = [(PVAL_FLOOR, 'red'),
                   (0.01,       'orange'),
                   (0.05,       'yellow'),
                   (1.0,        'steelblue')]
PVAL_CBAR_TICKS = [1e-10, 1e-8, 1e-6, 1e-4, 0.01, 0.05, 1.0]
PVAL_CBAR_LABEL = 'p-value (log scale)'

# Heatmaps: prob_x_lt_y (continuous, diverging around 0.5 = no effect)
PROB_CMAP = 'RdBu_r'
PROB_VMIN = 0.0
PROB_VMAX = 1.0
PROB_CENTER = 0.5
PROB_CBAR_LABEL = 'P(x < y)'
# ======================================================


def assign_category(p):
    if p <= 0.01:
        return PVAL_HUE_ORDER[0]
    elif p <= 0.05:
        return PVAL_HUE_ORDER[1]
    return PVAL_HUE_ORDER[2]


def adh_sort_key(adh):
    # '100_100_25' -> (100, 100, 25): numeric order instead of alphabetical
    return tuple(int(v) for v in adh.split('_'))


def test_label(a, b):
    return f'{a} < {b}'


def test_slug(a, b):
    return f'{a}_lt_{b}'


def format_pval_tick(p):
    return '1' if p == 1.0 else f'{p:g}'


#######################################################
######## Evaluation of morphogenetic potential ########
#######################################################

#### Statistical test for same_mean matrix distances ####
# sim1/sim2 are not loaded (long strings, not used here)
distances_df = pd.read_csv(DISTANCES_CSV, usecols=USE_COLS,
                           dtype={c: 'category' for c in CAT_COLS})

## Boxplots ##
# 1 figure per adh_comb, x = celltype-dimension, y = distance, hue = comparison
for adh, subset in distances_df.groupby('adh_comb', observed=True):
    subset = subset.copy()
    # built per adh_comb (~120k rows) instead of on all 14.9M rows
    subset['celltype-dimension'] = (subset['celltype'].astype(str) + '-'
                                    + subset['dimension'].astype(str))

    plt.figure(figsize=BOX_FIGSIZE)
    sns.boxplot(data=subset, x='celltype-dimension', y='distance', hue='comparison',
                order=CTDIM_ORDER, hue_order=BOX_HUE_ORDER,
                palette=BOX_PALETTE, fliersize=BOX_FLIERSIZE)
    plt.title(adh)
    plt.tight_layout()
    plt.savefig(OUT_DIR + f'boxplot_{adh}.png', bbox_inches='tight')
    plt.close()
    print(f'Saved: boxplot_{adh}.png')


## Mann Whitney tests ##
# at each adh_comb, then at each celltype-dimension (X-h0, X-h1, A-h0, ...)
results = []

for (adh, ct, dim), g in distances_df.groupby(['adh_comb', 'celltype', 'dimension'], observed=True):
    groups = {c: v['distance'].to_numpy()
              for c, v in g.groupby('comparison', observed=True)}

    for a, b in TESTS:
        x, y = groups[a], groups[b]
        stat, p_value = mannwhitneyu(x=x, y=y, alternative=ALTERNATIVE)
        results.append({
            'adh_comb': adh,
            'celltype-dim': f'{ct}-{dim}',
            'test': test_label(a, b),
            'n_x': len(x),
            'n_y': len(y),
            'U_stat': stat,
            'prob_x_lt_y': 1 - stat / (len(x) * len(y)),  # P(x < y); 0.5 = no effect
            'p_value': p_value
        })

mw_results_samemean_distances = pd.DataFrame(results)
mw_results_samemean_distances['significance'] = mw_results_samemean_distances['p_value'].apply(assign_category)
mw_results_samemean_distances.to_csv(MW_RESULTS_CSV, index=False)
print(mw_results_samemean_distances.head())


## Heatmaps ##
# rows = adh_comb (125), columns = celltype-dimension (6), one heatmap per test
res = mw_results_samemean_distances.copy()
adh_order = sorted(res['adh_comb'].unique(), key=adh_sort_key)

# p-values on a log10 scale; clipped to [PVAL_FLOOR, 1] only for plotting (CSV keeps raw p_value)
LOG_LO, LOG_HI = np.log10(PVAL_FLOOR), 0.0
res['log_p'] = np.log10(res['p_value'].clip(lower=PVAL_FLOOR, upper=1.0))

# continuous colormap: node positions are the log10(p) of each node rescaled to [0, 1]
pval_cmap = LinearSegmentedColormap.from_list(
    'pval_cmap',
    [((np.log10(p) - LOG_LO) / (LOG_HI - LOG_LO), color) for p, color in PVAL_CMAP_NODES])

for a, b in TESTS:
    sub = res[res['test'] == test_label(a, b)]

    # --- p-value heatmap (continuous, log10 scale) ---
    piv = (sub.pivot(index='adh_comb', columns='celltype-dim', values='log_p')
              .reindex(index=adh_order, columns=CTDIM_ORDER))

    fig, ax = plt.subplots(figsize=HEATMAP_FIGSIZE)
    sns.heatmap(piv, ax=ax, cmap=pval_cmap, vmin=LOG_LO, vmax=LOG_HI,
                cbar_kws={'label': PVAL_CBAR_LABEL, 'shrink': HEATMAP_CBAR_SHRINK},
                linewidths=HEATMAP_LINEWIDTH, linecolor=HEATMAP_LINECOLOR)
    cbar = ax.collections[0].colorbar
    cbar.set_ticks([np.log10(p) for p in PVAL_CBAR_TICKS])
    cbar.set_ticklabels([format_pval_tick(p) for p in PVAL_CBAR_TICKS])
    ax.set_title(f'p-value: {test_label(a, b)}', fontsize=14, fontweight='bold')
    ax.set_xlabel('')
    ax.set_ylabel('adh_comb')
    ax.tick_params(axis='y', labelsize=HEATMAP_YTICK_FONTSIZE)
    ax.tick_params(axis='x', labelsize=HEATMAP_XTICK_FONTSIZE)
    plt.tight_layout()
    plt.savefig(OUT_DIR + f'heatmap_pval_{test_slug(a, b)}.png', dpi=HEATMAP_DPI, bbox_inches='tight')
    plt.close()
    print(f'Saved: heatmap_pval_{test_slug(a, b)}.png')

    # --- prob_x_lt_y heatmap (continuous, centered at 0.5) ---
    piv = (sub.pivot(index='adh_comb', columns='celltype-dim', values='prob_x_lt_y')
              .reindex(index=adh_order, columns=CTDIM_ORDER))

    fig, ax = plt.subplots(figsize=HEATMAP_FIGSIZE)
    sns.heatmap(piv, ax=ax, cmap=PROB_CMAP, vmin=PROB_VMIN, vmax=PROB_VMAX, center=PROB_CENTER,
                cbar_kws={'label': PROB_CBAR_LABEL, 'shrink': HEATMAP_CBAR_SHRINK},
                linewidths=HEATMAP_LINEWIDTH, linecolor=HEATMAP_LINECOLOR)
    ax.set_title(f'P(x < y): {test_label(a, b)}', fontsize=14, fontweight='bold')
    ax.set_xlabel('')
    ax.set_ylabel('adh_comb')
    ax.tick_params(axis='y', labelsize=HEATMAP_YTICK_FONTSIZE)
    ax.tick_params(axis='x', labelsize=HEATMAP_XTICK_FONTSIZE)
    plt.tight_layout()
    plt.savefig(OUT_DIR + f'heatmap_prob_{test_slug(a, b)}.png', dpi=HEATMAP_DPI, bbox_inches='tight')
    plt.close()
    print(f'Saved: heatmap_prob_{test_slug(a, b)}.png')
