import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import mannwhitneyu


# =============================================================================
# CONFIG
# =============================================================================

# ---- Paths ----
INPUT_CSV = Path('/home/adminc/Documents/admin_cc3d/Output/tda_heritability/5x5x5/matrix_distances.csv')
OUT_DIR = Path('/home/adminc/Documents/admin_cc3d/Figures/stats/6_heritability_distances/5x5x5/')
BOXPLOT_DIR = OUT_DIR / 'boxplots'
HEATMAP_DIR = OUT_DIR / 'heatmaps'
HIST_DIR = OUT_DIR / 'hist_hetero_reps'
MW_RESULTS_CSV = OUT_DIR / 'mw_results.csv'

# ---- Which sections to run ----
RUN_BOXPLOTS = True
RUN_MANNWHITNEY = True      # also makes the p-value heatmaps (one per comparison)
RUN_HISTOGRAMS = True

# ---- Column names in matrix_distances.csv ----
COL_ADH = 'adh_comb'
COL_MORPHO = 'morphospace_type'     # 'homo' / 'hetero'
COL_REP = 'morphospace_rep'         # hetero replicate id0 ... id9 (empty for homo)
COL_COMPARISON = 'cohort-comparison'  # parent-parent / parent-f1 / f1-f1
COL_CELLTYPE = 'celltype'
COL_DIM = 'dimension'
COL_DIST = 'distance'

# Column used to label each hetero replicate (the 'sim' = rowXXXX folder name without
# prefix, i.e. the 10 floats). None -> falls back to COL_REP.
REP_LABEL_COL = 'sim'

# ---- Category values / orders ----
MORPHO_HOMO = 'homo'
MORPHO_HETERO = 'hetero'
COMPARISONS = ['parent-parent', 'parent-f1', 'f1-f1']
CELLTYPE_ORDER = ['X', 'A', 'B']
DIM_ORDER = ['dim0', 'dim1']
CTDIM_ORDER = [f'{c}-{d}' for c in CELLTYPE_ORDER for d in DIM_ORDER]
COL_CTDIM = 'celltype-dimension'    # temporary column built per adh_comb

# ---- Colors ----
MORPHO_PALETTE = {MORPHO_HOMO: 'dodgerblue', MORPHO_HETERO: 'limegreen'}
COMPARISON_COLORS = {'parent-parent': 'tab:blue', 'parent-f1': 'tab:orange', 'f1-f1': 'tab:green'}

# ---- Boxplots ----
BOX_FIGSIZE = (18, 6)
BOX_FLIERSIZE = 1

# ---- p-value heatmaps: rows = adh_comb, cols = celltype-dimension; one per comparison ----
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
PROB_CBAR_LABEL = 'P(homo < hetero)'

# ---- Histograms (hetero reps) ----
# One figure per adh_comb x celltype-dimension; 10 stacked panels (one per rep),
# shared x axis, the 3 comparisons overlaid as step histograms.
HIST_CTDIMS = None          # None = all of CTDIM_ORDER, or e.g. ['X-dim0', 'X-dim1']
HIST_BINS = 60
HIST_PANEL_HEIGHT = 1.3
HIST_WIDTH = 9
HIST_DPI = 120
HIST_LABEL_FONTSIZE = 6


# =============================================================================
# LOAD
# =============================================================================

def significance_category(p):
    if p <= 0.01:
        return PVAL_HUE_ORDER[0]
    elif p <= 0.05:
        return PVAL_HUE_ORDER[1]
    return PVAL_HUE_ORDER[2]


def adh_sort_key(adh):
    # '100_100_25' -> (100, 100, 25): numeric order instead of alphabetical
    return tuple(int(v) for v in adh.split('_'))


def format_pval_tick(p):
    return '1' if p == 1.0 else f'{p:g}'


def load_distances():
    needed = [COL_ADH, COL_MORPHO, COL_REP, COL_COMPARISON, COL_CELLTYPE, COL_DIM, COL_DIST]
    if REP_LABEL_COL is not None and RUN_HISTOGRAMS:
        needed.append(REP_LABEL_COL)

    header = pd.read_csv(INPUT_CSV, nrows=0).columns.tolist()
    missing = [c for c in needed if c not in header]
    if missing:
        raise KeyError(f'Columns not found in CSV: {missing}. Available: {header}')

    # categoricals + float32 keep ~164M rows manageable in memory
    dtypes = {c: 'category' for c in needed if c != COL_DIST}
    dtypes[COL_DIST] = 'float32'

    print(f'Reading {INPUT_CSV} ...')
    df = pd.read_csv(INPUT_CSV, usecols=needed, dtype=dtypes)
    print(f'Loaded {len(df):,} rows')

    found = set(df[COL_COMPARISON].cat.categories)
    if found != set(COMPARISONS):
        print(f'[WARNING] comparison values in CSV: {sorted(found)} (expected {COMPARISONS})')
    return df


# =============================================================================
# BOXPLOTS
# =============================================================================

def plot_boxplots(adh, sub):
    fig, axes = plt.subplots(1, len(COMPARISONS), figsize=BOX_FIGSIZE, sharey=True)

    for i, (ax, comp) in enumerate(zip(axes, COMPARISONS)):
        d = sub[sub[COL_COMPARISON] == comp]
        sns.boxplot(data=d, x=COL_CTDIM, y=COL_DIST, hue=COL_MORPHO,
                    order=CTDIM_ORDER,
                    hue_order=[MORPHO_HOMO, MORPHO_HETERO],
                    palette=MORPHO_PALETTE,
                    fliersize=BOX_FLIERSIZE, ax=ax)
        ax.set_title(comp)
        ax.set_xlabel('')
        if i > 0 and ax.get_legend() is not None:
            ax.get_legend().remove()

    fig.suptitle(adh, fontsize=14, fontweight='bold')
    fig.tight_layout()
    fig.savefig(BOXPLOT_DIR / f'boxplot_{adh}.png', bbox_inches='tight')
    plt.close(fig)
    print(f'Saved: boxplot_{adh}.png')


# =============================================================================
# MANN-WHITNEY (homo < hetero)
# =============================================================================

def run_mannwhitney(adh, sub):
    """For one adh_comb: homo < hetero within each celltype-dimension x comparison."""
    arrays = {k: g[COL_DIST].to_numpy(dtype=np.float64)
              for k, g in sub.groupby([COL_CTDIM, COL_COMPARISON, COL_MORPHO], observed=True)}

    rows = []
    for ctdim in CTDIM_ORDER:
        for comp in COMPARISONS:
            homo = arrays.get((ctdim, comp, MORPHO_HOMO))
            hetero = arrays.get((ctdim, comp, MORPHO_HETERO))
            if homo is None or hetero is None or len(homo) == 0 or len(hetero) == 0:
                print(f'[WARNING] {adh} {ctdim} {comp}: missing homo or hetero data, skipped')
                continue

            stat, p_value = mannwhitneyu(x=homo, y=hetero, alternative='less')
            rows.append({
                'adh_comb': adh,
                'celltype-dim': ctdim,
                'cohort-comparison': comp,
                'test': f'homo < hetero ({comp})',
                'n_homo': len(homo),
                'n_hetero': len(hetero),
                'U_stat': stat,
                'prob_x_lt_y': 1 - stat / (len(homo) * len(hetero)),
                'p_value': p_value,
            })
    return rows


def plot_heatmaps(mw_df):
    """One p-value heatmap per comparison (homo < hetero)."""
    res = mw_df.copy()
    adh_order = sorted(res['adh_comb'].unique(), key=adh_sort_key)

    # p-values on a log10 scale; clipped to [PVAL_FLOOR, 1] only for plotting
    log_lo, log_hi = np.log10(PVAL_FLOOR), 0.0
    res['log_p'] = np.log10(res['p_value'].clip(lower=PVAL_FLOOR, upper=1.0))

    # continuous colormap: node positions = log10(p) of each node rescaled to [0, 1]
    pval_cmap = LinearSegmentedColormap.from_list(
        'pval_cmap',
        [((np.log10(p) - log_lo) / (log_hi - log_lo), color) for p, color in PVAL_CMAP_NODES])

    for comp in COMPARISONS:
        sub = res[res[COL_COMPARISON] == comp]
        if sub.empty:
            continue

        # --- p-value heatmap (continuous, log10 scale) ---
        piv = (sub.pivot(index='adh_comb', columns='celltype-dim', values='log_p')
                  .reindex(index=adh_order, columns=CTDIM_ORDER))
        fig, ax = plt.subplots(figsize=HEATMAP_FIGSIZE)
        sns.heatmap(piv, ax=ax, cmap=pval_cmap, vmin=log_lo, vmax=log_hi,
                    cbar_kws={'label': PVAL_CBAR_LABEL, 'shrink': HEATMAP_CBAR_SHRINK},
                    linewidths=HEATMAP_LINEWIDTH, linecolor=HEATMAP_LINECOLOR)
        cbar = ax.collections[0].colorbar
        cbar.set_ticks([np.log10(p) for p in PVAL_CBAR_TICKS])
        cbar.set_ticklabels([format_pval_tick(p) for p in PVAL_CBAR_TICKS])
        ax.set_title(f'p-value: homo < hetero ({comp})', fontsize=14, fontweight='bold')
        ax.set_xlabel('')
        ax.set_ylabel('adh_comb')
        ax.tick_params(axis='y', labelsize=HEATMAP_YTICK_FONTSIZE)
        ax.tick_params(axis='x', labelsize=HEATMAP_XTICK_FONTSIZE)
        fig.tight_layout()
        fig.savefig(HEATMAP_DIR / f'heatmap_pval_{comp}.png', dpi=HEATMAP_DPI, bbox_inches='tight')
        plt.close(fig)
        print(f'Saved: heatmap_pval_{comp}.png')

        # --- prob_x_lt_y heatmap (continuous, centered at 0.5) ---
        piv = (sub.pivot(index='adh_comb', columns='celltype-dim', values='prob_x_lt_y')
                  .reindex(index=adh_order, columns=CTDIM_ORDER))
        fig, ax = plt.subplots(figsize=HEATMAP_FIGSIZE)
        sns.heatmap(piv, ax=ax, cmap=PROB_CMAP, vmin=PROB_VMIN, vmax=PROB_VMAX, center=PROB_CENTER,
                    cbar_kws={'label': PROB_CBAR_LABEL, 'shrink': HEATMAP_CBAR_SHRINK},
                    linewidths=HEATMAP_LINEWIDTH, linecolor=HEATMAP_LINECOLOR)
        ax.set_title(f'P(homo < hetero): {comp}', fontsize=14, fontweight='bold')
        ax.set_xlabel('')
        ax.set_ylabel('adh_comb')
        ax.tick_params(axis='y', labelsize=HEATMAP_YTICK_FONTSIZE)
        ax.tick_params(axis='x', labelsize=HEATMAP_XTICK_FONTSIZE)
        fig.tight_layout()
        fig.savefig(HEATMAP_DIR / f'heatmap_prob_{comp}.png', dpi=HEATMAP_DPI, bbox_inches='tight')
        plt.close(fig)
        print(f'Saved: heatmap_prob_{comp}.png')


# =============================================================================
# HISTOGRAMS PER HETERO REP
# =============================================================================

def rep_sort_key(rep):
    # numeric order when reps are numbers (1, 2, ..., 10), otherwise alphabetical
    try:
        return (0, float(rep), '')
    except (TypeError, ValueError):
        return (1, 0.0, str(rep))


def plot_hetero_rep_histograms(adh, sub):
    hetero = sub[sub[COL_MORPHO] == MORPHO_HETERO]
    if hetero.empty:
        print(f'[WARNING] {adh}: no hetero rows, histograms skipped')
        return

    label_col = REP_LABEL_COL if REP_LABEL_COL is not None else COL_REP
    rep_labels = (hetero.groupby(COL_REP, observed=True)[label_col]
                  .first().astype(str).to_dict())

    ctdims = HIST_CTDIMS if HIST_CTDIMS is not None else CTDIM_ORDER
    for ctdim in ctdims:
        d = hetero[hetero[COL_CTDIM] == ctdim]
        if d.empty:
            continue

        # same bins and same x range in every panel
        bins = np.linspace(d[COL_DIST].min(), d[COL_DIST].max(), HIST_BINS + 1)
        reps = sorted(d.groupby(COL_REP, observed=True).groups.keys(), key=rep_sort_key)

        fig, axes = plt.subplots(len(reps), 1, sharex=True,
                                 figsize=(HIST_WIDTH, HIST_PANEL_HEIGHT * len(reps) + 1.5))
        axes = np.atleast_1d(axes)

        for ax, rep in zip(axes, reps):
            dr = d[d[COL_REP] == rep]
            for comp in COMPARISONS:
                vals = dr.loc[dr[COL_COMPARISON] == comp, COL_DIST].to_numpy()
                if len(vals) == 0:
                    continue
                ax.hist(vals, bins=bins, density=True, histtype='step',
                        color=COMPARISON_COLORS[comp], label=comp, linewidth=1.2)
            # sim label (10 floats) is long: print it inside the panel instead of as y label
            ax.text(0.01, 0.95, rep_labels[rep], transform=ax.transAxes,
                    ha='left', va='top', fontsize=HIST_LABEL_FONTSIZE)
            ax.tick_params(axis='y', labelsize=6)

        axes[0].legend(fontsize='xx-small', loc='upper right')
        axes[-1].set_xlabel(f'{COL_DIST} ({ctdim})')
        fig.suptitle(f'{adh} - {ctdim} (hetero reps)', fontsize=12, fontweight='bold')
        fig.tight_layout()
        fig.savefig(HIST_DIR / f'hist_{adh}_{ctdim}.png', dpi=HIST_DPI, bbox_inches='tight')
        plt.close(fig)
    print(f'Saved: histograms for {adh}')


# =============================================================================
# MAIN
# =============================================================================

def main():
    for d in (OUT_DIR, BOXPLOT_DIR, HEATMAP_DIR, HIST_DIR):
        d.mkdir(parents=True, exist_ok=True)

    df = load_distances()
    print(f'adh_comb: {df[COL_ADH].nunique()} | morphospace_type: {list(df[COL_MORPHO].cat.categories)}')

    # NOTE: df.groupby() would sort/copy the whole 164M-row frame (out of memory).
    # Instead, locate each adh_comb's rows from the integer category codes and copy
    # only that slice (~1.3M rows) at a time.
    adh_codes = df[COL_ADH].cat.codes.to_numpy()

    results = []
    for code, adh in enumerate(df[COL_ADH].cat.categories):
        sub = df.iloc[np.flatnonzero(adh_codes == code)].copy()
        if sub.empty:
            continue
        sub[COL_CTDIM] = pd.Categorical(
            sub[COL_CELLTYPE].astype(str) + '-' + sub[COL_DIM].astype(str),
            categories=CTDIM_ORDER)

        if RUN_BOXPLOTS:
            plot_boxplots(adh, sub)
        if RUN_MANNWHITNEY:
            results.extend(run_mannwhitney(adh, sub))
        if RUN_HISTOGRAMS:
            plot_hetero_rep_histograms(adh, sub)

    if RUN_MANNWHITNEY:
        mw_df = pd.DataFrame(results)
        mw_df['significance'] = mw_df['p_value'].apply(significance_category)
        mw_df.to_csv(MW_RESULTS_CSV, index=False)
        print(mw_df.head())
        print(f'Saved: {MW_RESULTS_CSV}')

        plot_heatmaps(mw_df)


if __name__ == '__main__':
    main()
