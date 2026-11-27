"""
Supplementary figures: overall morphospace comparison (homogeneous vs heterogeneous).

One figure per analysis and linkage method (3 analyses x 4 linkages = 12 figures):
    combined_K      : 6 rows x 3 columns
                      (number of clusters | hetero/homo cluster ratio | Mann-Whitney p-values)
                      along bifurcation points K.
    separate_linkD  : 6 rows x 2 columns (number of clusters | p-values) along linkage distance.
    separate_normD  : 6 rows x 2 columns (number of clusters | p-values) along normalized distance.
Rows: X-dim0, X-dim1, A-dim0, A-dim1, B-dim0, B-dim1.

Mann-Whitney p-values are read from the tables written by the analysis scripts
(stat_combined_K/MannWhitney_combined_K.py and
 stat_separate_linkageDistance/MannWhitney_separate_{linkD,normD}.py); run those first.

Run with the stats environment:
    /home/adminc/anaconda3/envs/stats_env/bin/python scripts/figures/suppl_overall_comparison.py
"""
from pathlib import Path

import numpy as np
import matplotlib as mpl
mpl.use('Agg')  # headless rendering
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import pandas as pd
import pyarrow.csv as pv
from matplotlib.lines import Line2D

# ===================== CONFIG =====================
ROOT = Path('/home/adminc/Documents/admin_cc3d')
OUT_DIR = ROOT / 'Figures/suppl_figures'
FORMATS = ['pdf']                  # e.g. ['pdf', 'png']
DPI = 300                          # resolution of the rasterized scatter points

LINKAGES = ['average', 'complete', 'single', 'ward']
ANALYSES = ['combined_K', 'separate_linkD', 'separate_normD']   # which figures to build

ROWS = [('X', 'dim0'), ('X', 'dim1'), ('A', 'dim0'), ('A', 'dim1'), ('B', 'dim0'), ('B', 'dim1')]
CELLTYPE_NAMES = {'X': 'Complete aggregate', 'A': 'A', 'B': 'B'}
CELLTYPE_SHORT = {'X': 'Complete aggr.', 'A': 'A', 'B': 'B'}   # used when the long name does not fit
DIM_NAMES = {'dim0': r'$H_0$', 'dim1': r'$H_1$'}

# --- inputs ---
COMBINED_K_CSV = ROOT / 'Output/tda_overallcomparison/combined_K/combined_K.csv'
SEPARATE_DIR = ROOT / 'Output/tda_overallcomparison/separate_distance'   # <linkage>/<ct>-<dim>_<suffix>.csv
MW_CSV = {
    'combined_K': ROOT / 'Figures/stats/1_combined_K/mw_combined_K_all_linkages.csv',
    'separate_linkD': ROOT / 'Figures/stats/2_separate_linkD/mw_separate_linkD_all_linkages.csv',
    'separate_normD': ROOT / 'Figures/stats/3_separate_normD/mw_separate_normD_all_linkages.csv',
}

# --- per-analysis text and layout ---
ANALYSIS = {
    'combined_K': dict(
        title='Analysis of combined dendrograms along bifurcation points (K), ',
        x='K',
        xlabel='Bifurcation points (K)',
        columns=['clusters', 'ratio', 'pval'],
        col_titles=['Number of clusters along K', 'Hetero/Homo cluster ratio along K', 'P-values along K'],
        ylabels=['Number of clusters', 'Ratio', 'p-value (log-scaled)'],
        clusters_log=False,
        share_x='all',          # same K range in every panel
        figsize=(10, 12.5),
    ),
    'separate_linkD': dict(
        title='Analysis of aligned dendrograms along linkage distances, ',
        x='linkage_distance',
        file_suffix='complete',
        xlabel='Linkage distance',
        columns=['clusters', 'pval'],
        col_titles=['Number of clusters along linkage distance', 'P-value along linkage distance'],
        ylabels=['Number of clusters (log-scaled)', 'p-value (log-scaled)'],
        clusters_log=True,
        share_x='row',          # distance range differs between cell types / dimensions
        figsize=(7.5, 12.5),
    ),
    'separate_normD': dict(
        title='Analysis of aligned dendrograms along normalized distances, ',
        x='normalized_distance',
        file_suffix='normalized',
        xlabel='Normalized distance',
        columns=['clusters', 'pval'],
        col_titles=['Number of clusters along normalized distance', 'P-value along normalized distance'],
        ylabels=['Number of clusters (log-scaled)', 'p-value (log-scaled)'],
        clusters_log=True,
        share_x='all',          # all distances normalized to [0, 1]
        figsize=(7.5, 12.5),
    ),
}

# --- colours / labels ---
COLOR_HOMO = 'dodgerblue'
COLOR_HETERO = 'limegreen'
LABEL_HOMO = 'Homogeneous morphospaces'
LABEL_HETERO = 'Heterogeneous morphospaces'
COLOR_RATIO = 'darkorange'
REF_LINE = dict(color='gray', linestyle='--', linewidth=0.8)   # ratio = 1

PVAL_CATEGORIES = [   # (label, upper bound, colour)
    (r'$p \leq 0.01$', 0.01, 'red'),
    (r'$0.01 < p \leq 0.05$', 0.05, 'orange'),
    (r'$p > 0.05$', np.inf, 'steelblue'),
]
PVAL_LINES = [(0.05, 'orange'), (0.01, 'red')]   # dashed threshold lines

# --- sizes ---
MARKER_SIZE = 4          # scatter marker area (points^2)
SUPTITLE_SIZE = 12
COL_TITLE_SIZE = 10
LABEL_SIZE = 10
ROW_LABEL_SIZE = 9.5
TICK_SIZE = 7.5
LEGEND_SIZE = 8
LEGEND_BAND = 0.055      # fraction of the figure height reserved for the legends at the bottom
# ==================================================


def row_key(ct, dim):
    return f'{ct}-{dim}'


def row_label(ct, dim, short=False):
    names = CELLTYPE_SHORT if short else CELLTYPE_NAMES
    return f'{names[ct]}, {DIM_NAMES[dim]}'


def pval_category_colors(p):
    """Colour of each p-value according to PVAL_CATEGORIES."""
    colors = np.empty(len(p), dtype=object)
    lower = -np.inf
    for _, upper, color in PVAL_CATEGORIES:
        colors[(p > lower) & (p <= upper)] = color
        lower = upper
    return colors


# ---------------------------------------------------------------- data loading
def load_combined_K():
    """combined_K.csv reduced to the distinct points that are drawn, per linkage and row."""
    print(f'Reading {COMBINED_K_CSV} ...')
    cols = ['celltype', 'dim', 'linkage', 'K', 'clusters_homo', 'clusters_hetero']
    df = pv.read_csv(COMBINED_K_CSV, convert_options=pv.ConvertOptions(include_columns=cols)).to_pandas()
    df['ratio'] = df['clusters_hetero'] / df['clusters_homo'].replace(0, np.nan)   # homo == 0 -> not drawn

    data = {}
    for (linkage, ct, dim), g in df.groupby(['linkage', 'celltype', 'dim']):
        # identical (x, y) points overlap exactly, so keeping one of each gives the same picture
        data[(linkage, row_key(ct, dim))] = {
            'homo': g[['K', 'clusters_homo']].drop_duplicates().to_numpy(),
            'hetero': g[['K', 'clusters_hetero']].drop_duplicates().to_numpy(),
            'ratio': g[['K', 'ratio']].dropna().drop_duplicates().to_numpy(),
        }
    return data


def load_separate(analysis, linkage):
    cfg = ANALYSIS[analysis]
    data = {}
    for ct, dim in ROWS:
        path = SEPARATE_DIR / linkage / f'{ct}-{dim}_{cfg["file_suffix"]}.csv'
        df = pd.read_csv(path, usecols=[cfg['x'], 'clusters', 'case'])
        data[(linkage, row_key(ct, dim))] = {
            case: df.loc[df['case'] == case, [cfg['x'], 'clusters']].drop_duplicates().to_numpy()
            for case in ['homo', 'hetero']
        }
    return data


def load_pvals(analysis):
    x = ANALYSIS[analysis]['x']
    df = pd.read_csv(MW_CSV[analysis], usecols=['linkage', 'dataset', x, 'p_value'])
    return {key: g[[x, 'p_value']].to_numpy() for key, g in df.groupby(['linkage', 'dataset'])}


# ---------------------------------------------------------------- panels
def scatter(ax, xy, color, label=None):
    ax.scatter(xy[:, 0], xy[:, 1], s=MARKER_SIZE, color=color, label=label,
               linewidths=0, rasterized=True)


def draw_clusters(ax, d, log):
    scatter(ax, d['homo'], COLOR_HOMO, LABEL_HOMO)
    scatter(ax, d['hetero'], COLOR_HETERO, LABEL_HETERO)
    if log:
        ax.set_yscale('log')


def draw_ratio(ax, d):
    scatter(ax, d['ratio'], COLOR_RATIO)
    ax.axhline(1, zorder=0, **REF_LINE)


def draw_pvals(ax, xp):
    ax.scatter(xp[:, 0], xp[:, 1], s=MARKER_SIZE, c=pval_category_colors(xp[:, 1]),
               linewidths=0, rasterized=True)
    for p, color in PVAL_LINES:
        ax.axhline(p, color=color, linestyle='--', linewidth=0.8, zorder=0)
    ax.set_yscale('log')


def format_axis(ax, kind, log_y):
    ax.grid(False)
    ax.tick_params(labelsize=TICK_SIZE)
    ax.xaxis.set_major_locator(ticker.MaxNLocator(nbins=5, min_n_ticks=3))
    if not log_y:
        ax.yaxis.set_major_locator(ticker.MaxNLocator(nbins=4, min_n_ticks=3))


def set_log_decade_ticks(ax, ymin, ymax, max_ticks=5):
    """Log axis with major ticks every `step` decades (1, 2, 3, 5, 10, ...) so labels never crowd."""
    lo, hi = int(np.floor(np.log10(ymin))), int(np.ceil(np.log10(ymax)))
    step = next(s for s in [1, 2, 3, 5, 10, 15, 20, 25, 50] if (hi - lo) / s + 1 <= max_ticks)
    ax.set_ylim(ymin / 2, ymax * 2)
    ax.yaxis.set_major_locator(ticker.FixedLocator(10.0 ** np.arange(hi, lo - 1, -step)))
    ax.yaxis.set_major_formatter(ticker.LogFormatterSciNotation())
    decades = np.arange(lo, hi + 1)
    if step == 1:   # classic 2..9 minor ticks
        minor = [m * 10.0 ** e for e in decades for m in range(2, 10)]
    else:           # one minor tick per unlabelled decade
        minor = [10.0 ** e for e in decades if (hi - e) % step]
    ax.yaxis.set_minor_locator(ticker.FixedLocator(minor))
    ax.yaxis.set_minor_formatter(ticker.NullFormatter())


def legend_handles(kind):
    def dot(color, label):
        return Line2D([], [], marker='o', linestyle='', markersize=5,
                      markerfacecolor=color, markeredgewidth=0, label=label)

    if kind == 'clusters':
        return [dot(COLOR_HOMO, LABEL_HOMO), dot(COLOR_HETERO, LABEL_HETERO)], 1, None
    if kind == 'ratio':
        return [dot(COLOR_RATIO, 'Hetero/Homo ratio'),
                Line2D([], [], label='Ratio = 1', **REF_LINE)], 1, None
    # p-values
    handles = [dot(color, label) for label, _, color in PVAL_CATEGORIES]
    handles += [Line2D([], [], color=color, linestyle='--', linewidth=0.8, label=f'$p = {p}$')
                for p, color in PVAL_LINES]
    return handles, 2, 'Mann-Whitney test'


# ---------------------------------------------------------------- figure
def make_figure(analysis, linkage, data, pvals):
    cfg = ANALYSIS[analysis]
    kinds = cfg['columns']
    nrows, ncols = len(ROWS), len(kinds)

    fig, axes = plt.subplots(nrows, ncols, figsize=cfg['figsize'], squeeze=False,
                             sharey='col',
                             sharex='col' if cfg['share_x'] == 'all' else False,
                             layout='constrained')
    fig.get_layout_engine().set(rect=(0, LEGEND_BAND, 1, 1 - LEGEND_BAND),
                                h_pad=0.06, w_pad=0.08, hspace=0.04, wspace=0.06)
    if cfg['share_x'] == 'row':   # both columns of a row show the same distances
        for r in range(nrows):
            for c in range(1, ncols):
                axes[r, c].sharex(axes[r, 0])

    for r, (ct, dim) in enumerate(ROWS):
        key = (linkage, row_key(ct, dim))
        for c, kind in enumerate(kinds):
            ax = axes[r, c]
            if kind == 'clusters':
                draw_clusters(ax, data[key], cfg['clusters_log'])
                log_y = cfg['clusters_log']
            elif kind == 'ratio':
                draw_ratio(ax, data[key])
                log_y = False
            else:
                draw_pvals(ax, pvals[key])
                log_y = True
            format_axis(ax, kind, log_y)

    for c, kind in enumerate(kinds):   # log axes: limits/ticks from all rows of the column (shared y)
        if kind == 'pval' or (kind == 'clusters' and cfg['clusters_log']):
            ys = np.concatenate([a.collections[i].get_offsets()[:, 1]
                                 for a in axes[:, c] for i in range(len(a.collections))])
            ys = ys[ys > 0]
            set_log_decade_ticks(axes[0, c], ys.min(), 1.0 if kind == 'pval' else ys.max())

    # column titles, x labels (once per column), row labels (right of the last column)
    for c in range(ncols):
        axes[0, c].set_title(cfg['col_titles'][c], fontsize=COL_TITLE_SIZE, pad=8)
        axes[-1, c].set_xlabel(cfg['xlabel'], fontsize=LABEL_SIZE)
    row_texts = []
    for r, (ct, dim) in enumerate(ROWS):
        row_texts.append(axes[r, -1].text(1.04, 0.5, row_label(ct, dim), transform=axes[r, -1].transAxes,
                                          rotation=270, ha='left', va='center', fontsize=ROW_LABEL_SIZE))
    # y labels: once per column, on the third row, later moved to the middle of the column
    mid = nrows // 2 - 1
    for c in range(ncols):
        axes[mid, c].set_ylabel(cfg['ylabels'][c], fontsize=LABEL_SIZE)

    fig.suptitle(cfg['title'] + f'{linkage} linkage method', fontsize=SUPTITLE_SIZE)

    # first layout pass, then shorten row labels that are taller than their panel
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    changed = False
    for r, ((ct, dim), t) in enumerate(zip(ROWS, row_texts)):
        if t.get_window_extent(renderer).height > axes[r, -1].get_window_extent(renderer).height:
            t.set_text(row_label(ct, dim, short=True))
            changed = True
    if changed:
        fig.canvas.draw()

    # centre each column's y label on the whole column
    for c in range(ncols):
        top, bottom = axes[0, c].get_position(), axes[-1, c].get_position()
        ref = axes[mid, c].get_position()
        y_centre = (top.y1 + bottom.y0) / 2
        axes[mid, c].yaxis.label.set_y((y_centre - ref.y0) / ref.height)

    # freeze the layout so the legends placed in the reserved bottom band do not move the panels
    fig.set_layout_engine('none')
    for c, kind in enumerate(kinds):
        pos = axes[-1, c].get_position()
        handles, lncol, ltitle = legend_handles(kind)
        fig.legend(handles=handles, loc='upper center', bbox_to_anchor=((pos.x0 + pos.x1) / 2, LEGEND_BAND),
                   ncol=lncol, frameon=False, fontsize=LEGEND_SIZE, title=ltitle,
                   title_fontsize=LEGEND_SIZE, handletextpad=0.3, columnspacing=1.0)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for fmt in FORMATS:
        path = OUT_DIR / f'{analysis}-{linkage}.{fmt}'
        fig.savefig(path, dpi=DPI, bbox_inches='tight')
        print(f'Saved: {path}')
    plt.close(fig)


def main():
    for analysis in ANALYSES:
        pvals = load_pvals(analysis)
        combined = load_combined_K() if analysis == 'combined_K' else None
        for linkage in LINKAGES:
            data = combined if combined is not None else load_separate(analysis, linkage)
            make_figure(analysis, linkage, data, pvals)


if __name__ == '__main__':
    main()
