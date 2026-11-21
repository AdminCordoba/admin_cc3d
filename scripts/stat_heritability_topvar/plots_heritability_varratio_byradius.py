"""
Heritability of topological variability: bootstrap test of the variance ratio.

    theta = log(Var(child|hetero) / Var(parent|hetero)) - log(Var(child|homo) / Var(parent|homo))

Results come from scripts/stat_heritability_topvar/bootstrap_varratio_heritability_5x5x5_byradius.py
(one test per adh_comb x celltype x dimension x radius x hetero replicate; each of the 10
hetero replicates is compared against the same homo morphospace).

Layout (same idea as panel b of figure2.py): adh_comb on the shared y-axis (125 rows), the
x-axis split into radius sub-panels, each followed by a strip of coloured boxes.
The radii shown are the N_RADII with the most BH-significant tests (over all adh_combs and
replicates) for the chosen CELLTYPE / DIMENSION, unless RADII fixes them by hand.

Four variants (VARIANTS):
  ratio_reps : ratio_ho (blue, one point: shared by the 10 replicates) and the 10 ratio_he
               (green, one point per replicate).
  ratio_mean : ratio_ho and the geometric mean of the 10 ratio_he (so that
               log(geomean ratio_he) - log(ratio_ho) = mean theta).
  theta_reps : theta_hat +- se_hat (delta-method SE of theta_hat) of each replicate.
  theta_mean : mean of the 10 theta_hat +- SD across replicates (spread between morphospace
               configurations).
All four variants share the same strip: 10 boxes = p-value (P_COL) of each hetero replicate.

Ratios are plotted on a log x-axis. Only tested groups (status 'ok') enter the theta
variants; ratios are plotted wherever they are finite and > 0.

Run:
    python scripts/figures/figure_heritability_varratio.py
"""
from pathlib import Path

import numpy as np
import matplotlib as mpl
mpl.use('Agg')  # headless rendering
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

# ===================== CONFIG =====================
# --- what is plotted ---
CELLTYPE = 'A'
DIMENSION = 0
CTDIM_LABELS = {'X': 'All 64 cells', 'A': 'Cell type A', 'B': 'Cell type B'}
VARIANTS = ['ratio_reps', 'ratio_mean', 'theta_reps', 'theta_mean']

RESULTS_CSV = Path('/home/adminc/Documents/admin_cc3d/Figures/stats/7_heritability_topo_bd/'
                   '5x5x5/bootstrap_varratio/bootstrap_varratio_replicate.csv')
ALPHA = 0.05
P_COL = 'p_value'        # p-value in the strips: 'p_value' (raw) or 'p_adj_bh'
RANK_COL = 'p_adj_bh'    # p-value used to rank the radii (BH within adh_comb)

# --- radius sub-panels ---
N_RADII = 4              # sub-panels shown (the most significant radii)
RADII = None             # e.g. [7.0, 7.5] to fix them by hand; None = automatic

# --- colours ---
HOMO_COLOR = 'dodgerblue'
HETERO_COLOR = 'limegreen'
THETA_COLOR = '0.15'
ZERO_LINE_COLOR = '0.45'

# p-value colour scale (same as figure2.py)
PVAL_FLOOR = 1e-10
PVAL_CMAP_NODES = [(PVAL_FLOOR, 'red'),
                   (0.01,       'orange'),
                   (0.05,       'yellow'),
                   (1.0,        'steelblue')]
PVAL_CBAR_TICKS = [1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1.0]
PVAL_CBAR_LABEL = 'p-value' if P_COL == 'p_value' else 'p-value (BH within adh_comb)'
MISSING_COLOR = '0.85'   # boxes of untested groups (constant or near-constant Betti)
BOX_EDGE = 'white'
BOX_EDGE_WIDTH = 0.2

# --- markers / error bars ---
DODGE = 0.2              # 2-group variants: offset of each group from the row centre
REP_SPREAD = 0.38        # replicate variants: points spread over +-REP_SPREAD inside the row
MARKER_SIZE = 1.6
REP_MARKER_SIZE = 0.9
ERR_LINEWIDTH = 0.5
REP_ERR_LINEWIDTH = 0.25
CAPSIZE = 0

# --- row guides ---
BLOCK_SEPARATORS = True
BLOCK_LINE_COLOR = '0.6'
BLOCK_LINE_WIDTH = 0.4
ROW_GRID = True
ROW_GRID_COLOR = '0.92'
ROW_GRID_WIDTH = 0.3

# --- physical size (inches). 7.2 in ~ 183 mm, two-column width ---
FIG_WIDTH_IN = 7.2
FIG_HEIGHT_IN = 9.4
DATA_W = 1.0
PVAL_W = 0.30            # 10-box p-value strip
GAP_PVAL = 0.03
GAP_RADIUS = 0.14
MARGINS = dict(left=0.085, right=0.995, bottom=0.07, top=0.935)
FOOTER_Y = 0.012

FONT_FAMILY = ['Arial', 'Helvetica', 'DejaVu Sans']
FONT_SIZE = 7
TITLE_SIZE = 8
YTICK_SIZE = 3.6

OUTPUT_DIR = Path('/home/adminc/Documents/admin_cc3d/Figures/stats/7_heritability_topo_bd/'
                  '5x5x5/bootstrap_varratio')
OUTPUT_BASENAME = 'figure_heritability_varratio'
OUTPUT_FORMATS = ['pdf', 'png']
PNG_DPI = 600
# ==================================================

mpl.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': FONT_FAMILY,
    'font.size': FONT_SIZE,
    'axes.titlesize': TITLE_SIZE,
    'axes.labelsize': FONT_SIZE,
    'axes.linewidth': 0.5,
    'xtick.major.width': 0.5,
    'ytick.major.width': 0.4,
    'xtick.major.size': 2,
    'ytick.major.size': 1.2,
    'xtick.labelsize': FONT_SIZE - 1,
    'legend.fontsize': FONT_SIZE,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
    'svg.fonttype': 'none',
})


def adh_sort_key(adh):
    """'100_100_25' -> (100, 100, 25): numeric order instead of alphabetical."""
    return tuple(int(v) for v in adh.split('_'))


# =============================================================================
# data
# =============================================================================
def load_results():
    cols = ['adh_comb', 'celltype', 'dimension', 'radius', 'morphospace_replicate', 'status',
            'ratio_he', 'ratio_ho', 'theta_hat', 'se_hat', 'p_value', 'p_adj_bh']
    df = pd.read_csv(RESULTS_CSV, usecols=cols,
                     dtype={'adh_comb': str, 'celltype': str, 'morphospace_replicate': str})
    df = df[(df['celltype'] == CELLTYPE) & (df['dimension'] == DIMENSION)].copy()
    ok = df['status'].eq('ok')
    df.loc[~ok, ['theta_hat', 'se_hat', 'p_value', 'p_adj_bh']] = np.nan   # only tested groups
    df['signif_rank'] = df[RANK_COL] < ALPHA  # radius ranking
    for c in ['ratio_he', 'ratio_ho']:
        df.loc[~(df[c] > 0) | ~np.isfinite(df[c]), c] = np.nan   # log axis
    # replicate ids are unique across adh_combs ('1200'...): index 0..9 within each adh_comb
    df['rep_idx'] = (df.groupby('adh_comb')['morphospace_replicate']
                     .rank(method='dense').astype(int) - 1)
    return df


def rank_radii(df):
    """Number of BH-significant tests per radius (over adh_combs and replicates)."""
    return df.groupby('radius')['signif_rank'].sum().sort_values(ascending=False, kind='stable')


def summarise_mean(df):
    """One row per (adh_comb, radius): geometric-mean ratio_he, mean/SD of theta."""
    g = df.groupby(['adh_comb', 'radius'])
    return pd.DataFrame({
        'ratio_ho': g['ratio_ho'].first(),
        'ratio_he_gmean': g['ratio_he'].apply(lambda x: np.exp(np.log(x.dropna()).mean())
                                              if x.notna().any() else np.nan),
        'theta_mean': g['theta_hat'].mean(),
        'theta_sd': g['theta_hat'].std(ddof=1),
    }).reset_index()


# =============================================================================
# drawing
# =============================================================================
def pval_cmap_and_norm():
    lo, hi = np.log10(PVAL_FLOOR), 0.0
    cmap = LinearSegmentedColormap.from_list(
        'pval_cmap', [((np.log10(p) - lo) / (hi - lo), c) for p, c in PVAL_CMAP_NODES])
    cmap.set_bad(MISSING_COLOR)
    return cmap, mcolors.Normalize(vmin=lo, vmax=hi)


def style_rows(ax, adh_order, boundaries=False):
    """Row guides at the row centres, or (replicate variants, whose points fill the whole
    row) at the boundaries between rows."""
    n = len(adh_order)
    ax.set_ylim(n - 0.5, -0.5)
    if ROW_GRID:
        for y in (np.arange(1, n) - 0.5 if boundaries else range(n)):
            ax.axhline(y, color=ROW_GRID_COLOR, lw=ROW_GRID_WIDTH, zorder=0)
    if BLOCK_SEPARATORS:
        first = [a.split('_')[0] for a in adh_order]
        for y in range(1, n):
            if first[y] != first[y - 1]:
                ax.axhline(y - 0.5, color=BLOCK_LINE_COLOR, lw=BLOCK_LINE_WIDTH, zorder=0.5)


def set_row_labels(ax, adh_order, show):
    ax.set_yticks(range(len(adh_order)))
    if show:
        ax.set_yticklabels(adh_order, fontsize=YTICK_SIZE)
    else:
        ax.tick_params(axis='y', left=False, labelleft=False)


def rep_offsets(n):
    return np.linspace(-REP_SPREAD, REP_SPREAD, n)


def draw_ratio_reps(ax, sub, row, reps):
    """ratio_ho once (row centre, drawn on top), one slot per hetero replicate."""
    ho = sub.groupby('adh_comb')['ratio_ho'].first()
    ax.plot(ho.to_numpy(), ho.index.map(row), 'o', ms=MARKER_SIZE, color=HOMO_COLOR,
            mec='white', mew=0.2, zorder=3)
    rep_off = dict(zip(reps, rep_offsets(len(reps))))
    ax.plot(sub['ratio_he'].to_numpy(),
            sub['adh_comb'].map(row) + sub['rep_idx'].map(rep_off),
            'o', ms=REP_MARKER_SIZE, color=HETERO_COLOR, mec='none', zorder=2)
    ax.set_xscale('log')
    ax.axvline(1, color=ZERO_LINE_COLOR, lw=0.4, ls=':', zorder=1)


def draw_ratio_mean(ax, msub, row):
    for col, color, off in [('ratio_ho', HOMO_COLOR, -DODGE), ('ratio_he_gmean', HETERO_COLOR, DODGE)]:
        ax.plot(msub[col].to_numpy(), msub['adh_comb'].map(row) + off, 'o', ms=MARKER_SIZE,
                color=color, mec='none', zorder=2)
    ax.set_xscale('log')
    ax.axvline(1, color=ZERO_LINE_COLOR, lw=0.4, ls=':', zorder=1)


def draw_theta_reps(ax, sub, row, reps):
    rep_off = dict(zip(reps, rep_offsets(len(reps))))
    d = sub.dropna(subset=['theta_hat'])
    ax.errorbar(d['theta_hat'], d['adh_comb'].map(row) + d['rep_idx'].map(rep_off),
                xerr=d['se_hat'], fmt='o', ms=REP_MARKER_SIZE, color=THETA_COLOR, mec='none',
                elinewidth=REP_ERR_LINEWIDTH, capsize=CAPSIZE, zorder=2)
    ax.axvline(0, color=ZERO_LINE_COLOR, lw=0.5, ls='--', zorder=1)


def draw_theta_mean(ax, msub, row):
    d = msub.dropna(subset=['theta_mean'])
    ax.errorbar(d['theta_mean'], d['adh_comb'].map(row), xerr=d['theta_sd'].fillna(0),
                fmt='o', ms=MARKER_SIZE, color=THETA_COLOR, mec='none',
                elinewidth=ERR_LINEWIDTH, capsize=CAPSIZE, zorder=2)
    ax.axvline(0, color=ZERO_LINE_COLOR, lw=0.5, ls='--', zorder=1)


def draw_strip(ax, values, adh_order, cmap, norm):
    """values: (n_rows, n_cols) array -> coloured boxes, NaN = MISSING_COLOR."""
    n_rows, n_cols = values.shape
    ax.pcolormesh(np.arange(n_cols + 1), np.arange(n_rows + 1) - 0.5,
                  np.ma.masked_invalid(values), cmap=cmap, norm=norm,
                  edgecolors=BOX_EDGE, linewidth=BOX_EDGE_WIDTH)
    ax.set_ylim(n_rows - 0.5, -0.5)
    ax.set_xticks([])
    ax.tick_params(axis='y', left=False, labelleft=False)
    for s in ax.spines.values():
        s.set_visible(False)


def column_layout(n_sub, pval_w):
    widths, roles = [], []
    for i in range(n_sub):
        widths += [DATA_W, GAP_PVAL, pval_w]
        roles += [f'd{i}', None, f'p{i}']
        if i < n_sub - 1:
            widths.append(GAP_RADIUS)
            roles.append(None)
    return widths, roles


def add_colorbar(fig, x1, cmap, norm, ticks, ticklabels, label):
    cax_w = 0.2
    cax = fig.add_axes([x1 - cax_w - 0.01, FOOTER_Y, cax_w, 0.006])
    cbar = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax,
                        orientation='horizontal')
    cbar.set_ticks(ticks)
    cbar.set_ticklabels(ticklabels)
    cbar.ax.tick_params(labelsize=FONT_SIZE - 2, length=1.5, pad=1)
    cbar.outline.set_linewidth(0.4)
    cax.set_title(label, fontsize=FONT_SIZE - 1, pad=2)


def add_legend(fig, x, variant):
    if variant.startswith('ratio'):
        he_label = 'hetero (each replicate)' if variant == 'ratio_reps' else 'hetero (geometric mean)'
        handles = [Line2D([0], [0], marker='o', ls='', ms=3, color=HOMO_COLOR,
                          label=r'homo: $s^2_{child}/s^2_{parent}$'),
                   Line2D([0], [0], marker='o', ls='', ms=3, color=HETERO_COLOR, label=he_label)]
    else:
        label = (r'$\hat\theta \pm$ SE (each replicate)' if variant == 'theta_reps'
                 else r'mean $\hat\theta \pm$ SD across replicates')
        handles = [Line2D([0], [0], marker='o', ls='-', lw=ERR_LINEWIDTH * 1.5, ms=3,
                          color=THETA_COLOR, label=label)]
    fig.legend(handles=handles, loc='lower left', bbox_to_anchor=(x, FOOTER_Y),
               ncol=len(handles), frameon=False, handlelength=1.4, handletextpad=0.3,
               columnspacing=1.2, borderaxespad=0)


TITLES = {
    'ratio_reps': r'Variance ratio child/parent, $s^2_{child}/s^2_{parent}$',
    'ratio_mean': r'Variance ratio child/parent, $s^2_{child}/s^2_{parent}$ (hetero: geometric mean of replicates)',
    'theta_reps': r'$\hat\theta = \log(\mathrm{ratio}_{he}) - \log(\mathrm{ratio}_{ho})$, per hetero replicate',
    'theta_mean': r'$\hat\theta = \log(\mathrm{ratio}_{he}) - \log(\mathrm{ratio}_{ho})$, mean over hetero replicates',
}
XLABELS = {'ratio_reps': 'Variance ratio', 'ratio_mean': 'Variance ratio',
           'theta_reps': r'$\hat\theta$', 'theta_mean': r'$\hat\theta$'}


def build_figure(variant, df, radii):
    adh_order = sorted(df['adh_comb'].unique(), key=adh_sort_key)
    row = {a: i for i, a in enumerate(adh_order)}
    reps = list(range(df['rep_idx'].max() + 1))   # 0..9
    per_rep = variant.endswith('reps')
    mean_df = None if per_rep else summarise_mean(df)

    widths, roles = column_layout(len(radii), PVAL_W)
    fig = plt.figure(figsize=(FIG_WIDTH_IN, FIG_HEIGHT_IN))
    gs = fig.add_gridspec(1, len(widths), width_ratios=widths, wspace=0, **MARGINS)
    axes = {r: fig.add_subplot(gs[0, i]) for i, r in enumerate(roles) if r is not None}
    cmap, norm = pval_cmap_and_norm()

    for i, r in enumerate(radii):
        ax = axes[f'd{i}']
        sub = df[np.isclose(df['radius'], r)]
        if per_rep:
            if variant == 'ratio_reps':
                draw_ratio_reps(ax, sub, row, reps)
            else:
                draw_theta_reps(ax, sub, row, reps)
        else:
            msub = mean_df[np.isclose(mean_df['radius'], r)]
            if variant == 'ratio_mean':
                draw_ratio_mean(ax, msub, row)
            else:
                draw_theta_mean(ax, msub, row)
        # same strip in every variant: one box per hetero replicate
        strip = np.log10(sub.pivot(index='adh_comb', columns='rep_idx', values=P_COL)
                         .reindex(index=adh_order, columns=reps)
                         .clip(PVAL_FLOOR, 1.0).to_numpy(dtype=float))
        style_rows(ax, adh_order, boundaries=per_rep)
        set_row_labels(ax, adh_order, show=(i == 0))
        ax.set_title(f'r = {r:g}')
        ax.set_xlabel(XLABELS[variant])
        draw_strip(axes[f'p{i}'], strip, adh_order, cmap, norm)
        axes[f'p{i}'].set_title('p', fontsize=FONT_SIZE - 1, style='italic')

    first, last = axes['d0'], axes[f'p{len(radii) - 1}']
    mid = (first.get_position().x0 + last.get_position().x1) / 2
    fig.text(mid, MARGINS['top'] + 0.03,
             f'{TITLES[variant]}\n{CTDIM_LABELS.get(CELLTYPE, CELLTYPE)}, $H_{DIMENSION}$',
             ha='center', va='bottom', fontsize=TITLE_SIZE)

    add_legend(fig, first.get_position().x0 - 0.05, variant)
    add_colorbar(fig, last.get_position().x1, cmap, norm, np.log10(PVAL_CBAR_TICKS),
                 ['1' if p == 1 else f'{p:g}' for p in PVAL_CBAR_TICKS], PVAL_CBAR_LABEL)
    return fig


if __name__ == '__main__':
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    df = load_results()
    ranking = rank_radii(df)
    radii = sorted(RADII if RADII is not None else ranking.index[:N_RADII].tolist())
    print(f'{CELLTYPE} H{DIMENSION}: BH-significant tests per radius, top 8:')
    print(ranking.head(8).to_string())
    print(f'Radii shown: {radii}')

    tag = f'{CELLTYPE}_dim{DIMENSION}'
    ranking.rename('n_signif_bh').to_csv(OUTPUT_DIR / f'{OUTPUT_BASENAME}_{tag}_radius_ranking.csv')
    for variant in VARIANTS:
        fig = build_figure(variant, df, radii)
        for fmt in OUTPUT_FORMATS:
            path = OUTPUT_DIR / f'{OUTPUT_BASENAME}_{tag}_{variant}.{fmt}'
            fig.savefig(path, dpi=PNG_DPI if fmt == 'png' else None)
            print(f'Saved: {path}')
        plt.close(fig)
