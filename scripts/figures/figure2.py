"""
Figure 2.

Layout (one tall row; adh_comb on the shared y-axis, 125 rows):
    a: same-mean matrix distances (X-dim0). Per adh_comb, mean +- error of the
       homo-homo and hetero-hetero distance distributions, plus a box coloured by the
       p-value of the Mann-Whitney test homo-homo < hetero-hetero.
    b: Betti-0 numbers of cell type X, split into radius sub-panels. Per adh_comb and
       radius, mean +- error of the homo and hetero Betti distributions, plus a box
       coloured by the Conover-test p-value at that radius.
       Only the N_RADII_B radii where homo and hetero differ most are shown
       (ranked by the mean |Cohen's d| over all adh_combs).

The large source CSVs (distances ~1.9 GB, Betti ~0.5 GB) are reduced once to small
summary tables (mean / sd / n per group) cached next to the figure; delete them or set
FORCE_RECOMPUTE = True to rebuild.

Run with the stats environment (needs pyarrow):
    /home/adminc/anaconda3/envs/stats_env/bin/python scripts/figures/figure2.py
"""
from pathlib import Path

import numpy as np
import matplotlib as mpl
mpl.use('Agg')  # headless rendering
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as pv
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

# ===================== CONFIG =====================
# --- what is plotted ---
CELLTYPE = 'X'
DIST_DIMENSION = 'h0'       # label in matrix_distances.csv / mw_results.csv
BETTI_DIMENSION = 0         # label in the Betti / Conover CSVs
CTDIM_LABEL = r'All 64 cells, $H_0$'      # shown in the figure instead of 'X-h0'

# --- panel a: same-mean distances ---
DISTANCES_CSV = '/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/5x5x5/matrix_distances.csv'
MW_RESULTS_CSV = '/home/adminc/Documents/admin_cc3d/Figures/stats/4_samemean_distances/5x5x5/mw_results.csv'
MW_TEST = 'homo-homo < hetero-hetero'
A_GROUPS = ['homo-homo', 'hetero-hetero']   # top to bottom inside each row
A_XLABEL = 'Distance'

# --- panel b: Betti numbers along radii ---
BETTI_CSV = '/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/5x5x5/bettifrombd_05radii_rmax.csv'
CONOVER_CSV = '/home/adminc/Documents/admin_cc3d/Figures/stats/5_samemean_topo_bd/5x5x5/radii0_5_rmax/conover_results.csv'
B_GROUPS = ['homo', 'hetero']
B_XLABEL = 'Betti'
N_RADII_B = 4            # radius sub-panels shown
B_RADII = [4.0, 4.5, 5.0, 5.5]           # e.g. [4.5, 5.0, 5.5, 6.0] to fix them by hand; None = automatic

# --- error bars: 'sd' (spread of the distribution), 'sem' or 'ci95' ---
ERROR_KIND = 'sd'

# --- colours ---
GROUP_COLORS = {'homo-homo': 'dodgerblue', 'hetero-hetero': 'limegreen',
                'homo': 'dodgerblue', 'hetero': 'limegreen'}
GROUP_LABELS = {'homo-homo': 'homo-homo', 'hetero-hetero': 'hetero-hetero',
                'homo': 'homo', 'hetero': 'hetero'}

# p-value colour scale (same as the heatmaps of stattest_samemean_distances_5x5x5.py)
PVAL_FLOOR = 1e-10   # smaller p-values (and p = 0) saturate to red
PVAL_CMAP_NODES = [(PVAL_FLOOR, 'red'),
                   (0.01,       'orange'),
                   (0.05,       'yellow'),
                   (1.0,        'steelblue')]
PVAL_CBAR_TICKS = [1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1.0]   # 0.05 sits too close to 0.01 to label
PVAL_CBAR_LABEL = 'p-value'
PVAL_BOX_EDGE = 'white'
PVAL_BOX_EDGE_WIDTH = 0.3

# --- markers / error bars ---
DODGE = 0.2              # vertical offset of each group from the row centre (row = 1)
MARKER_SIZE = 1.6        # points (marker diameter)
ERR_LINEWIDTH = 0.5
CAPSIZE = 0

# --- row guides ---
BLOCK_SEPARATORS = True  # line every time the first adhesion value changes (25 rows)
BLOCK_LINE_COLOR = '0.6'
BLOCK_LINE_WIDTH = 0.4
ROW_GRID = True          # faint line at every row centre
ROW_GRID_COLOR = '0.92'
ROW_GRID_WIDTH = 0.3

# --- physical size (inches). 7.2 in ~ 183 mm, two-column width ---
FIG_WIDTH_IN = 7.2
FIG_HEIGHT_IN = 9.4
# column widths: data axis and p-value strip of each sub-panel, and the gaps
DATA_W = 1.0
PVAL_W = 0.09
GAP_PVAL = 0.03          # data axis -> its p-value strip
GAP_RADIUS = 0.14        # between radius sub-panels of b
GAP_AB = 0.42            # between panel a and panel b (holds b's row labels)
LABEL_B_ROWS = True      # repeat the adh_comb labels at the left of panel b
MARGINS = dict(left=0.085, right=0.995, bottom=0.07, top=0.935)
FOOTER_Y = 0.012         # legend and p-value colorbar, below the x-axis labels

FONT_FAMILY = ['Arial', 'Helvetica', 'DejaVu Sans']
FONT_SIZE = 7
TITLE_SIZE = 8
YTICK_SIZE = 3.6
PANEL_LABEL_SIZE = 12

OUTPUT_DIR = Path('/home/adminc/Documents/admin_cc3d/Figures/article_figures')
OUTPUT_BASENAME = str(OUTPUT_DIR / 'figure2')
OUTPUT_FORMATS = ['pdf', 'svg', 'png']
PNG_DPI = 600
A_SUMMARY_CSV = OUTPUT_DIR / 'figure2_panel_a_summary.csv'
B_SUMMARY_CSV = OUTPUT_DIR / 'figure2_panel_b_summary.csv'
FORCE_RECOMPUTE = False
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
# data: summaries (mean / sd / n) cached as small CSVs
# =============================================================================
def summarise(df, keys, value):
    return df.groupby(keys, observed=True)[value].agg(['mean', 'std', 'count']).reset_index()


def build_panel_a_summary():
    """Streams DISTANCES_CSV (too big for memory) keeping only CELLTYPE / DIST_DIMENSION."""
    cols = ['adh_comb', 'celltype', 'comparison', 'dimension', 'distance']
    reader = pv.open_csv(
        DISTANCES_CSV,
        read_options=pv.ReadOptions(block_size=64 << 20),
        convert_options=pv.ConvertOptions(
            include_columns=cols,
            column_types={**{c: pa.string() for c in cols[:4]}, 'distance': pa.float64()}))
    parts = []
    for batch in reader:
        keep = pc.and_(pc.equal(batch['celltype'], CELLTYPE),
                       pc.equal(batch['dimension'], DIST_DIMENSION))
        parts.append(batch.filter(keep).select(['adh_comb', 'comparison', 'distance']).to_pandas())
    df = pd.concat(parts, ignore_index=True)
    return summarise(df[df['comparison'].isin(A_GROUPS)], ['adh_comb', 'comparison'], 'distance')


def build_panel_b_summary():
    cols = ['adh_comb', 'celltype', 'morphospace_type', 'dimension', 'Betti', 'radius']
    table = pv.read_csv(BETTI_CSV, convert_options=pv.ConvertOptions(
        include_columns=cols, column_types={'adh_comb': pa.string(), 'celltype': pa.string()}))
    table = table.filter(pc.and_(pc.equal(table['celltype'], CELLTYPE),
                                 pc.equal(table['dimension'], BETTI_DIMENSION)))
    return summarise(table.to_pandas(), ['adh_comb', 'radius', 'morphospace_type'], 'Betti')


def cached(path, builder):
    if path.exists() and not FORCE_RECOMPUTE:
        print(f'Using cached summary: {path}')
        return pd.read_csv(path, dtype={'adh_comb': str})
    print(f'Building {path.name} ...')
    df = builder()
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False)
    print(f'Saved: {path}')
    return df


def add_error(summary):
    """Half-width of the error bar, according to ERROR_KIND."""
    if ERROR_KIND == 'sd':
        err = summary['std']
    elif ERROR_KIND == 'sem':
        err = summary['std'] / np.sqrt(summary['count'])
    elif ERROR_KIND == 'ci95':
        err = 1.96 * summary['std'] / np.sqrt(summary['count'])
    else:
        raise ValueError(f'Unknown ERROR_KIND: {ERROR_KIND}')
    return summary.assign(err=err.fillna(0.0))


def load_panel_a():
    summary = add_error(cached(A_SUMMARY_CSV, build_panel_a_summary))
    mw = pd.read_csv(MW_RESULTS_CSV, dtype={'adh_comb': str})
    mw = mw[(mw['celltype-dim'] == f'{CELLTYPE}-{DIST_DIMENSION}') & (mw['test'] == MW_TEST)]
    return summary, mw.set_index('adh_comb')['p_value']


def load_panel_b():
    summary = add_error(cached(B_SUMMARY_CSV, build_panel_b_summary))
    con = pd.read_csv(CONOVER_CSV, dtype={'adh_comb': str})
    con = con[(con['celltype'] == CELLTYPE) & (con['dimension'] == BETTI_DIMENSION)]
    return summary, con.set_index(['adh_comb', 'radius'])['p_value']


def rank_radii(summary_b):
    """Mean over adh_combs of |Cohen's d| between homo and hetero, per radius
    (largest first). Radii where both groups are constant (d undefined) count as 0."""
    wide = summary_b.pivot_table(index=['adh_comb', 'radius'], columns='morphospace_type',
                                 values=['mean', 'std'])
    g1, g2 = B_GROUPS
    pooled_sd = np.sqrt((wide[('std', g1)] ** 2 + wide[('std', g2)] ** 2) / 2)
    d = ((wide[('mean', g1)] - wide[('mean', g2)]).abs() / pooled_sd.replace(0, np.nan)).fillna(0)
    return d.groupby(level='radius').mean().sort_values(ascending=False)


# =============================================================================
# drawing
# =============================================================================
def pval_cmap_and_norm():
    lo, hi = np.log10(PVAL_FLOOR), 0.0
    cmap = LinearSegmentedColormap.from_list(
        'pval_cmap', [((np.log10(p) - lo) / (hi - lo), c) for p, c in PVAL_CMAP_NODES])
    return cmap, mcolors.Normalize(vmin=lo, vmax=hi)


def log_p(p):
    return np.log10(np.clip(np.asarray(p, dtype=float), PVAL_FLOOR, 1.0))


def style_rows(ax, adh_order):
    n = len(adh_order)
    ax.set_ylim(n - 0.5, -0.5)   # first adh_comb on top, as in the heatmaps
    if ROW_GRID:
        for y in range(n):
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


def draw_mean_err(ax, summary, group_col, groups, adh_order):
    """One horizontal mean +- error bar per (adh_comb, group); groups dodged vertically."""
    row = {a: i for i, a in enumerate(adh_order)}
    offsets = np.linspace(-DODGE, DODGE, len(groups))
    for group, off in zip(groups, offsets):
        sub = summary[summary[group_col] == group]
        y = sub['adh_comb'].map(row) + off
        ax.errorbar(sub['mean'], y, xerr=sub['err'], fmt='o', ms=MARKER_SIZE,
                    color=GROUP_COLORS[group], mec='none', elinewidth=ERR_LINEWIDTH,
                    capsize=CAPSIZE, zorder=2, label=GROUP_LABELS[group])
    style_rows(ax, adh_order)


def draw_pval_strip(ax, pvals, adh_order, cmap, norm):
    """One coloured box per adh_comb (1-column heatmap)."""
    vals = log_p(pd.Series(pvals).reindex(adh_order).to_numpy())[:, None]
    ax.pcolormesh(np.array([0, 1]), np.arange(len(adh_order) + 1) - 0.5,
                  np.ma.masked_invalid(vals), cmap=cmap, norm=norm,
                  edgecolors=PVAL_BOX_EDGE, linewidth=PVAL_BOX_EDGE_WIDTH)
    ax.set_ylim(len(adh_order) - 0.5, -0.5)
    ax.set_xticks([])
    ax.tick_params(axis='y', left=False, labelleft=False)
    for s in ax.spines.values():
        s.set_visible(False)


def column_layout(n_sub_b):
    """Width ratios for: [a_data, a_p, gapAB, (b_data, b_p, gapR) * n ...]."""
    widths, roles = [DATA_W, GAP_PVAL, PVAL_W, GAP_AB], ['a', None, 'a_p', None]
    for i in range(n_sub_b):
        widths += [DATA_W, GAP_PVAL, PVAL_W]
        roles += [f'b{i}', None, f'b{i}_p']
        if i < n_sub_b - 1:
            widths.append(GAP_RADIUS)
            roles.append(None)
    return widths, roles


def add_panel_label(fig, ax, letter, dx=-0.06):
    x0 = ax.get_position().x0
    fig.text(x0 + dx, MARGINS['top'] + 0.055, letter, fontsize=PANEL_LABEL_SIZE,
             fontweight='bold', va='top', ha='left')


def add_group_legend(fig, x, y):
    """One legend for both panels: colours mean the same morphospace type in a and b."""
    handles = [Line2D([0], [0], marker='o', ls='-', lw=ERR_LINEWIDTH * 1.5, ms=3,
                      color=GROUP_COLORS[ga],
                      label=f'{GROUP_LABELS[ga]} (a) / {GROUP_LABELS[gb]} (b)')
               for ga, gb in zip(A_GROUPS, B_GROUPS)]
    fig.legend(handles=handles, loc='lower left', bbox_to_anchor=(x, y),
               ncol=len(handles), frameon=False, handlelength=1.4, handletextpad=0.3,
               columnspacing=1.2, borderaxespad=0)


# =============================================================================
def build_figure():
    summary_a, p_a = load_panel_a()
    summary_b, p_b = load_panel_b()

    ranking = rank_radii(summary_b)
    radii = sorted(B_RADII if B_RADII is not None else ranking.index[:N_RADII_B].tolist())
    print("Mean |Cohen's d| (homo vs hetero) per radius, top 8:")
    print(ranking.head(8).round(3).to_string())
    print(f'Radii shown in panel b: {radii}')

    adh_order = sorted(summary_a['adh_comb'].unique(), key=adh_sort_key)
    missing_b = set(adh_order) - set(summary_b['adh_comb'])
    if missing_b:
        raise ValueError(f'adh_combs missing from panel b data: {sorted(missing_b)}')

    widths, roles = column_layout(len(radii))
    fig = plt.figure(figsize=(FIG_WIDTH_IN, FIG_HEIGHT_IN))
    gs = fig.add_gridspec(1, len(widths), width_ratios=widths, wspace=0, **MARGINS)
    axes = {r: fig.add_subplot(gs[0, i]) for i, r in enumerate(roles) if r is not None}
    cmap, norm = pval_cmap_and_norm()

    # ---- a ----
    ax = axes['a']
    draw_mean_err(ax, summary_a, 'comparison', A_GROUPS, adh_order)
    set_row_labels(ax, adh_order, show=True)
    ax.set_xlabel(A_XLABEL)
    ax.set_title(CTDIM_LABEL)
    draw_pval_strip(axes['a_p'], p_a, adh_order, cmap, norm)
    axes['a_p'].set_title('p', fontsize=FONT_SIZE - 1, style='italic')

    # ---- b ----
    for i, r in enumerate(radii):
        ax = axes[f'b{i}']
        sub = summary_b[np.isclose(summary_b['radius'], r)]
        draw_mean_err(ax, sub, 'morphospace_type', B_GROUPS, adh_order)
        set_row_labels(ax, adh_order, show=(i == 0 and LABEL_B_ROWS))
        ax.set_title(f'r = {r:g}')
        ax.set_xlabel(B_XLABEL)
        p_r = p_b.xs(r, level='radius') if r in p_b.index.get_level_values('radius') else pd.Series(dtype=float)
        draw_pval_strip(axes[f'b{i}_p'], p_r, adh_order, cmap, norm)
        axes[f'b{i}_p'].set_title('p', fontsize=FONT_SIZE - 1, style='italic')

    # header: panel labels, CTDIM label for b, legends, colorbar
    first_b, last_b = axes['b0'], axes[f'b{len(radii) - 1}_p']
    add_panel_label(fig, axes['a'], 'a')
    add_panel_label(fig, first_b, 'b', dx=-0.075 if LABEL_B_ROWS else -0.03)
    b_mid = (first_b.get_position().x0 + last_b.get_position().x1) / 2
    fig.text(b_mid, MARGINS['top'] + 0.03, f'Betti numbers along radii: {CTDIM_LABEL}',
             ha='center', va='bottom', fontsize=TITLE_SIZE)

    # footer: group legend (left) and p-value colorbar (right)
    add_group_legend(fig, axes['a'].get_position().x0 - 0.05, FOOTER_Y)

    cax_w = 0.2
    cax = fig.add_axes([last_b.get_position().x1 - cax_w - 0.01, FOOTER_Y, cax_w, 0.006])
    cbar = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax,
                        orientation='horizontal')
    cbar.set_ticks(np.log10(PVAL_CBAR_TICKS))
    cbar.set_ticklabels(['1' if p == 1 else f'{p:g}' for p in PVAL_CBAR_TICKS])
    cbar.ax.tick_params(labelsize=FONT_SIZE - 2, length=1.5, pad=1)
    cbar.outline.set_linewidth(0.4)
    cax.set_title(PVAL_CBAR_LABEL, fontsize=FONT_SIZE - 1, pad=2)

    return fig, radii, ranking


if __name__ == '__main__':
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    fig, radii, ranking = build_figure()
    ranking.rename('mean_abs_cohen_d').to_csv(f'{OUTPUT_BASENAME}_radius_ranking.csv')
    for fmt in OUTPUT_FORMATS:
        path = f'{OUTPUT_BASENAME}.{fmt}'
        fig.savefig(path, dpi=PNG_DPI if fmt == 'png' else None)
        print(f'Saved: {path}')
    plt.close(fig)
