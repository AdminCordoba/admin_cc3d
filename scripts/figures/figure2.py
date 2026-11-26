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
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# ===================== CONFIG =====================
# --- what is plotted ---
CELLTYPE = 'X'
DIST_DIMENSION = 'h0'       # label in matrix_distances.csv / mw_results.csv
BETTI_DIMENSION = 0         # label in the Betti / Conover CSVs
CTDIM_LABEL = r'Complete aggregate, $H_0$'   # shown in the figure instead of 'X-h0'
ROW_HEADER = r'$J_{a_1a_1},\ J_{a_1b_1},\ J_{b_1b_1}$'   # header above the adh_comb tick labels
ROW_HEADER_SIZE = 4.5

# --- panel a: same-mean distances ---
DISTANCES_CSV = '/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/5x5x5/matrix_distances.csv'
MW_RESULTS_CSV = '/home/adminc/Documents/admin_cc3d/Figures/stats/4_samemean_distances/5x5x5/mw_results.csv'
MW_TEST = 'homo-homo < hetero-hetero'
A_GROUPS = ['homo-homo', 'hetero-hetero']   # top to bottom inside each row
A_XLABEL = 'Distance'
A_HEADER = 'Distance,\nComplete aggr., $H_0$'   # short form: the full one does not fit

# --- panel b: Betti numbers along radii ---
BETTI_CSV = '/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/5x5x5/bettifrombd_05radii_rmax.csv'
CONOVER_CSV = '/home/adminc/Documents/admin_cc3d/Figures/stats/5_samemean_topo_bd/5x5x5/radii0_5_rmax/conover_results.csv'
B_GROUPS = ['homo', 'hetero']
B_XLABEL = r'Number of $H_0$'
B_HEADER = 'Number of $H_0$ along radii,\nComplete aggregate'
N_RADII_B = 4            # radius sub-panels shown
B_RADII = [4.0, 4.5, 5.0, 5.5]           # e.g. [4.5, 5.0, 5.5, 6.0] to fix them by hand; None = automatic

# --- error bars: 'sd' (spread of the distribution), 'sem' or 'ci95' ---
ERROR_KIND = 'sd'

# --- colours ---
GROUP_COLORS = {'homo-homo': 'dodgerblue', 'hetero-hetero': 'limegreen',
                'homo': 'dodgerblue', 'hetero': 'limegreen'}
GROUP_LABELS = {'homo-homo': 'homo-homo', 'hetero-hetero': 'hetero-hetero',
                'homo': 'homo', 'hetero': 'hetero'}

# p-value boxes: binary, significant (p <= ALPHA) vs not significant
ALPHA = 0.05
PVAL_SIG_COLOR = 'red'
PVAL_NS_COLOR = 'yellow'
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
GAP_AB = 0.55            # between panel a and panel b (holds b's row labels)
LABEL_B_ROWS = True      # repeat the adh_comb labels at the left of panel b
MARGINS = dict(left=0.085, right=0.995, bottom=0.07, top=0.935)  # left/right: starting guess
SIDE_MARGIN_IN = 0.15    # blank space left of / right of the content (None = keep MARGINS)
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
    """Binary scale: 0 = not significant, 1 = significant."""
    return ListedColormap([PVAL_NS_COLOR, PVAL_SIG_COLOR]), mcolors.Normalize(vmin=0, vmax=1)


def sig_code(p):
    """1.0 if p <= ALPHA, 0.0 otherwise, NaN where there is no p-value."""
    p = np.asarray(p, dtype=float)
    return np.where(np.isnan(p), np.nan, (p <= ALPHA).astype(float))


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
        ax.set_yticklabels([a.replace('_', ', ') for a in adh_order], fontsize=YTICK_SIZE)
        # header right-aligned with the tick labels, at the height of the 'p' headers
        pad = mpl.rcParams['ytick.major.size'] + mpl.rcParams['ytick.major.pad']
        ax.annotate(ROW_HEADER, xy=(0, 1), xycoords='axes fraction',
                    xytext=(-pad, mpl.rcParams['axes.titlepad']), textcoords='offset points',
                    ha='right', va='baseline', fontsize=ROW_HEADER_SIZE)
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
    vals = sig_code(pd.Series(pvals).reindex(adh_order).to_numpy())[:, None]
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


def add_panel_header(fig, ax_first, ax_last, text):
    """Panel title centred over [ax_first, ax_last]; same height for every panel."""
    mid = (ax_first.get_position().x0 + ax_last.get_position().x1) / 2
    fig.text(mid, MARGINS['top'] + 0.03, text, ha='center', va='bottom',
             fontsize=TITLE_SIZE, linespacing=1.15)


def add_pval_legend(fig, x, y):
    handles = [Patch(facecolor=PVAL_SIG_COLOR, edgecolor='none', label=f'$p \\leq {ALPHA:g}$'),
               Patch(facecolor=PVAL_NS_COLOR, edgecolor='none', label=f'$p > {ALPHA:g}$')]
    fig.legend(handles=handles, loc='lower right', bbox_to_anchor=(x, y),
               ncol=len(handles), frameon=False, handlelength=1.0, handleheight=1.0,
               handletextpad=0.3, columnspacing=1.2, borderaxespad=0)


def balanced_figure(draw):
    """draw(left, right) -> fig. Redraws moving the left and right margins until the
    blank space on each side of the content is SIDE_MARGIN_IN."""
    left, right = MARGINS['left'], MARGINS['right']
    fig = draw(left, right)
    if SIDE_MARGIN_IN is None:
        return fig
    for _ in range(4):
        fig.canvas.draw()
        bb = fig.get_tightbbox(fig.canvas.get_renderer())   # inches
        d_left = (SIDE_MARGIN_IN - bb.x0) / FIG_WIDTH_IN
        d_right = (SIDE_MARGIN_IN - (FIG_WIDTH_IN - bb.x1)) / FIG_WIDTH_IN
        if max(abs(d_left), abs(d_right)) < 5e-4:
            break
        plt.close(fig)
        left, right = left + d_left, right - d_right
        fig = draw(left, right)
    print(f'Margins: left={left:.4f}, right={right:.4f}')
    return fig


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
    cmap, norm = pval_cmap_and_norm()

    def draw(left, right):
        fig = plt.figure(figsize=(FIG_WIDTH_IN, FIG_HEIGHT_IN))
        gs = fig.add_gridspec(1, len(widths), width_ratios=widths, wspace=0,
                              **dict(MARGINS, left=left, right=right))
        axes = {r: fig.add_subplot(gs[0, i]) for i, r in enumerate(roles) if r is not None}

        # ---- a ----
        ax = axes['a']
        draw_mean_err(ax, summary_a, 'comparison', A_GROUPS, adh_order)
        set_row_labels(ax, adh_order, show=True)
        ax.set_xlabel(A_XLABEL)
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
            p_r = (p_b.xs(r, level='radius') if r in p_b.index.get_level_values('radius')
                   else pd.Series(dtype=float))
            draw_pval_strip(axes[f'b{i}_p'], p_r, adh_order, cmap, norm)
            axes[f'b{i}_p'].set_title('p', fontsize=FONT_SIZE - 1, style='italic')

        # header: panel labels and panel titles (same height)
        first_b, last_b = axes['b0'], axes[f'b{len(radii) - 1}_p']
        add_panel_label(fig, axes['a'], 'a')
        add_panel_label(fig, first_b, 'b', dx=-0.075 if LABEL_B_ROWS else -0.03)
        add_panel_header(fig, axes['a'], axes['a_p'], A_HEADER)
        add_panel_header(fig, first_b, last_b, B_HEADER)

        # footer: group legend (left) and p-value legend (right)
        add_group_legend(fig, axes['a'].get_position().x0 - 0.05, FOOTER_Y)
        add_pval_legend(fig, last_b.get_position().x1, FOOTER_Y)
        return fig

    return balanced_figure(draw), radii, ranking


if __name__ == '__main__':
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    fig, radii, ranking = build_figure()
    ranking.rename('mean_abs_cohen_d').to_csv(f'{OUTPUT_BASENAME}_radius_ranking.csv')
    for fmt in OUTPUT_FORMATS:
        path = f'{OUTPUT_BASENAME}.{fmt}'
        fig.savefig(path, dpi=PNG_DPI if fmt == 'png' else None)
        print(f'Saved: {path}')
    plt.close(fig)
