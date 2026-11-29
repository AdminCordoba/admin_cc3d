"""
Figure 3 (same layout as Figure 2, heritability data).

Layout (one tall row; adh_comb on the shared y-axis, 125 rows):
    a: heritability matrix distances (X-dim0), parent-f1 comparison only.
       Per adh_comb, mean +- error of the homo and hetero parent-f1 distance
       distributions, plus a box coloured by the p-value of the Mann-Whitney test
       homo < hetero (parent-f1).
    b: heritability of topological variability (B_CELLTYPE, H_B_DIMENSION), split into
       radius sub-panels. Per adh_comb and radius, the mean over the 10 hetero replicates
       of theta_hat +- SD across replicates, where
           theta = log(Var(child|hetero) / Var(parent|hetero))
                 - log(Var(child|homo)   / Var(parent|homo)),
       plus one box per adh_comb: orange if that mean theta_hat > 0, grey if <= 0, with an
       asterisk beside it when at least one of the 10 replicate bootstrap tests
       (H1: theta > 0) gives p <= ALPHA_B. Results from
       scripts/stat_heritability_topvar/bootstrap_varratio_heritability_5x5x5_byradius.py.
       Only the N_RADII_B radii with the most tests with p < ALPHA_B are shown
       (B_RANK_COL; over all adh_combs and replicates), unless B_RADII fixes them.

matrix_distances.csv is ~21 GB (more than the available RAM), so it is streamed in
blocks and reduced on the fly to running sums (count / sum / sum of squares) per
(adh_comb, morphospace_type). The resulting small summary (mean / sd / n) is cached
next to the figure; delete it or set FORCE_RECOMPUTE = True to rebuild.

Run with the stats environment (needs pyarrow):
    /home/adminc/anaconda3/envs/stats_env/bin/python scripts/figures/figure3.py
"""
import time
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
DIST_DIMENSION = 'dim0'     # label in matrix_distances.csv
CTDIM_LABEL = 'X-dim0'      # 'celltype-dim' in mw_results.csv and figure title
COHORT_COMPARISON = 'parent-f1'

# --- panel a: heritability distances ---
DISTANCES_CSV = '/home/adminc/Documents/admin_cc3d/Output/tda_heritability/5x5x5/matrix_distances.csv'
MW_RESULTS_CSV = '/home/adminc/Documents/admin_cc3d/Figures/stats/6_heritability_distances/5x5x5/mw_results.csv'
MW_TEST = f'homo < hetero ({COHORT_COMPARISON})'
A_GROUPS = ['homo', 'hetero']   # top to bottom inside each row (morphospace_type)
A_XLABEL = 'Distance'
A_HEADER = 'Distance,\nComplete aggr., $H_0$'   # short form: the full one does not fit
FIG_TITLE = None          # figure-level title; None = no title
FIG_TITLE_SIZE = 10

# --- panel b: bootstrap test of the variance ratio child/parent (theta) ---
B_RESULTS_CSV = ('/home/adminc/Documents/admin_cc3d/Figures/stats/7_heritability_topo_bd/'
                 '5x5x5/bootstrap_varratio/bootstrap_varratio_replicate.csv')
B_CELLTYPE = 'A'
B_DIMENSION = 0
B_TITLE = r'Cell type A, $H_0$'
B_HEADER = (r'Differences in variance ratio ($F_1/\mathrm{Parent}$) between heterogeneous '
            'and homogeneous\n' r'conditions (mean $\hat\theta$ over hetero replicates)')
B_XLABEL = r'$\hat\theta$'
B_P_COL = 'p_value'      # p-value in the strips: 'p_value' (raw) or 'p_adj_bh'
B_RANK_COL = 'p_value'   # p-value used to rank the radii
ALPHA_B = 0.05
N_RADII_B = 4            # radius sub-panels shown (the most significant radii)
B_RADII = None           # e.g. [7.0, 7.5] to fix them by hand; None = automatic
B_COLOR = '0.15'
B_ZERO_LINE_COLOR = '0.45'
B_MISSING_COLOR = 'white' # boxes of untested groups (constant or near-constant Betti)
# boxes of panel b: sign of the mean theta_hat (not significance);
# asterisk = at least one replicate with p <= ALPHA_B
THETA_POS_COLOR = 'darkorange'   # theta_hat > 0
THETA_NONPOS_COLOR = '0.6'       # theta_hat <= 0
SIG_MARKER_COLOR = 'black'
SIG_MARKER_SIZE = 2.6            # points
SIG_MARKER_WIDTH = 0.35
LABEL_B_ROWS = True      # repeat the adh_comb labels at the left of panel b

# --- error bars: 'sd' (spread of the distribution), 'sem' or 'ci95' ---
ERROR_KIND = 'sd'

# --- colours ---
GROUP_COLORS = {'homo': 'dodgerblue', 'hetero': 'limegreen'}
GROUP_LABELS = {'homo': 'homo', 'hetero': 'hetero'}

# p-value boxes: binary, significant (p <= ALPHA) vs not significant (same as Figure 2)
ALPHA = 0.05
PVAL_SIG_COLOR = 'red'
PVAL_NS_COLOR = 'yellow'
ROW_HEADER = r'$J_{aa},\ J_{ab},\ J_{bb}$'   # header above the adh_comb tick labels
ROW_HEADER_SIZE = 4.5
PVAL_BOX_EDGE = 'white'
PVAL_BOX_EDGE_WIDTH = 0.3

# --- markers / error bars ---
DODGE = 0.2
MARKER_SIZE = 1.6
ERR_LINEWIDTH = 0.5
CAPSIZE = 0

# --- row guides ---
BLOCK_SEPARATORS = True
BLOCK_LINE_COLOR = '0.6'
BLOCK_LINE_WIDTH = 0.4
ROW_GRID = True
ROW_GRID_COLOR = '0.92'
ROW_GRID_WIDTH = 0.3

# --- physical size (inches), identical to Figure 2 ---
FIG_WIDTH_IN = 7.2
FIG_HEIGHT_IN = 9.4
DATA_W = 1.0
PVAL_W = 0.09
B_PVAL_W = PVAL_W        # 1-box strip of panel b
GAP_PVAL = 0.03
GAP_RADIUS = 0.14
GAP_AB = 0.7 
MARGINS = dict(left=0.085, right=0.995, bottom=0.085, top=0.935)  # left/right: starting guess
SIDE_MARGIN_IN = 0.15    # blank space left of / right of the content (None = keep MARGINS)
FOOTER_Y = 0.012

FONT_FAMILY = ['Arial', 'Helvetica', 'DejaVu Sans']
FONT_SIZE = 7
TITLE_SIZE = 8
YTICK_SIZE = 3.6
PANEL_LABEL_SIZE = 12

OUTPUT_DIR = Path('/home/adminc/Documents/admin_cc3d/Figures/article_figures')
OUTPUT_BASENAME = str(OUTPUT_DIR / 'figure3')
OUTPUT_FORMATS = ['pdf', 'svg', 'png']
PNG_DPI = 600
A_SUMMARY_CSV = OUTPUT_DIR / 'figure3_panel_a_summary.csv'
B_SUMMARY_CSV = OUTPUT_DIR / 'figure3_panel_b_summary.csv'   # written (not cached): small
FORCE_RECOMPUTE = False
CSV_BLOCK_SIZE = 64 << 20   # bytes per streamed block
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
# data: streamed summary (mean / sd / n) cached as a small CSV
# =============================================================================
def build_panel_a_summary():
    """Streams DISTANCES_CSV block by block. Only rows of CELLTYPE / DIST_DIMENSION /
    COHORT_COMPARISON are kept, and each block is immediately reduced to
    count / sum / sum of squares per (adh_comb, morphospace_type), so memory use
    stays at roughly one block regardless of file size."""
    keys = ['adh_comb', 'morphospace_type']
    str_cols = keys + ['celltype', 'dimension', 'cohort-comparison']
    reader = pv.open_csv(
        DISTANCES_CSV,
        read_options=pv.ReadOptions(block_size=CSV_BLOCK_SIZE),
        convert_options=pv.ConvertOptions(
            include_columns=str_cols + ['distance'],
            column_types={**{c: pa.string() for c in str_cols}, 'distance': pa.float64()}))

    acc = None
    n_rows, t0 = 0, time.time()
    for i, batch in enumerate(reader):
        n_rows += batch.num_rows
        keep = pc.and_(pc.and_(pc.equal(batch['celltype'], CELLTYPE),
                               pc.equal(batch['dimension'], DIST_DIMENSION)),
                       pc.equal(batch['cohort-comparison'], COHORT_COMPARISON))
        sub = batch.filter(keep)
        if sub.num_rows:
            d = sub['distance']
            tbl = pa.table({'adh_comb': sub['adh_comb'],
                            'morphospace_type': sub['morphospace_type'],
                            'distance': d, 'distance_sq': pc.multiply(d, d)})
            part = (tbl.group_by(keys)
                       .aggregate([('distance', 'count'), ('distance', 'sum'),
                                   ('distance_sq', 'sum')])
                       .to_pandas()
                       .set_index(keys))
            part.columns = ['n', 's', 'ss']
            acc = part if acc is None else acc.add(part, fill_value=0)
        if i % 50 == 0:
            print(f'  block {i}: {n_rows / 1e6:.0f} M rows read, {time.time() - t0:.0f} s',
                  flush=True)

    if acc is None:
        raise ValueError('No rows matched the CELLTYPE / DIST_DIMENSION / COHORT_COMPARISON filter.')
    n = acc['n']
    mean = acc['s'] / n
    var = (acc['ss'] - acc['s'] ** 2 / n) / (n - 1)
    out = pd.DataFrame({'mean': mean, 'std': np.sqrt(var.clip(lower=0)),
                        'count': n.astype(int)}).reset_index()
    print(f'Done: {n_rows / 1e6:.0f} M rows in {time.time() - t0:.0f} s')
    return out


def cached(path, builder):
    if path.exists() and not FORCE_RECOMPUTE:
        print(f'Using cached summary: {path}')
        return pd.read_csv(path, dtype={'adh_comb': str})
    print(f'Building {path.name} (streaming {DISTANCES_CSV}) ...')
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
    mw = mw[(mw['celltype-dim'] == CTDIM_LABEL) & (mw['test'] == MW_TEST)]
    if mw.empty:
        raise ValueError(f'No Mann-Whitney rows for {CTDIM_LABEL} / {MW_TEST!r}')
    return summary, mw.set_index('adh_comb')['p_value']


def load_panel_b():
    """Per-replicate results of B_CELLTYPE / B_DIMENSION. Untested groups (status != 'ok')
    get NaN theta / p-value. rep_idx = 0..9 inside each adh_comb (replicate ids are unique
    across adh_combs)."""
    cols = ['adh_comb', 'celltype', 'dimension', 'radius', 'morphospace_replicate', 'status',
            'theta_hat', 'p_value', 'p_adj_bh']
    df = pd.read_csv(B_RESULTS_CSV, usecols=cols,
                     dtype={'adh_comb': str, 'celltype': str, 'morphospace_replicate': str})
    df = df[(df['celltype'] == B_CELLTYPE) & (df['dimension'] == B_DIMENSION)].copy()
    df.loc[~df['status'].eq('ok'), ['theta_hat', 'p_value', 'p_adj_bh']] = np.nan
    df['rep_idx'] = (df.groupby('adh_comb')['morphospace_replicate']
                     .rank(method='dense').astype(int) - 1)
    return df


def rank_radii_b(df):
    """Number of tests with B_RANK_COL < ALPHA_B per radius (most significant first)."""
    return ((df[B_RANK_COL] < ALPHA_B).groupby(df['radius']).sum()
            .sort_values(ascending=False, kind='stable'))


def summarise_b(df):
    """Mean of theta_hat over the hetero replicates +- SD across replicates."""
    g = df.groupby(['adh_comb', 'radius'])['theta_hat']
    return pd.DataFrame({'mean': g.mean(), 'err': g.std(ddof=1), 'n_tested': g.count()}).reset_index()


# =============================================================================
# drawing (same helpers as Figure 2)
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
    ax.set_ylim(n - 0.5, -0.5)   # first adh_comb on top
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


def draw_theta_mean(ax, summary, adh_order):
    """Mean theta_hat +- SD across hetero replicates, one bar per adh_comb."""
    row = {a: i for i, a in enumerate(adh_order)}
    d = summary.dropna(subset=['mean'])
    ax.errorbar(d['mean'], d['adh_comb'].map(row), xerr=d['err'].fillna(0.0), fmt='o',
                ms=MARKER_SIZE, color=B_COLOR, mec='none', elinewidth=ERR_LINEWIDTH,
                capsize=CAPSIZE, zorder=2)
    ax.axvline(0, color=B_ZERO_LINE_COLOR, lw=0.5, ls='--', zorder=1)
    style_rows(ax, adh_order)


def draw_theta_sign_strip(ax, df_r, adh_order):
    """One box per adh_comb coloured by the sign of the mean theta_hat over the hetero
    replicates (B_MISSING_COLOR = no replicate tested), plus an asterisk to its right
    when at least one replicate has B_P_COL <= ALPHA_B."""
    mean = df_r.groupby('adh_comb')['theta_hat'].mean().reindex(adh_order).to_numpy()
    any_sig = ((df_r[B_P_COL] <= ALPHA_B).groupby(df_r['adh_comb']).any()
               .reindex(adh_order, fill_value=False).to_numpy(dtype=bool))
    vals = np.where(np.isnan(mean), np.nan, (mean > 0).astype(float))[:, None]
    cmap = ListedColormap([THETA_NONPOS_COLOR, THETA_POS_COLOR])
    cmap.set_bad(B_MISSING_COLOR)
    ax.pcolormesh(np.array([0, 1]), np.arange(len(adh_order) + 1) - 0.5,
                  np.ma.masked_invalid(vals), cmap=cmap, norm=mcolors.Normalize(vmin=0, vmax=1),
                  edgecolors=PVAL_BOX_EDGE, linewidth=PVAL_BOX_EDGE_WIDTH)
    rows = np.flatnonzero(any_sig)
    ax.plot(np.full(len(rows), 1.6), rows, ls='none', marker=(6, 2, 0), ms=SIG_MARKER_SIZE,
            mec=SIG_MARKER_COLOR, mew=SIG_MARKER_WIDTH, zorder=3, clip_on=False)
    ax.set_xlim(0, 1)
    ax.set_ylim(len(adh_order) - 0.5, -0.5)
    ax.set_xticks([])
    ax.tick_params(axis='y', left=False, labelleft=False)
    for sp in ax.spines.values():
        sp.set_visible(False)


def column_layout(n_sub_b):
    """Width ratios for: [a_data, a_p, gapAB, (b_data, b_p, gapR) * n ...]."""
    widths, roles = [DATA_W, GAP_PVAL, PVAL_W, GAP_AB], ['a', None, 'a_p', None]
    for i in range(n_sub_b):
        widths += [DATA_W, GAP_PVAL, B_PVAL_W]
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


LEGEND_ROW_DY = 0.016   # vertical distance between the two footer legend rows
LINE_KW = dict(frameon=False, handlelength=1.4, handletextpad=0.3, columnspacing=1.2,
               borderaxespad=0)
BOX_KW = dict(frameon=False, handlelength=1.0, handleheight=1.0, handletextpad=0.3,
              columnspacing=1.2, borderaxespad=0)


def mean_sd_handle(color, label):
    return Line2D([0], [0], marker='o', ls='-', lw=ERR_LINEWIDTH * 1.5, ms=3,
                  color=color, label=label)


def add_panel_a_legend(fig, x, y):
    """Under panel a, left-aligned: homo / hetero mean +- error (top), p boxes (bottom)."""
    lines = [mean_sd_handle(GROUP_COLORS[g], f'{GROUP_LABELS[g]} (a)') for g in A_GROUPS]
    boxes = [Patch(facecolor=PVAL_SIG_COLOR, edgecolor='none', label=f'$p \\leq {ALPHA:g}$ (a)'),
             Patch(facecolor=PVAL_NS_COLOR, edgecolor='none', label=f'$p > {ALPHA:g}$ (a)')]
    fig.legend(handles=lines, loc='lower left', bbox_to_anchor=(x, y + LEGEND_ROW_DY),
               ncol=len(lines), **LINE_KW)
    fig.legend(handles=boxes, loc='lower left', bbox_to_anchor=(x, y),
               ncol=len(boxes), **BOX_KW)


def add_panel_b_legend(fig, x, y):
    """Under panel b, right-aligned: mean theta +- SD (top), sign boxes + asterisk (bottom)."""
    lines = [mean_sd_handle(B_COLOR, r'mean $\hat\theta \pm$ SD across hetero replicates (b)')]
    boxes = [Patch(facecolor=THETA_POS_COLOR, edgecolor='none', label=r'mean $\hat\theta > 0$ (b)'),
             Patch(facecolor=THETA_NONPOS_COLOR, edgecolor='none', label=r'mean $\hat\theta \leq 0$ (b)'),
             Line2D([0], [0], ls='none', marker=(6, 2, 0), ms=SIG_MARKER_SIZE * 1.6,
                    mec=SIG_MARKER_COLOR, mew=SIG_MARKER_WIDTH * 1.4,
                    label=f'$\\geq$1 replicate $p \\leq {ALPHA_B:g}$ (b)'),
             Patch(facecolor=B_MISSING_COLOR, edgecolor='0.5', linewidth=0.4,
                   label='not tested (b)')]
    fig.legend(handles=lines, loc='lower right', bbox_to_anchor=(x, y + LEGEND_ROW_DY),
               ncol=len(lines), **LINE_KW)
    fig.legend(handles=boxes, loc='lower right', bbox_to_anchor=(x, y),
               ncol=len(boxes), **BOX_KW)


# =============================================================================
def build_figure():
    summary_a, p_a = load_panel_a()
    adh_order = sorted(summary_a['adh_comb'].unique(), key=adh_sort_key)
    missing_p = set(adh_order) - set(p_a.index)
    if missing_p:
        print(f'WARNING: no Mann-Whitney p-value for {sorted(missing_p)}')

    df_b = load_panel_b()
    missing_b = set(adh_order) - set(df_b['adh_comb'])
    if missing_b:
        raise ValueError(f'adh_combs missing from panel b data: {sorted(missing_b)}')
    ranking = rank_radii_b(df_b)
    radii = sorted(B_RADII if B_RADII is not None else ranking.index[:N_RADII_B].tolist())
    print(f'Tests with {B_RANK_COL} < {ALPHA_B} per radius (panel b), top 8:')
    print(ranking.head(8).to_string())
    print(f'Radii shown in panel b: {radii}')
    summary_b = summarise_b(df_b)

    widths, roles = column_layout(len(radii))
    cmap, norm = pval_cmap_and_norm()

    def draw(left, right):
        fig = plt.figure(figsize=(FIG_WIDTH_IN, FIG_HEIGHT_IN))
        gs = fig.add_gridspec(1, len(widths), width_ratios=widths, wspace=0,
                              **dict(MARGINS, left=left, right=right))
        axes = {r: fig.add_subplot(gs[0, i]) for i, r in enumerate(roles) if r is not None}

        # ---- a ----
        ax = axes['a']
        draw_mean_err(ax, summary_a, 'morphospace_type', A_GROUPS, adh_order)
        set_row_labels(ax, adh_order, show=True)
        ax.set_xlabel(A_XLABEL)
        draw_pval_strip(axes['a_p'], p_a, adh_order, cmap, norm)
        axes['a_p'].set_title('p', fontsize=FONT_SIZE - 1, style='italic')

        # ---- b ----
        for i, r in enumerate(radii):
            ax = axes[f'b{i}']
            draw_theta_mean(ax, summary_b[np.isclose(summary_b['radius'], r)], adh_order)
            set_row_labels(ax, adh_order, show=(i == 0 and LABEL_B_ROWS))
            ax.set_title(f'r = {r:g}')
            ax.set_xlabel(B_XLABEL)
            draw_theta_sign_strip(axes[f'b{i}_p'], df_b[np.isclose(df_b['radius'], r)],
                                  adh_order)
            axes[f'b{i}_p'].set_title(r'$\hat\theta$', fontsize=FONT_SIZE - 1)

        # header: panel labels, figure title, panel titles (same height)
        first_b, last_b = axes['b0'], axes[f'b{len(radii) - 1}_p']
        add_panel_label(fig, axes['a'], 'a')
        add_panel_label(fig, first_b, 'b', dx=-0.075 if LABEL_B_ROWS else -0.03)
        if FIG_TITLE:
            fig.text((left + right) / 2, MARGINS['top'] + 0.055, FIG_TITLE,
                     ha='center', va='top', fontsize=FIG_TITLE_SIZE, fontweight='bold')
        add_panel_header(fig, axes['a'], axes['a_p'], A_HEADER)
        add_panel_header(fig, first_b, last_b, f'{B_HEADER}, {B_TITLE}')

        # footer: legend of each panel under that panel
        add_panel_a_legend(fig, axes['a'].get_position().x0 - 0.05, FOOTER_Y)
        add_panel_b_legend(fig, last_b.get_position().x1, FOOTER_Y)
        return fig

    fig = balanced_figure(draw)
    summary_b[summary_b['radius'].isin(radii)].to_csv(B_SUMMARY_CSV, index=False)
    print(f'Saved: {B_SUMMARY_CSV}')
    return fig, ranking


if __name__ == '__main__':
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    fig, ranking = build_figure()
    ranking.rename(f'n_{B_RANK_COL}_lt_{ALPHA_B}').to_csv(f'{OUTPUT_BASENAME}_radius_ranking.csv')
    for fmt in OUTPUT_FORMATS:
        path = f'{OUTPUT_BASENAME}.{fmt}'
        fig.savefig(path, dpi=PNG_DPI if fmt == 'png' else None)
        print(f'Saved: {path}')
    plt.close(fig)
