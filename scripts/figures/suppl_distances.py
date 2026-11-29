"""
Supplementary figures for panel a of Figures 2 and 3: matrix distances for every
cell type x homology dimension (Figures 2a / 3a only show Complete aggregate, H0).

Two figures, each one row of 6 panels (adh_comb on the shared y-axis, 125 rows), in
this order: Compl. aggr.-H0, Compl. aggr.-H1, A-H0, A-H1, B-H0, B-H1.

    samemean     (suppl. of Fig. 2a): per adh_comb, mean +- error of the homo-homo and
                 hetero-hetero distance distributions, plus a box coloured by the p-value
                 of the Mann-Whitney test homo-homo < hetero-hetero.
                 Data: Output/tda_same_mean/5x5x5/matrix_distances.csv
                 Test: scripts/stat_samemean_distance/stattest_samemean_distances_5x5x5.py
    heritability (suppl. of Fig. 3a): per adh_comb, mean +- error of the homo and hetero
                 parent-f1 distance distributions, plus a box coloured by the p-value of
                 the Mann-Whitney test homo < hetero (parent-f1).
                 Data: Output/tda_heritability/5x5x5/matrix_distances.csv (~21 GB)
                 Test: scripts/stat_heritability_distance/stattest_heritability_5x5x5_distances.py

The distance CSVs are streamed block by block and reduced to running sums
(count / sum / sum of squares) per (celltype, dimension, adh_comb, group). The small
summaries (mean / sd / n) are cached next to the figures; delete them or set
FORCE_RECOMPUTE = True to rebuild.

The drawing helpers (row guides, mean +- error bars, p-value strips) are imported from
figure2.py, so the style is the same as in the article figures.

Run with the stats environment (needs pyarrow):
    /home/adminc/anaconda3/envs/stats_env/bin/python scripts/figures/suppl_distances.py
"""
import time
from pathlib import Path

import numpy as np
import matplotlib as mpl
mpl.use('Agg')  # headless rendering
import matplotlib.pyplot as plt
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as pv
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# importing figure2 also applies its rcParams (fonts, line widths, ...)
from figure2 import (adh_sort_key, add_error, draw_mean_err, draw_pval_strip,
                     pval_cmap_and_norm, set_row_labels, ALPHA, ERR_LINEWIDTH,
                     FONT_SIZE, GROUP_COLORS, GROUP_LABELS, PANEL_LABEL_SIZE,
                     PVAL_NS_COLOR, PVAL_SIG_COLOR, TITLE_SIZE)

# ===================== CONFIG =====================
ROOT = Path('/home/adminc/Documents/admin_cc3d')

# panels, left to right: (celltype, dimension index, title)
PANELS = [('X', 0, r'Compl. aggr.-$H_0$'),
          ('X', 1, r'Compl. aggr.-$H_1$'),
          ('A', 0, r'A-$H_0$'),
          ('A', 1, r'A-$H_1$'),
          ('B', 0, r'B-$H_0$'),
          ('B', 1, r'B-$H_1$')]

ANALYSES = {
    'samemean': dict(
        distances_csv=ROOT / 'Output/tda_same_mean/5x5x5/matrix_distances.csv',
        mw_csv=ROOT / 'Figures/stats/4_samemean_distances/5x5x5/mw_results.csv',
        mw_test='homo-homo < hetero-hetero',
        dim_labels={0: 'h0', 1: 'h1'},          # 'dimension' values in the CSVs
        group_col='comparison',
        groups=['homo-homo', 'hetero-hetero'],  # top to bottom inside each row
        extra_filter={},                        # column -> required value
        xlabel='Distance',
        output='suppl_samemean_distances'),
    'heritability': dict(
        distances_csv=ROOT / 'Output/tda_heritability/5x5x5/matrix_distances.csv',
        mw_csv=ROOT / 'Figures/stats/6_heritability_distances/5x5x5/mw_results.csv',
        mw_test='homo < hetero (parent-f1)',
        dim_labels={0: 'dim0', 1: 'dim1'},
        group_col='morphospace_type',
        groups=['homo', 'hetero'],
        extra_filter={'cohort-comparison': 'parent-f1'},
        xlabel='Distance',
        output='suppl_heritability_distances'),
}
BUILD = ['samemean', 'heritability']   # which figures to build

# --- physical size (inches); same width / height as Figures 2 and 3 ---
FIG_WIDTH_IN = 7.2
FIG_HEIGHT_IN = 9.4
DATA_W = 1.0
PVAL_W = 0.09
GAP_PVAL = 0.03          # data axis -> its p-value strip
GAP_PANEL = 0.22         # between consecutive panels (holds the x tick labels)
LABEL_ALL_ROWS = False   # True = adh_comb labels left of every panel (needs a larger GAP_PANEL)
MARGINS = dict(left=0.085, right=0.995, bottom=0.07, top=0.935)  # left/right: starting guess
SIDE_MARGIN_IN = 0.15    # blank space left of / right of the content (None = keep MARGINS)
FOOTER_Y = 0.012         # legends, below the x-axis labels
HEADER_DY = 0.02         # panel titles: height above the axes (figure fraction)
LETTER_DY = 0.042        # panel letters: own line above the titles (figure fraction)

OUT_DIR = ROOT / 'Figures/suppl_figures'
OUTPUT_FORMATS = ['pdf', 'png']
PNG_DPI = 600
FORCE_RECOMPUTE = False
CSV_BLOCK_SIZE = 64 << 20   # bytes per streamed block
# ==================================================


# =============================================================================
# data: streamed summary (mean / sd / n) cached as a small CSV
# =============================================================================
def build_summary(cfg):
    """Streams cfg['distances_csv'] block by block, keeping the rows of the wanted
    dimensions / groups / extra filters, and reduces each block to count / sum / sum of
    squares per (celltype, dimension, adh_comb, group). Memory ~ one block."""
    gcol = cfg['group_col']
    keys = ['celltype', 'dimension', 'adh_comb', gcol]
    str_cols = keys + list(cfg['extra_filter'])
    reader = pv.open_csv(
        cfg['distances_csv'],
        read_options=pv.ReadOptions(block_size=CSV_BLOCK_SIZE),
        convert_options=pv.ConvertOptions(
            include_columns=str_cols + ['distance'],
            column_types={**{c: pa.string() for c in str_cols}, 'distance': pa.float64()}))

    dims = pa.array(list(cfg['dim_labels'].values()))
    groups = pa.array(cfg['groups'])
    celltypes = pa.array(sorted({ct for ct, _, _ in PANELS}))
    acc, n_rows, t0 = None, 0, time.time()
    for i, batch in enumerate(reader):
        n_rows += batch.num_rows
        keep = pc.and_(pc.and_(pc.is_in(batch['dimension'], value_set=dims),
                               pc.is_in(batch[gcol], value_set=groups)),
                       pc.is_in(batch['celltype'], value_set=celltypes))
        for col, val in cfg['extra_filter'].items():
            keep = pc.and_(keep, pc.equal(batch[col], val))
        sub = batch.filter(keep)
        if sub.num_rows:
            d = sub['distance']
            tbl = pa.table({**{k: sub[k] for k in keys},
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
        raise ValueError(f'No rows matched the filters in {cfg["distances_csv"]}')
    n = acc['n']
    mean = acc['s'] / n
    var = (acc['ss'] - acc['s'] ** 2 / n) / (n - 1)
    out = pd.DataFrame({'mean': mean, 'std': np.sqrt(var.clip(lower=0)),
                        'count': n.astype(int)}).reset_index()
    print(f'Done: {n_rows / 1e6:.0f} M rows in {time.time() - t0:.0f} s')
    return out


def load_summary(name, cfg):
    path = OUT_DIR / f'{cfg["output"]}_summary.csv'
    if path.exists() and not FORCE_RECOMPUTE:
        print(f'Using cached summary: {path}')
        return pd.read_csv(path, dtype={'adh_comb': str, 'celltype': str, 'dimension': str})
    print(f'Building {path.name} (streaming {cfg["distances_csv"]}) ...')
    df = build_summary(cfg)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False)
    print(f'Saved: {path}')
    return df


def load_pvals(cfg):
    """Mann-Whitney p-values, indexed by (celltype-dim, adh_comb)."""
    mw = pd.read_csv(cfg['mw_csv'], dtype={'adh_comb': str})
    mw = mw[mw['test'] == cfg['mw_test']]
    if mw.empty:
        raise ValueError(f'No Mann-Whitney rows for {cfg["mw_test"]!r} in {cfg["mw_csv"]}')
    return mw.set_index(['celltype-dim', 'adh_comb'])['p_value']


# =============================================================================
# drawing
# =============================================================================
def column_layout():
    """Width ratios for: [(data, gap, p, gapP) * 6] without the trailing gap."""
    widths, roles = [], []
    for i in range(len(PANELS)):
        widths += [DATA_W, GAP_PVAL, PVAL_W]
        roles += [f'd{i}', None, f'p{i}']
        if i < len(PANELS) - 1:
            widths.append(GAP_PANEL)
            roles.append(None)
    return widths, roles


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


def add_legends(fig, groups, x_left, x_right):
    lines = [Line2D([0], [0], marker='o', ls='-', lw=ERR_LINEWIDTH * 1.5, ms=3,
                    color=GROUP_COLORS[g], label=GROUP_LABELS[g]) for g in groups]
    fig.legend(handles=lines, loc='lower left', bbox_to_anchor=(x_left, FOOTER_Y),
               ncol=len(lines), frameon=False, handlelength=1.4, handletextpad=0.3,
               columnspacing=1.2, borderaxespad=0)
    boxes = [Patch(facecolor=PVAL_SIG_COLOR, edgecolor='none', label=f'$p \\leq {ALPHA:g}$'),
             Patch(facecolor=PVAL_NS_COLOR, edgecolor='none', label=f'$p > {ALPHA:g}$')]
    fig.legend(handles=boxes, loc='lower right', bbox_to_anchor=(x_right, FOOTER_Y),
               ncol=len(boxes), frameon=False, handlelength=1.0, handleheight=1.0,
               handletextpad=0.3, columnspacing=1.2, borderaxespad=0)


def build_figure(name, cfg):
    summary = add_error(load_summary(name, cfg))
    pvals = load_pvals(cfg)
    adh_order = sorted(summary['adh_comb'].unique(), key=adh_sort_key)
    gcol = cfg['group_col']

    # checks: every panel has every adh_comb x group, and a p-value per adh_comb
    for ct, dim, title in PANELS:
        dl = cfg['dim_labels'][dim]
        sub = summary[(summary['celltype'] == ct) & (summary['dimension'] == dl)]
        n_exp = len(adh_order) * len(cfg['groups'])
        if len(sub) != n_exp:
            print(f'WARNING {name} {ct}-{dl}: {len(sub)} adh_comb x group summaries, expected {n_exp}')
        ctdim = f'{ct}-{dl}'
        n_p = (pvals.xs(ctdim, level='celltype-dim').reindex(adh_order).notna().sum()
               if ctdim in pvals.index.get_level_values(0) else 0)
        if n_p != len(adh_order):
            print(f'WARNING {name} {ctdim}: {n_p} p-values, expected {len(adh_order)}')

    widths, roles = column_layout()
    cmap, norm = pval_cmap_and_norm()

    def draw(left, right):
        fig = plt.figure(figsize=(FIG_WIDTH_IN, FIG_HEIGHT_IN))
        gs = fig.add_gridspec(1, len(widths), width_ratios=widths, wspace=0,
                              **dict(MARGINS, left=left, right=right))
        axes = {r: fig.add_subplot(gs[0, i]) for i, r in enumerate(roles) if r is not None}

        for i, (ct, dim, title) in enumerate(PANELS):
            dl = cfg['dim_labels'][dim]
            ax, ax_p = axes[f'd{i}'], axes[f'p{i}']
            sub = summary[(summary['celltype'] == ct) & (summary['dimension'] == dl)]
            draw_mean_err(ax, sub, gcol, cfg['groups'], adh_order)
            set_row_labels(ax, adh_order, show=(i == 0 or LABEL_ALL_ROWS))
            ax.set_xlabel(cfg['xlabel'])
            ctdim = f'{ct}-{dl}'
            p = (pvals.xs(ctdim, level='celltype-dim')
                 if ctdim in pvals.index.get_level_values(0) else pd.Series(dtype=float))
            draw_pval_strip(ax_p, p, adh_order, cmap, norm)
            ax_p.set_title('p', fontsize=FONT_SIZE - 1, style='italic')

            # panel title centred over data axis + p strip; panel letter at its left
            x0, x1 = ax.get_position().x0, ax_p.get_position().x1
            y_head = MARGINS['top'] + HEADER_DY
            fig.text((x0 + x1) / 2, y_head, title, ha='center', va='bottom',
                     fontsize=TITLE_SIZE)
            dx = -0.075 if (i == 0 or LABEL_ALL_ROWS) else -0.03
            fig.text(x0 + dx, MARGINS['top'] + LETTER_DY, 'abcdefghij'[i], ha='left', va='bottom',
                     fontsize=PANEL_LABEL_SIZE, fontweight='bold')

        add_legends(fig, cfg['groups'], axes['d0'].get_position().x0 - 0.05,
                    axes[f'p{len(PANELS) - 1}'].get_position().x1)
        return fig

    return balanced_figure(draw)


if __name__ == '__main__':
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for name in BUILD:
        cfg = ANALYSES[name]
        fig = build_figure(name, cfg)
        for fmt in OUTPUT_FORMATS:
            path = OUT_DIR / f'{cfg["output"]}.{fmt}'
            fig.savefig(path, dpi=PNG_DPI if fmt == 'png' else None)
            print(f'Saved: {path}')
        plt.close(fig)
