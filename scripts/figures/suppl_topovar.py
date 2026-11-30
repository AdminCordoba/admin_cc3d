"""
Supplementary material for panel b of Figures 2 and 3: topological variability along
radii for every cell type x homology dimension (Fig. 2b only shows Complete aggregate-H0
and Fig. 3b only A-H0, each at 4 selected radii).

For each analysis and each of the 6 cell type x dimension combinations
(Compl. aggr.-H0, Compl. aggr.-H1, A-H0, A-H1, B-H0, B-H1) two outputs are written:

  1. Supplementary figure (one page): heatmap with adh_comb on the y-axis (125 rows)
     and radius on the x-axis (every radius), so the whole radius range fits on a page.
        samemean     (suppl. of Fig. 2b): colour = signed Cohen's d of the Betti number,
                     (mean hetero - mean homo) / pooled SD; dot = Conover p <= ALPHA.
        heritability (suppl. of Fig. 3b): colour = mean theta_hat over the hetero
                     replicates; dot = at least one replicate bootstrap test
                     (H1: theta > 0) with p <= ALPHA.
     White = not tested. The colour scale is symmetric and shared by the 6 heatmaps of
     an analysis (clipped at the COLOR_PERCENTILE of |value|).

  2. Supplementary data (multi-page PDF, not a numbered figure): the per-radius
     sub-panels of Fig. 2b / 3b for every radius, RADII_PER_PAGE radii per page.
        samemean:     mean +- SD of the homo and hetero Betti numbers + Conover p strip.
        heritability: mean theta_hat +- SD across hetero replicates + sign box/asterisk.

Data / tests:
    samemean:     Output/tda_same_mean/5x5x5/bettifrombd_05radii_rmax.csv
                  scripts/stat_samemean_topvar/Conover_samemean_birthdeath_5x5x5_hpc.r
    heritability: scripts/stat_heritability_topvar/bootstrap_varratio_heritability_5x5x5_byradius.py

The Betti CSV (~0.5 GB) is reduced once to a small summary (mean / sd / n per celltype,
dimension, adh_comb, radius, morphospace_type) cached in OUT_DIR; delete it or set
FORCE_RECOMPUTE = True to rebuild.

Drawing helpers are imported from figure2.py / figure3.py, so the sub-panels look exactly
like the article panels.

Run with the stats environment (needs pyarrow):
    /home/adminc/anaconda3/envs/stats_env/bin/python scripts/figures/suppl_topovar.py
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
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# importing figure2 also applies its rcParams (fonts, line widths, ...)
import figure2 as f2
import figure3 as f3
from figure2 import (adh_sort_key, set_row_labels, ERR_LINEWIDTH, FONT_SIZE,
                     GROUP_COLORS, GROUP_LABELS, PVAL_NS_COLOR, PVAL_SIG_COLOR, TITLE_SIZE)

# ===================== CONFIG =====================
ROOT = Path('/home/adminc/Documents/admin_cc3d')

# (celltype, dimension, title, file tag)
PANELS = [('X', 0, r'Compl. aggr.-$H_0$', 'ComplAggr_H0'),
          ('X', 1, r'Compl. aggr.-$H_1$', 'ComplAggr_H1'),
          ('A', 0, r'A-$H_0$', 'A_H0'),
          ('A', 1, r'A-$H_1$', 'A_H1'),
          ('B', 0, r'B-$H_0$', 'B_H0'),
          ('B', 1, r'B-$H_1$', 'B_H1')]
CELLTYPE_NAMES = {'X': 'Complete aggregate', 'A': 'cell type A', 'B': 'cell type B'}

BETTI_CSV = ROOT / 'Output/tda_same_mean/5x5x5/bettifrombd_05radii_rmax.csv'
CONOVER_CSV = ROOT / 'Figures/stats/5_samemean_topo_bd/5x5x5/radii0_5_rmax/conover_results.csv'
BOOT_CSV = (ROOT / 'Figures/stats/7_heritability_topo_bd/5x5x5/bootstrap_varratio/'
            'bootstrap_varratio_replicate.csv')
B_GROUPS = ['homo', 'hetero']
P_COL_BOOT = 'p_value'   # raw p-value, as in Figure 3b
ALPHA = 0.05
BUILD = ['samemean', 'heritability']

# --- heatmap ---
# diverging: purple (< 0) - light grey (0) - orange (> 0); orange = theta > 0 as in Fig. 3b
DIV_COLORS = ['#5e3c99', '#b2abd2', '#e8e8e8', '#fdb863', '#e66101']
MISSING_COLOR = 'white'
COLOR_PERCENTILE = 98    # |value| percentile (over the 6 heatmaps) where the scale saturates
DOT_SIZE = 1.3           # points
DOT_COLOR = 'black'
DOT_EDGE = 'white'
DOT_EDGE_WIDTH = 0.25
BLOCK_LINE_COLOR = 'black'
BLOCK_LINE_WIDTH = 0.4
RADIUS_MAJOR_TICK = 5    # labelled radius ticks every ... (1 for short ranges, see below)

# --- physical size (inches); same as Figures 2 and 3 ---
FIG_WIDTH_IN = 7.2
FIG_HEIGHT_IN = 9.4
HEAT_MARGINS = dict(left=0.10, right=0.97, bottom=0.11, top=0.935)

# --- multi-page per-radius data ---
RADII_PER_PAGE = 6
DATA_W = 1.0
PVAL_W = 0.09
GAP_PVAL = 0.03
GAP_RADIUS = 0.14
PAGE_MARGINS = dict(left=0.085, right=0.985, bottom=0.085, top=0.935)
LEGEND_ROW_DY = 0.016   # vertical distance between the two footer legend rows
FOOTER_Y = 0.012

OUT_DIR = ROOT / 'Figures/suppl_figures'
OUTPUT_FORMATS = ['pdf', 'png']   # heatmap figures
PNG_DPI = 600
BETTI_SUMMARY_CSV = OUT_DIR / 'suppl_topovar_samemean_betti_summary.csv'
FORCE_RECOMPUTE = False
# ==================================================


# =============================================================================
# data
# =============================================================================
def build_betti_summary():
    cols = ['adh_comb', 'celltype', 'morphospace_type', 'dimension', 'Betti', 'radius']
    table = pv.read_csv(BETTI_CSV, convert_options=pv.ConvertOptions(
        include_columns=cols, column_types={'adh_comb': pa.string(), 'celltype': pa.string()}))
    table = table.filter(pc.is_in(table['morphospace_type'], value_set=pa.array(B_GROUPS)))
    keys = ['celltype', 'dimension', 'adh_comb', 'radius', 'morphospace_type']
    return f2.summarise(table.to_pandas(), keys, 'Betti')


def load_betti_summary():
    if BETTI_SUMMARY_CSV.exists() and not FORCE_RECOMPUTE:
        print(f'Using cached summary: {BETTI_SUMMARY_CSV}')
        df = pd.read_csv(BETTI_SUMMARY_CSV, dtype={'adh_comb': str, 'celltype': str})
    else:
        print(f'Building {BETTI_SUMMARY_CSV.name} from {BETTI_CSV} ...')
        df = build_betti_summary()
        BETTI_SUMMARY_CSV.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(BETTI_SUMMARY_CSV, index=False)
        print(f'Saved: {BETTI_SUMMARY_CSV}')
    df['radius'] = df['radius'].round(3)
    return f2.add_error(df)


def load_conover():
    df = pd.read_csv(CONOVER_CSV, dtype={'adh_comb': str, 'celltype': str})
    df['radius'] = df['radius'].round(3)
    return df[['celltype', 'dimension', 'adh_comb', 'radius', 'p_value']]


def load_boot():
    """Per-replicate bootstrap results; untested groups (status != 'ok') -> NaN."""
    cols = ['adh_comb', 'celltype', 'dimension', 'radius', 'morphospace_replicate', 'status',
            'theta_hat', 'p_value', 'p_adj_bh']
    df = pd.read_csv(BOOT_CSV, usecols=cols,
                     dtype={'adh_comb': str, 'celltype': str, 'morphospace_replicate': str})
    df.loc[~df['status'].eq('ok'), ['theta_hat', 'p_value', 'p_adj_bh']] = np.nan
    df['radius'] = df['radius'].round(3)
    return df


def cohen_d_table(betti):
    """Signed Cohen's d (hetero - homo) / pooled SD per celltype, dimension, adh_comb, radius.
    Both groups constant: 0 if equal means, +-inf if different (saturates the scale)."""
    keys = ['celltype', 'dimension', 'adh_comb', 'radius']
    wide = betti.pivot_table(index=keys, columns='morphospace_type', values=['mean', 'std'])
    diff = wide[('mean', 'hetero')] - wide[('mean', 'homo')]
    sd = np.sqrt((wide[('std', 'hetero')] ** 2 + wide[('std', 'homo')] ** 2) / 2)
    with np.errstate(divide='ignore', invalid='ignore'):
        d = np.where(sd > 0, diff / sd, np.where(diff == 0, 0.0, np.sign(diff) * np.inf))
    return pd.Series(d, index=wide.index, name='value').reset_index()


def heat_table_samemean(betti, con):
    d = cohen_d_table(betti)
    out = d.merge(con, on=['celltype', 'dimension', 'adh_comb', 'radius'], how='left')
    out['sig'] = out['p_value'] <= ALPHA
    return out


def heat_table_heritability(boot):
    keys = ['celltype', 'dimension', 'adh_comb', 'radius']
    g = boot.groupby(keys)
    out = pd.DataFrame({'value': g['theta_hat'].mean(),
                        'sd': g['theta_hat'].std(ddof=1),
                        'n_tested': g['theta_hat'].count(),
                        'n_sig': (boot[P_COL_BOOT] <= ALPHA).groupby(
                            [boot[k] for k in keys]).sum()}).reset_index()
    out['sig'] = out['n_sig'] > 0
    return out


# =============================================================================
# heatmap figure
# =============================================================================
def div_cmap():
    cmap = mcolors.LinearSegmentedColormap.from_list('purple_orange', DIV_COLORS)
    cmap.set_bad(MISSING_COLOR)
    return cmap


def radius_grid(radii):
    """Regular grid from min to max radius (missing radii become white columns)."""
    radii = np.sort(np.unique(radii))
    step = np.min(np.diff(radii)) if len(radii) > 1 else 0.5
    grid = np.round(np.arange(radii[0], radii[-1] + step / 2, step), 3)
    return grid, step


def draw_heatmap(ax, tab, adh_order, vlim):
    grid, step = radius_grid(tab['radius'])
    mat = (tab.pivot_table(index='adh_comb', columns='radius', values='value', dropna=False)
              .reindex(index=adh_order, columns=grid))
    vals = np.clip(mat.to_numpy(dtype=float), -vlim, vlim)   # +-inf -> limits
    x_edges = np.append(grid - step / 2, grid[-1] + step / 2)
    y_edges = np.arange(len(adh_order) + 1) - 0.5
    mesh = ax.pcolormesh(x_edges, y_edges, np.ma.masked_invalid(vals), cmap=div_cmap(),
                         norm=mcolors.Normalize(-vlim, vlim), rasterized=True)

    row = {a: i for i, a in enumerate(adh_order)}
    s = tab[tab['sig'] & tab['adh_comb'].isin(row)]
    ax.plot(s['radius'], s['adh_comb'].map(row), ls='none', marker='o', ms=DOT_SIZE,
            mfc=DOT_COLOR, mec=DOT_EDGE, mew=DOT_EDGE_WIDTH, zorder=3)

    first = [a.split('_')[0] for a in adh_order]
    for y in range(1, len(adh_order)):
        if first[y] != first[y - 1]:
            ax.axhline(y - 0.5, color=BLOCK_LINE_COLOR, lw=BLOCK_LINE_WIDTH, zorder=2)

    ax.set_xlim(x_edges[0], x_edges[-1])
    ax.set_ylim(len(adh_order) - 0.5, -0.5)
    span = grid[-1] - grid[0]
    major = RADIUS_MAJOR_TICK if span > 20 else (2 if span > 8 else 1)
    ax.xaxis.set_major_locator(mpl.ticker.MultipleLocator(major))
    ax.xaxis.set_minor_locator(mpl.ticker.MultipleLocator(step if span <= 20 else 1))
    ax.tick_params(axis='x', which='minor', length=1, width=0.4)
    ax.set_xlabel('Radius')
    return mesh


def heat_figure(tab, adh_order, vlim, header, cbar_label, dot_label, missing_label):
    fig = plt.figure(figsize=(FIG_WIDTH_IN, FIG_HEIGHT_IN))
    m = HEAT_MARGINS
    ax = fig.add_axes([m['left'], m['bottom'], m['right'] - m['left'], m['top'] - m['bottom']])
    mesh = draw_heatmap(ax, tab, adh_order, vlim)
    set_row_labels(ax, adh_order, show=True)
    fig.text((m['left'] + m['right']) / 2, m['top'] + 0.02, header, ha='center', va='bottom',
             fontsize=TITLE_SIZE, linespacing=1.15)

    # footer: colourbar (left) and dot / not-tested legend (right)
    cax = fig.add_axes([m['left'], 0.035, 0.38, 0.011])
    cb = fig.colorbar(mesh, cax=cax, orientation='horizontal', extend='both')
    cb.set_label(cbar_label, fontsize=FONT_SIZE - 0.5, labelpad=2)
    cb.ax.tick_params(labelsize=FONT_SIZE - 1, length=1.5, width=0.4)
    cb.outline.set_linewidth(0.4)
    handles = [Line2D([0], [0], ls='none', marker='o', ms=3, mfc=DOT_COLOR, mec=DOT_EDGE,
                      mew=DOT_EDGE_WIDTH, label=dot_label),
               Patch(facecolor=MISSING_COLOR, edgecolor='0.5', linewidth=0.4,
                     label=missing_label)]
    fig.legend(handles=handles, loc='lower right', bbox_to_anchor=(m['right'], 0.03),
               ncol=1, frameon=False, handlelength=1.0, handleheight=1.0,
               handletextpad=0.4, labelspacing=0.5, borderaxespad=0)
    return fig


def color_limit(heat):
    v = np.abs(heat['value'].to_numpy(dtype=float))
    v = v[np.isfinite(v)]
    return float(np.percentile(v, COLOR_PERCENTILE))


# =============================================================================
# multi-page per-radius sub-panels
# =============================================================================
def page_layout():
    widths, roles = [], []
    for i in range(RADII_PER_PAGE):
        widths += [DATA_W, GAP_PVAL, PVAL_W]
        roles += [f'd{i}', None, f'p{i}']
        if i < RADII_PER_PAGE - 1:
            widths.append(GAP_RADIUS)
            roles.append(None)
    return widths, roles


def new_page(header):
    widths, roles = page_layout()
    fig = plt.figure(figsize=(FIG_WIDTH_IN, FIG_HEIGHT_IN))
    gs = fig.add_gridspec(1, len(widths), width_ratios=widths, wspace=0, **PAGE_MARGINS)
    axes = {r: fig.add_subplot(gs[0, i]) for i, r in enumerate(roles) if r is not None}
    fig.text((PAGE_MARGINS['left'] + PAGE_MARGINS['right']) / 2, PAGE_MARGINS['top'] + 0.03,
             header, ha='center', va='bottom', fontsize=TITLE_SIZE, linespacing=1.15)
    return fig, axes


def legend_samemean(fig):
    lines = [Line2D([0], [0], marker='o', ls='-', lw=ERR_LINEWIDTH * 1.5, ms=3,
                    color=GROUP_COLORS[g], label=f'{GROUP_LABELS[g]} (mean $\\pm$ SD)')
             for g in B_GROUPS]
    boxes = [Patch(facecolor=PVAL_SIG_COLOR, edgecolor='none', label=f'Conover $p \\leq {ALPHA:g}$'),
             Patch(facecolor=PVAL_NS_COLOR, edgecolor='none', label=f'Conover $p > {ALPHA:g}$'),
             Patch(facecolor='white', edgecolor='0.5', linewidth=0.4, label='not tested')]
    fig.legend(handles=lines, loc='lower left', bbox_to_anchor=(PAGE_MARGINS['left'] - 0.06, FOOTER_Y),
               ncol=2, **f3.LINE_KW)
    fig.legend(handles=boxes, loc='lower right', bbox_to_anchor=(PAGE_MARGINS['right'], FOOTER_Y),
               ncol=3, **f3.BOX_KW)


def legend_heritability(fig):
    lines = [f3.mean_sd_handle(f3.B_COLOR, r'mean $\hat\theta \pm$ SD across hetero replicates')]
    boxes = [Patch(facecolor=f3.THETA_POS_COLOR, edgecolor='none', label=r'mean $\hat\theta > 0$'),
             Patch(facecolor=f3.THETA_NONPOS_COLOR, edgecolor='none', label=r'mean $\hat\theta \leq 0$'),
             Line2D([0], [0], ls='none', marker=(6, 2, 0), ms=f3.SIG_MARKER_SIZE * 1.6,
                    mec=f3.SIG_MARKER_COLOR, mew=f3.SIG_MARKER_WIDTH * 1.4,
                    label=f'$\\geq$1 replicate $p \\leq {ALPHA:g}$'),
             Patch(facecolor=f3.B_MISSING_COLOR, edgecolor='0.5', linewidth=0.4,
                   label='not tested')]
    x = PAGE_MARGINS['left'] - 0.06
    fig.legend(handles=lines, loc='lower left', bbox_to_anchor=(x, FOOTER_Y + LEGEND_ROW_DY),
               ncol=1, **f3.LINE_KW)
    fig.legend(handles=boxes, loc='lower left', bbox_to_anchor=(x, FOOTER_Y),
               ncol=len(boxes), **f3.BOX_KW)


def draw_radius_samemean(axes, i, betti_ct, p_ct, r, adh_order, cmap, norm):
    ax, ax_p = axes[f'd{i}'], axes[f'p{i}']
    sub = betti_ct[betti_ct['radius'] == r]
    f2.draw_mean_err(ax, sub, 'morphospace_type', B_GROUPS, adh_order)
    ax.set_xlabel(f'Number of $H_{{{int(sub["dimension"].iloc[0])}}}$')
    p = p_ct[p_ct['radius'] == r].set_index('adh_comb')['p_value']
    f2.draw_pval_strip(ax_p, p, adh_order, cmap, norm)
    ax_p.set_title('p', fontsize=FONT_SIZE - 1, style='italic')


def draw_radius_heritability(axes, i, boot_ct, summ_ct, r, adh_order):
    ax, ax_p = axes[f'd{i}'], axes[f'p{i}']
    sub = summ_ct[summ_ct['radius'] == r].rename(columns={'value': 'mean', 'sd': 'err'})
    f3.draw_theta_mean(ax, sub, adh_order)
    ax.set_xlabel(r'$\hat\theta$')
    f3.draw_theta_sign_strip(ax_p, boot_ct[boot_ct['radius'] == r], adh_order)
    ax_p.set_title(r'$\hat\theta$', fontsize=FONT_SIZE - 1)


def write_pages(path, radii, header, draw_one, legend, adh_order):
    pages = [radii[k:k + RADII_PER_PAGE] for k in range(0, len(radii), RADII_PER_PAGE)]
    with PdfPages(path) as pdf:
        for n, chunk in enumerate(pages, 1):
            fig, axes = new_page(f'{header} (page {n}/{len(pages)})')
            for i in range(RADII_PER_PAGE):
                if i >= len(chunk):     # last page: keep the same column widths
                    axes[f'd{i}'].set_visible(False)
                    axes[f'p{i}'].set_visible(False)
                    continue
                draw_one(axes, i, chunk[i])
                set_row_labels(axes[f'd{i}'], adh_order, show=(i == 0))
                axes[f'd{i}'].set_title(f'r = {chunk[i]:g}')
            legend(fig)
            pdf.savefig(fig)
            plt.close(fig)
    print(f'Saved: {path} ({len(radii)} radii, {len(pages)} pages)')


# =============================================================================
def run_samemean():
    betti = load_betti_summary()
    con = load_conover()
    heat = heat_table_samemean(betti, con)
    adh_order = sorted(betti['adh_comb'].unique(), key=adh_sort_key)
    vlim = color_limit(heat)
    print(f"samemean: Cohen's d colour limit +-{vlim:.2f} (P{COLOR_PERCENTILE} of |d|)")
    heat.to_csv(OUT_DIR / 'suppl_topovar_samemean_heatmap_data.csv', index=False)
    cmap, norm = f2.pval_cmap_and_norm()

    for ct, dim, title, tag in PANELS:
        tab = heat[(heat['celltype'] == ct) & (heat['dimension'] == dim)]
        if tab.empty:
            print(f'WARNING samemean {tag}: no data'); continue
        header = (f'Number of $H_{dim}$ along radii, {CELLTYPE_NAMES[ct]}: '
                  'hetero vs homo (Cohen\'s $d$)')
        fig = heat_figure(tab, adh_order, vlim, header,
                          r"Cohen's $d$ = (mean hetero $-$ mean homo) / pooled SD",
                          f'Conover $p \\leq {ALPHA:g}$',
                          'no data (radius beyond $r_{max}$)')
        for fmt in OUTPUT_FORMATS:
            path = OUT_DIR / f'suppl_topovar_samemean_heatmap_{tag}.{fmt}'
            fig.savefig(path, dpi=PNG_DPI if fmt == 'png' else None)
            print(f'Saved: {path}')
        plt.close(fig)

        betti_ct = betti[(betti['celltype'] == ct) & (betti['dimension'] == dim)]
        p_ct = con[(con['celltype'] == ct) & (con['dimension'] == dim)]
        radii = sorted(betti_ct['radius'].unique())
        write_pages(OUT_DIR / f'suppl_topovar_samemean_radii_{tag}.pdf', radii,
                    f'Number of $H_{dim}$ along radii, {CELLTYPE_NAMES[ct]}',
                    lambda axes, i, r: draw_radius_samemean(axes, i, betti_ct, p_ct, r,
                                                            adh_order, cmap, norm),
                    legend_samemean, adh_order)


def run_heritability():
    boot = load_boot()
    heat = heat_table_heritability(boot)
    adh_order = sorted(boot['adh_comb'].unique(), key=adh_sort_key)
    vlim = color_limit(heat)
    print(f'heritability: theta colour limit +-{vlim:.2f} (P{COLOR_PERCENTILE} of |mean theta|)')
    heat.to_csv(OUT_DIR / 'suppl_topovar_heritability_heatmap_data.csv', index=False)
    head = r'Differences in variance ratio ($F_1/\mathrm{Parent}$) between hetero and homo'

    for ct, dim, title, tag in PANELS:
        tab = heat[(heat['celltype'] == ct) & (heat['dimension'] == dim)]
        if tab.empty:
            print(f'WARNING heritability {tag}: no data'); continue
        fig = heat_figure(tab, adh_order, vlim,
                          f'{head}\n(mean $\\hat\\theta$ over hetero replicates), '
                          f'{CELLTYPE_NAMES[ct]}, $H_{dim}$',
                          r'mean $\hat\theta$ over hetero replicates',
                          f'$\\geq$1 replicate $p \\leq {ALPHA:g}$ ($H_1$: $\\theta > 0$)',
                          'not tested')
        for fmt in OUTPUT_FORMATS:
            path = OUT_DIR / f'suppl_topovar_heritability_heatmap_{tag}.{fmt}'
            fig.savefig(path, dpi=PNG_DPI if fmt == 'png' else None)
            print(f'Saved: {path}')
        plt.close(fig)

        boot_ct = boot[(boot['celltype'] == ct) & (boot['dimension'] == dim)]
        summ_ct = tab
        radii = sorted(tab.loc[tab['n_tested'] > 0, 'radius'].unique())  # skip all-untested radii
        write_pages(OUT_DIR / f'suppl_topovar_heritability_radii_{tag}.pdf', radii,
                    f'{head}, {CELLTYPE_NAMES[ct]}, $H_{dim}$',
                    lambda axes, i, r: draw_radius_heritability(axes, i, boot_ct, summ_ct, r,
                                                                adh_order),
                    legend_heritability, adh_order)


if __name__ == '__main__':
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if 'samemean' in BUILD:
        run_samemean()
    if 'heritability' in BUILD:
        run_heritability()
