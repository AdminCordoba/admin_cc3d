import numpy as np
import pandas as pd
import plotly.graph_objects as go
from pathlib import Path

# ======================================================
# CONFIG
# ======================================================
STATS_DIR = Path('/home/adminc/Documents/admin_cc3d/Figures/stats/6_heritability_distances/5x5x5/')
MW_RESULTS_CSV = STATS_DIR / 'mw_results.csv'
OUT_DIR = STATS_DIR / 'plots_3d'

# Data (same names/orders as stattest_heritability_matrix_distances.py)
COL_COMPARISON = 'cohort-comparison'
COMPARISONS = ['parent-parent', 'parent-f1', 'f1-f1']   # one test per comparison: homo < hetero
CELLTYPE_ORDER = ['X', 'A', 'B']
DIMENSION_ORDER = ['dim0', 'dim1']
CTDIM_ORDER = [f'{c}-{d}' for c in CELLTYPE_ORDER for d in DIMENSION_ORDER]
TEST_TEXT = 'homo < hetero'

# Figure (common)
AXIS_TITLES = {'x': 'AA', 'y': 'AB', 'z': 'BB'}   # adh_comb = AA_AB_BB
MARKER_SIZE = 5
MARKER_OPACITY = 0.85
FIGURE_HEIGHT = 800
MARGIN = dict(l=0, r=0, b=0, t=60)
DROPDOWN_POSITION = dict(x=0.02, y=0.98, xanchor='left', yanchor='top')
SHOW_FIGURES = True        # open each figure in the browser after saving the HTML

# P-values
ALPHA = 0.05               # threshold for the "number of significant celltype-dims" aggregate
PVAL_AGG_LABEL = f'# celltype-dims with p ≤ {ALPHA}'
PVAL_AGG_COLORSCALE = 'Viridis'
PVAL_FLOOR = 1e-10         # lower limit of the color scale; smaller p-values saturate to red
# (p-value, color) nodes of the gradient (same as the heatmaps)
PVAL_CMAP_NODES = [(PVAL_FLOOR, 'red'),
                   (0.01,       'orange'),
                   (0.05,       'yellow'),
                   (1.0,        'steelblue')]
PVAL_CBAR_TICKS = [1e-10, 1e-8, 1e-6, 1e-4, 0.01, 0.05, 1.0]
PVAL_CBAR_TITLE = 'p-value (log scale)'

# prob_x_lt_y
PROB_AGG_LABEL = 'mean over celltype-dims'
PROB_COLORSCALE = 'RdBu_r'
PROB_CMIN = 0.0
PROB_CMAX = 1.0
PROB_CBAR_TITLE = 'P(homo < hetero)'
PROB_CBAR_TICKS = [0.0, 0.25, 0.5, 0.75, 1.0]
# ======================================================

LOG_LO, LOG_HI = np.log10(PVAL_FLOOR), 0.0
PVAL_COLORSCALE = [[(np.log10(p) - LOG_LO) / (LOG_HI - LOG_LO), color]
                   for p, color in PVAL_CMAP_NODES]
PVAL_TICKVALS = [float(np.log10(p)) for p in PVAL_CBAR_TICKS]
PVAL_TICKTEXT = ['1' if p == 1.0 else f'{p:g}' for p in PVAL_CBAR_TICKS]


def adh_sort_key(adh):
    # '100_100_25' -> (100, 100, 25): numeric order instead of alphabetical
    return tuple(int(v) for v in adh.split('_'))


def test_label(comp):
    return f'{TEST_TEXT} ({comp})'


def make_option(label, color, raw, cmin, cmax, colorscale, tickvals, ticktext, cbar_title):
    """One entry of the dropdown: what the markers show and how the colorbar looks."""
    return {'label': label, 'color': color, 'raw': raw, 'cmin': cmin, 'cmax': cmax,
            'colorscale': colorscale, 'tickvals': tickvals, 'ticktext': ticktext,
            'cbar_title': cbar_title}


def restyle_args(opt):
    # restyle expects one entry per trace; array attributes need the extra list level
    return {'marker.color': [opt['color']],
            'customdata': [opt['raw']],
            'marker.cmin': [opt['cmin']],
            'marker.cmax': [opt['cmax']],
            'marker.colorscale': [opt['colorscale']],
            'marker.colorbar.tickvals': [opt['tickvals']],
            'marker.colorbar.ticktext': [opt['ticktext']],
            'marker.colorbar.title.text': [opt['cbar_title']]}


def build_figure(title, adh_order, coords, options):
    """3D scatter with one point per adh_comb; a dropdown switches between options."""
    first = options[0]
    x, y, z = coords[:, 0], coords[:, 1], coords[:, 2]

    fig = go.Figure(data=[go.Scatter3d(
        x=x, y=y, z=z,
        mode='markers',
        text=adh_order,
        customdata=first['raw'],
        hovertemplate='<b>%{text}</b><br>%{customdata:.3g}<extra></extra>',
        marker=dict(
            size=MARKER_SIZE,
            opacity=MARKER_OPACITY,
            color=first['color'],
            cmin=first['cmin'],
            cmax=first['cmax'],
            colorscale=first['colorscale'],
            colorbar=dict(title=dict(text=first['cbar_title']),
                          tickvals=first['tickvals'],
                          ticktext=first['ticktext']),
        )
    )])

    buttons = [dict(label=opt['label'], method='restyle', args=[restyle_args(opt), [0]])
               for opt in options]

    fig.update_layout(
        title=title,
        height=FIGURE_HEIGHT,
        scene=dict(xaxis_title=AXIS_TITLES['x'],
                   yaxis_title=AXIS_TITLES['y'],
                   zaxis_title=AXIS_TITLES['z']),
        margin=MARGIN,
        updatemenus=[dict(type='dropdown', buttons=buttons, direction='down',
                          **DROPDOWN_POSITION)],
    )
    return fig


def save_and_show(fig, filename):
    fig.write_html(OUT_DIR / filename)
    print(f'Saved: {filename}')
    if SHOW_FIGURES:
        fig.show()


#######################################################
######## Heritability: homo vs hetero distances #######
#######################################################

#### 3D plots of Mann-Whitney results for heritability matrix distances ####
OUT_DIR.mkdir(parents=True, exist_ok=True)
res = pd.read_csv(MW_RESULTS_CSV)

adh_order = sorted(res['adh_comb'].unique(), key=adh_sort_key)
coords = np.array([adh_sort_key(s) for s in adh_order])   # (n_adh, 3) = AA, AB, BB

for comp in COMPARISONS:
    sub = res[res[COL_COMPARISON] == comp]
    if sub.empty:
        print(f'[WARNING] no results for comparison {comp}, skipped')
        continue

    # rows = adh_comb, columns = celltype-dim
    pval = (sub.pivot(index='adh_comb', columns='celltype-dim', values='p_value')
               .reindex(index=adh_order, columns=CTDIM_ORDER))
    prob = (sub.pivot(index='adh_comb', columns='celltype-dim', values='prob_x_lt_y')
               .reindex(index=adh_order, columns=CTDIM_ORDER))

    ## p-values ##
    # first option (shown by default): number of celltype-dims with p <= ALPHA
    n_sig = (pval <= ALPHA).sum(axis=1)
    pval_options = [make_option(
        PVAL_AGG_LABEL, n_sig.tolist(), n_sig.tolist(), 0, len(CTDIM_ORDER),
        PVAL_AGG_COLORSCALE, list(range(len(CTDIM_ORDER) + 1)),
        [str(i) for i in range(len(CTDIM_ORDER) + 1)], PVAL_AGG_LABEL)]

    for ctdim in CTDIM_ORDER:
        # log10(p) clipped to [PVAL_FLOOR, 1] only for coloring; hover shows the raw p-value
        log_p = np.log10(pval[ctdim].clip(lower=PVAL_FLOOR, upper=1.0))
        pval_options.append(make_option(
            ctdim, log_p.tolist(), pval[ctdim].tolist(), LOG_LO, LOG_HI,
            PVAL_COLORSCALE, PVAL_TICKVALS, PVAL_TICKTEXT, PVAL_CBAR_TITLE))

    fig = build_figure(f'p-value: {test_label(comp)}', adh_order, coords, pval_options)
    save_and_show(fig, f'3d_pval_{comp}.html')

    ## prob_x_lt_y ##
    # first option (shown by default): mean over celltype-dims
    mean_prob = prob.mean(axis=1)
    prob_ticktext = [f'{t:g}' for t in PROB_CBAR_TICKS]
    prob_options = [make_option(
        PROB_AGG_LABEL, mean_prob.tolist(), mean_prob.tolist(), PROB_CMIN, PROB_CMAX,
        PROB_COLORSCALE, PROB_CBAR_TICKS, prob_ticktext, PROB_CBAR_TITLE)]

    for ctdim in CTDIM_ORDER:
        prob_options.append(make_option(
            ctdim, prob[ctdim].tolist(), prob[ctdim].tolist(), PROB_CMIN, PROB_CMAX,
            PROB_COLORSCALE, PROB_CBAR_TICKS, prob_ticktext, PROB_CBAR_TITLE))

    fig = build_figure(f'P(homo < hetero): {comp}', adh_order, coords, prob_options)
    save_and_show(fig, f'3d_prob_{comp}.html')
