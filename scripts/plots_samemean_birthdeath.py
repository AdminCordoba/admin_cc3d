import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")  # headless rendering, avoids Qt/Wayland issues
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import seaborn as sns
from pathlib import Path
from matplotlib.ticker import MaxNLocator


# samemean_bd = pd.read_csv("/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/birth_death.csv")
# print(samemean_bd.head())
# print(samemean_bd.shape)
# print(samemean_bd['adh_comb'].unique())
# print(samemean_bd['sim_name'].unique())
# print(samemean_bd['celltype'].unique())
# print(samemean_bd['morphospace_type'].unique())
# print(samemean_bd['dimension'].unique())
# print(samemean_bd['birth'].dtype)
# print(samemean_bd['death'].dtype)
# print(f'birth_min: {samemean_bd['birth'].min()}, birth_max: {samemean_bd['birth'].max()}')
# print(f'death_min: {samemean_bd['death'].min()}, death_max: {samemean_bd['death'].max()}')
# print(samemean_bd.loc[~samemean_bd['death'].isin([np.inf, -np.inf]), 'death'].max())
# print(samemean_bd.isna().any().any())

# minval = samemean_bd['birth'].min()
# maxval = samemean_bd.loc[~samemean_bd['death'].isin([np.inf, -np.inf]), 'death'].max()
# radii = np.linspace(minval, maxval, num=80)
# print(radii)

# id_cols = ['adh_comb', 'morphospace_type', 'sim_name', 'celltype', 'dimension']
# full_ids = samemean_bd[id_cols].drop_duplicates()

# l = []
# sh = []
# for r in radii:
#     alive = samemean_bd[(samemean_bd['birth'] <= r) & (samemean_bd['death'] > r)]
#     counts = alive.groupby(id_cols).size().reset_index(name='Betti')

#     # zero-fill sims/celltypes/dimensions with no live feature at this radius
#     merged = full_ids.merge(counts, on=id_cols, how='left')
#     merged['Betti'] = merged['Betti'].fillna(0).astype(int)
#     merged['radius'] = r

#     l.append(merged)
#     sh.append(merged.shape[0])

# bettifrombd_df = pd.concat(l, ignore_index=True)
# bettifrombd_df.to_csv("/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/bettifrombd.csv", index=False)
# print(bettifrombd_df.head())
# print(bettifrombd_df.shape)
# print(sh)
# print(sum(sh))

# print(bettifrombd_df.groupby(['adh_comb', 'morphospace_type', 'radius'])['sim_name'].nunique().eq(100).all())
# print(bettifrombd_df.groupby(['adh_comb', 'morphospace_type', 'radius', 'celltype', 'dimension']).size().eq(100).all())


# 1 figure per adh_comb, x = X0, X1, A0, A1, B0, B1, y = distance, hue = homohomo, heterohetero, homohetero
# base_path = '/home/adminc/Documents/admin_cc3d/Figures/stats/5_samemean_topo_bd/'
# my_palette = {'hetero': 'limegreen', 'homo': 'dodgerblue'}

# adh_categories = sorted(bettifrombd_df['adh_comb'].unique())

# bettifrombd_df['celltype-dimension'] = bettifrombd_df['celltype'].astype(str) + "-" + bettifrombd_df['dimension'].astype(str)
# ctdim_categories = sorted(bettifrombd_df['celltype-dimension'].unique())

# ## Scatterplot Betti along radii
# def plot_radiivsBetti_scatterplot():
#     for adh in adh_categories:
#         subset = bettifrombd_df[bettifrombd_df['adh_comb'] == adh]

#         fig, axes = plt.subplots(nrows=2, ncols=3, figsize=(15, 10))
#         axes_flat = axes.ravel('F')

#         for ax, ctdim in zip(axes_flat, ctdim_categories):
#             ctd_subset = subset[subset['celltype-dimension'] == ctdim]
#             sns.scatterplot(
#                 data=ctd_subset, x='radius', y='Betti',
#                 hue='morphospace_type', palette=my_palette,
#                 alpha=0.1, s=15, ax=ax
#             )
#             ax.set_xlabel(ctdim)
#             ax.grid(True)

#         handles, labels = axes_flat[0].get_legend_handles_labels()
#         fig.legend(handles, labels, loc='upper center', ncol=2, bbox_to_anchor=(0.5, 1.02))
#         fig.suptitle(f'radii vs Betti ({adh})')

#         for ax in axes_flat:
#             legend = ax.get_legend()
#             if legend is not None:
#                 legend.remove()

#         plt.savefig(base_path + f'radiivsBetti_scatter_{adh}.png', dpi=150, bbox_inches='tight')
#         plt.close(fig)
#         print(f'Saved: radiivsBetti_scatter_{adh}.png')

# plot_radiivsBetti_scatterplot()


# ## Histograms
# N_RADII = 10
# PANEL_WIDTH = 3.0
# PANEL_HEIGHT = 2.6

# def get_adaptive_radii(df, n=N_RADII):
#     """Pick n radius values, concentrated where the Betti distribution
#     changes fastest (using median Betti per radius as a proxy for local
#     'activity'). Flat regions get sparse sampling; steep regions get dense
#     sampling. Falls back to rank-uniform spacing if the signal is flat."""
#     radii = np.sort(df['radius'].unique())
#     if len(radii) <= n:
#         return radii.tolist()

#     medians = df.groupby('radius')['Betti'].median().reindex(radii)
#     medians = medians.ffill().bfill()  # in case some radii have no data

#     diffs = np.abs(np.diff(medians.values))
#     cum = np.concatenate([[0], np.cumsum(diffs)])

#     if cum[-1] == 0:
#         # Betti is flat across radius here; fall back to rank-uniform picks
#         idx = np.linspace(0, len(radii) - 1, n).round().astype(int)
#         return np.sort(radii[idx]).tolist()

#     cum_norm = cum / cum[-1]
#     targets = np.linspace(0, 1, n)

#     chosen_idx = sorted(set(
#         min(np.searchsorted(cum_norm, t), len(radii) - 1) for t in targets
#     ))

#     # if duplicates collapsed the count below n, backfill with unused
#     # rank-uniform indices to keep the row count close to n
#     if len(chosen_idx) < n:
#         all_idx = np.linspace(0, len(radii) - 1, n * 2).round().astype(int)
#         for i in all_idx:
#             if len(chosen_idx) >= n:
#                 break
#             if i not in chosen_idx:
#                 chosen_idx.append(int(i))
#         chosen_idx = sorted(set(chosen_idx))

#     return radii[chosen_idx].tolist()

# def plot_radiivsBetti_histograms():
#     n_cols = len(ctdim_categories)

#     for adh in adh_categories:
#         adh_subset = bettifrombd_df[bettifrombd_df['adh_comb'] == adh]

#         col_radii = {
#             ctdim: get_adaptive_radii(adh_subset[adh_subset['celltype-dimension'] == ctdim])
#             for ctdim in ctdim_categories
#         }
#         n_rows = max(len(r) for r in col_radii.values())

#         fig, axes = plt.subplots(
#             nrows=n_rows, ncols=n_cols,
#             figsize=(PANEL_WIDTH * n_cols, PANEL_HEIGHT * n_rows),
#         )

#         legend_handles, legend_labels = None, None

#         for col, ctdim in enumerate(ctdim_categories):
#             ctd_subset = adh_subset[adh_subset['celltype-dimension'] == ctdim]
#             radii_to_plot = col_radii[ctdim]

#             for row in range(n_rows):
#                 ax = axes[row, col]

#                 if row >= len(radii_to_plot):
#                     ax.axis('off')
#                     continue

#                 r = radii_to_plot[row]
#                 r_subset = ctd_subset[ctd_subset['radius'] == r]

#                 sns.histplot(
#                     data=r_subset, x='Betti', hue='morphospace_type',
#                     palette=my_palette, multiple='dodge', discrete=True,
#                     shrink=0.8, ax=ax
#                 )
#                 ax.grid(True, axis='y', alpha=0.3)
#                 ax.set_xlabel('')
#                 ax.set_ylabel('')
#                 ax.set_title(f'r={r:.2f}', fontsize=8)

#                 legend = ax.get_legend()
#                 if legend is not None:
#                     legend.remove()

#                 if row == n_rows - 1:
#                     ax.set_xlabel('Betti')

#             axes[0, col].annotate(
#                 ctdim, xy=(0.5, 1.35), xycoords='axes fraction',
#                 ha='center', fontsize=11, fontweight='bold'
#             )

#         legend_handles = [Patch(facecolor=color, label=label) for label, color in my_palette.items()]
#         legend_labels = list(my_palette.keys())

#         fig.legend(legend_handles, legend_labels, loc='upper center',
#                    ncol=2, bbox_to_anchor=(0.5, 1.02))

#         fig.suptitle(f'Betti distribution across radii ({adh})', y=1.05)
#         fig.tight_layout()
#         plt.savefig(
#             f'{base_path} + radiivsBetti_hist_{adh}.png',
#             dpi=150, bbox_inches='tight'
#         )
#         plt.close(fig)
#         print(f'Saved: radiivsBetti_hist_{adh}.png')

# plot_radiivsBetti_histograms()


# ## Boxplots (value-uniform)
# N_RADII_BOX = 20
# PANEL_WIDTH = 14
# PANEL_HEIGHT = 3

# def get_value_uniform_radii(df, n=N_RADII_BOX):
#     """Pick n radius values evenly spaced across the numeric range (0 to
#     max), each snapped to the nearest radius value actually present in the
#     data. May return fewer than n if snapping collapses duplicates in
#     sparse regions."""
#     radii = np.sort(df['radius'].unique())
#     if len(radii) <= n:
#         return radii.tolist()

#     targets = np.linspace(radii.min(), radii.max(), n)

#     idx = np.searchsorted(radii, targets)
#     idx = np.clip(idx, 0, len(radii) - 1)

#     # searchsorted gives the insertion point; check whether the neighbor
#     # to the left is actually closer to the target than this index
#     for i, t in enumerate(targets):
#         j = idx[i]
#         if j > 0 and abs(radii[j - 1] - t) < abs(radii[j] - t):
#             idx[i] = j - 1

#     idx = sorted(set(idx))  # dedupe in case snapping collapsed targets
#     return radii[idx].tolist()

# def plot_radiivsBetti_boxplots():
#     n_rows = len(ctdim_categories)

#     for adh in adh_categories:
#         adh_subset = bettifrombd_df[bettifrombd_df['adh_comb'] == adh]

#         fig, axes = plt.subplots(
#             nrows=n_rows, ncols=1,
#             figsize=(PANEL_WIDTH, PANEL_HEIGHT * n_rows),
#         )
#         if n_rows == 1:
#             axes = [axes]

#         legend_handles, legend_labels = None, None

#         for row, ctdim in enumerate(ctdim_categories):
#             ax = axes[row]
#             ctd_subset = adh_subset[adh_subset['celltype-dimension'] == ctdim]

#             radii_to_plot = get_value_uniform_radii(ctd_subset)
#             plot_subset = ctd_subset[ctd_subset['radius'].isin(radii_to_plot)]

#             sns.boxplot(
#                 data=plot_subset, x='radius', y='Betti',
#                 hue='morphospace_type', palette=my_palette,
#                 order=radii_to_plot, hue_order=['homo', 'hetero'],
#                 width=0.7, fliersize=2, ax=ax
#             )

#             ax.set_ylabel(f'{ctdim}\nBetti', fontsize=9)
#             ax.set_xlabel('')
#             ax.grid(True, axis='y', alpha=0.3)
#             ax.set_xticklabels([f'{r:.1f}' for r in radii_to_plot],
#                                 rotation=45, ha='right', fontsize=8)

#             legend = ax.get_legend()
#             if legend is not None:
#                 legend_handles = legend.legend_handles
#                 legend_labels = [t.get_text() for t in legend.get_texts()]
#                 legend.remove()

#             if row == n_rows - 1:
#                 ax.set_xlabel('radius')

#         if legend_handles is not None:
#             fig.legend(legend_handles, legend_labels, loc='upper center',
#                        ncol=2, bbox_to_anchor=(0.5, 1.01))

#         fig.suptitle(f'Betti boxplots across radii ({adh})', y=1.02)
#         fig.tight_layout()
#         plt.savefig(
#             f'{base_path} + radiivsBetti_boxplot_valu_{adh}.png',
#             dpi=150, bbox_inches='tight'
#         )
#         plt.close(fig)
#         print(f'Saved: radiivsBetti_boxplot_valu_{adh}.png')

# plot_radiivsBetti_boxplots()


# ## Boxplots (rank uniform)
# def get_rank_uniform_radii(df, n=N_RADII_BOX):
#     """Pick n radius values evenly spaced by rank (index position) among
#     the unique radii present, so dense clusters get proportionally more
#     representation than sparse regions."""
#     radii = np.sort(df['radius'].unique())
#     if len(radii) <= n:
#         return radii.tolist()

#     idx = np.linspace(0, len(radii) - 1, n).round().astype(int)
#     idx = sorted(set(idx))  # dedupe in case rounding collapsed neighbors
#     return radii[idx].tolist()

# def plot_betti_boxplots():
#     n_rows = len(ctdim_categories)

#     for adh in adh_categories:
#         adh_subset = bettifrombd_df[bettifrombd_df['adh_comb'] == adh]

#         fig, axes = plt.subplots(
#             nrows=n_rows, ncols=1,
#             figsize=(PANEL_WIDTH, PANEL_HEIGHT * n_rows),
#         )
#         if n_rows == 1:
#             axes = [axes]

#         legend_handles, legend_labels = None, None

#         for row, ctdim in enumerate(ctdim_categories):
#             ax = axes[row]
#             ctd_subset = adh_subset[adh_subset['celltype-dimension'] == ctdim]

#             radii_to_plot = get_rank_uniform_radii(ctd_subset)
#             plot_subset = ctd_subset[ctd_subset['radius'].isin(radii_to_plot)]

#             sns.boxplot(
#                 data=plot_subset, x='radius', y='Betti',
#                 hue='morphospace_type', palette=my_palette,
#                 order=radii_to_plot, hue_order=['homo', 'hetero'],
#                 width=0.7, fliersize=2, ax=ax
#             )

#             ax.set_ylabel(f'{ctdim}\nBetti', fontsize=9)
#             ax.set_xlabel('')
#             ax.grid(True, axis='y', alpha=0.3)
#             ax.set_xticklabels([f'{r:.1f}' for r in radii_to_plot],
#                                 rotation=45, ha='right', fontsize=8)

#             legend = ax.get_legend()
#             if legend is not None:
#                 legend_handles = legend.legend_handles
#                 legend_labels = [t.get_text() for t in legend.get_texts()]
#                 legend.remove()

#             if row == n_rows - 1:
#                 ax.set_xlabel('radius')

#         if legend_handles is not None:
#             fig.legend(legend_handles, legend_labels, loc='upper center',
#                        ncol=2, bbox_to_anchor=(0.5, 1.01))

#         fig.suptitle(f'Betti boxplots across radii ({adh})', y=1.02)
#         fig.tight_layout()
#         plt.savefig(
#             f'{base_path} + radiivsBetti_boxplot_ranku_{adh}.png',
#             dpi=150, bbox_inches='tight'
#         )
#         plt.close(fig)
#         print(f'Saved: radiivsBetti_boxplot_rank_{adh}.png')

# plot_betti_boxplots()


#### P-vals plots ####
"""
For each adh_comb in the input data, produces one figure with 6 horizontal
panels (X-0, X-1, A-0, A-1, B-0, B-1), plotting p_value vs radius, colored
by significance category.
"""

INPUT_CSV = "/home/adminc/Documents/admin_cc3d/Figures/stats/5_samemean_topo_bd/conover_results.csv" 
OUTPUT_DIR = "/home/adminc/Documents/admin_cc3d/Figures/stats/5_samemean_topo_bd/"

# Fixed panel order: (celltype, dimension) pairs, left to right
PANEL_ORDER = [
    ("X", 0), ("X", 1),
    ("A", 0), ("A", 1),
    ("B", 0), ("B", 1),
]

PVAL_PALETTE = {
    "≤ 0.01":          "red",
    "0.01 < p ≤ 0.05": "orange",
    "> 0.05":          "steelblue",
}

# Point styling
POINT_SIZE = 30
POINT_ALPHA = 0.8

FIG_HEIGHT = 2.2          # inches, per panel (row)
FIG_WIDTH_PER_PANEL = 10.0  # inches, single shared width for the long axis
DPI = 150

def load_data(csv_path: str) -> pd.DataFrame:
    df = pd.read_csv(csv_path)
    return df

def plot_one_adh_comb(df_sub: pd.DataFrame, adh_comb: str, out_dir: Path) -> Path:
    n_panels = len(PANEL_ORDER)

    fig, axes = plt.subplots(
        nrows=n_panels,
        ncols=1,
        figsize=(FIG_WIDTH_PER_PANEL, FIG_HEIGHT * n_panels),
        sharex=True,
    )

    for ax, (celltype, dimension) in zip(axes, PANEL_ORDER):
        panel_df = df_sub[
            (df_sub["celltype"] == celltype) & (df_sub["dimension"] == dimension)
        ]

        if panel_df.empty:
            ax.set_title(f"{celltype}-{dimension} (no data)")
            ax.set_xlabel("radius")
            continue

        sns.scatterplot(
            data=panel_df,
            x="radius",
            y="p_value",
            hue="significance",
            hue_order=list(PVAL_PALETTE.keys()),
            palette=PVAL_PALETTE,
            s=POINT_SIZE,
            alpha=POINT_ALPHA,
            ax=ax,
            legend=False,
        )
        ax.set_title(f"{celltype}-{dimension}")
        ax.set_ylabel("p_value")
        ax.xaxis.set_major_locator(MaxNLocator(nbins=25))

    axes[-1].set_xlabel("radius")

    # Single shared legend for the whole figure
    handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=color,
                   markersize=8, label=label)
        for label, color in PVAL_PALETTE.items()
    ]

    fig.legend(
        handles=handles,
        title="significance",
        loc="upper center",
        ncol=len(PVAL_PALETTE),
        bbox_to_anchor=(0.5, 1.02),
    )

    fig.suptitle(f"adh_comb = {adh_comb}", y=1.06, fontsize=13)
    fig.tight_layout()

    out_path = out_dir / f"pval_scatter_{adh_comb}.png"
    fig.savefig(out_path, dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    return out_path

def main():
    out_dir = Path(OUTPUT_DIR)

    df = load_data(INPUT_CSV)

    saved_paths = []
    for adh_comb, df_sub in df.groupby("adh_comb"):
        path = plot_one_adh_comb(df_sub, adh_comb, out_dir)
        saved_paths.append(path)
        print(f"Saved: {path}")

    print(f"\nDone. {len(saved_paths)} figure(s) written to {out_dir.resolve()}")

if __name__ == "__main__":
    main()
