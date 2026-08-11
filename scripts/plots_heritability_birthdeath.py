import pandas as pd
pd.set_option('display.max_rows', None)
import numpy as np
import matplotlib
matplotlib.use("Agg")  # headless rendering, avoids Qt/Wayland issues
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import seaborn as sns
from pathlib import Path
from matplotlib.ticker import MaxNLocator


heritability_bd = pd.read_csv("/home/adminc/Documents/admin_cc3d/Output/dummy_for_tests/tda_heritability_500/heritability_birthsdeaths_500.csv")
print(heritability_bd.head())
print(heritability_bd.shape)
# print(heritability_bd['adh_comb'].unique())
# print(heritability_bd['sim_id'].unique())
# print(heritability_bd['celltype'].unique())
# print(heritability_bd['morphospace_type'].unique())
# print(heritability_bd['cohort'].unique())
# print(heritability_bd['dimension'].unique())
# print(heritability_bd['birth'].dtype)
# print(heritability_bd['death'].dtype)
# print(f'birth_min: {heritability_bd['birth'].min()}, birth_max: {heritability_bd['birth'].max()}')
# print(f'death_min: {heritability_bd['death'].min()}, death_max: {heritability_bd['death'].max()}')
# print(heritability_bd.loc[~heritability_bd['death'].isin([np.inf, -np.inf]), 'death'].max())
# print(heritability_bd.isna().any().any())

minval = heritability_bd['birth'].min()
maxval = heritability_bd.loc[~heritability_bd['death'].isin([np.inf, -np.inf]), 'death'].max()
radii = np.linspace(minval, maxval, num=80)
print(radii)

id_cols = ['adh_comb', 'morphospace_type', 'cohort', 'sim_id', 'celltype', 'dimension']
full_ids = heritability_bd[id_cols].drop_duplicates()

l = []
sh = []
for r in radii:
    alive = heritability_bd[(heritability_bd['birth'] <= r) & (heritability_bd['death'] > r)]
    counts = alive.groupby(id_cols).size().reset_index(name='Betti')

    # zero-fill sims/celltypes/dimensions with no live feature at this radius
    merged = full_ids.merge(counts, on=id_cols, how='left')
    merged['Betti'] = merged['Betti'].fillna(0).astype(int)
    merged['radius'] = r

    l.append(merged)
    sh.append(merged.shape[0])

bettifrombd_df = pd.concat(l, ignore_index=True)
print(bettifrombd_df.head())
print(bettifrombd_df.shape)
print(sh)
print(sum(sh))

# print(bettifrombd_df.groupby(['adh_comb', 'morphospace_type', 'cohort', 'radius'])['sim_id'].nunique().eq(300).all())
# print(bettifrombd_df.groupby(['adh_comb', 'morphospace_type', 'cohort', 'radius', 'celltype', 'dimension']).size().eq(100).all())

# Keep a long-format copy (has 'dimension' and 'Betti' columns) for plotting,
# since the pivot below collapses 'dimension' into Betti_0/Betti_1 columns
# and drops 'Betti' entirely.
bettifrombd_long = bettifrombd_df.copy()

bettifrombd_df = bettifrombd_df.pivot(
    index=['adh_comb', 'morphospace_type', 'cohort', 'sim_id', 'celltype', 'radius'],
    columns='dimension',
    values='Betti'
).reset_index()
bettifrombd_df.columns.name = None
bettifrombd_df = bettifrombd_df.rename(columns={0: 'Betti_0', 1: 'Betti_1'})

print(bettifrombd_df.head())
# bettifrombd_df.to_csv("/home/adminc/Documents/admin_cc3d/Output/tda_heritability/bettifrombd.csv", index=False)
bettifrombd_df.to_csv("/home/adminc/Documents/admin_cc3d/Output/dummy_for_tests/tda_heritability_500/bettifrombd.csv", index=False)


# 1 figure per adh_comb, columns = X0, X1, A0, A1, B0, B1, rows = cohort
# (parental on top, f1 on bottom), y = Betti, hue = homo/hetero
base_path = '/home/adminc/Documents/admin_cc3d/Figures/stats/dummy_heritability_500/'
my_palette = {'hetero': 'limegreen', 'homo': 'dodgerblue'}

adh_categories = sorted(bettifrombd_long['adh_comb'].unique())

bettifrombd_long['celltype-dimension'] = (
    bettifrombd_long['celltype'].astype(str) + bettifrombd_long['dimension'].astype(str)
)

# Explicit column order: X0, X1, A0, A1, B0, B1 (falls back to whatever is
# actually present if the celltype labels differ from X/A/B)
CELLTYPE_ORDER = ['X', 'A', 'B']
DIMENSION_ORDER = ['0', '1']
_ctdim_order_full = [f'{ct}{d}' for ct in CELLTYPE_ORDER for d in DIMENSION_ORDER]
_present_ctdim = set(bettifrombd_long['celltype-dimension'].unique())
ctdim_categories = [c for c in _ctdim_order_full if c in _present_ctdim] + \
    sorted(_present_ctdim - set(_ctdim_order_full))

# Explicit row order: parental (top), f1 (bottom) (falls back similarly)
COHORT_ORDER = ['parental', 'f1']
_present_cohort = set(bettifrombd_long['cohort'].unique())
cohort_categories = [c for c in COHORT_ORDER if c in _present_cohort] + \
    sorted(_present_cohort - set(COHORT_ORDER))

# Combined homo/hetero x cohort grouping used as the boxplot hue: 4 boxes
# per radius in the order homo-parental, homo-f1, hetero-parental, hetero-f1
MORPHOSPACE_ORDER = ['homo', 'hetero']
bettifrombd_long['group'] = bettifrombd_long['morphospace_type'] + '-' + bettifrombd_long['cohort']
_group_order_full = [f'{m}-{c}' for m in MORPHOSPACE_ORDER for c in COHORT_ORDER]
_present_group = set(bettifrombd_long['group'].unique())
group_categories = [g for g in _group_order_full if g in _present_group] + \
    sorted(_present_group - set(_group_order_full))

my_group_palette = {
    'homo-parental': 'dodgerblue',
    'homo-f1': 'lightskyblue',
    'hetero-parental': 'limegreen',
    'hetero-f1': 'palegreen',
}
# fall back to grey for any unexpected group not covered above
my_group_palette = {g: my_group_palette.get(g, 'grey') for g in group_categories}


## Scatterplot Betti along radii
def plot_radiivsBetti_scatterplot():
    n_cols = len(ctdim_categories)
    n_rows = len(cohort_categories)

    for adh in adh_categories:
        subset = bettifrombd_long[bettifrombd_long['adh_comb'] == adh]

        fig, axes = plt.subplots(
            nrows=n_rows, ncols=n_cols,
            figsize=(5 * n_cols, 5 * n_rows),
            sharex=True, sharey=True
        )

        for row, cohort in enumerate(cohort_categories):
            cohort_subset = subset[subset['cohort'] == cohort]
            for col, ctdim in enumerate(ctdim_categories):
                ax = axes[row, col]
                ctd_subset = cohort_subset[cohort_subset['celltype-dimension'] == ctdim]
                sns.scatterplot(
                    data=ctd_subset, x='radius', y='Betti',
                    hue='morphospace_type', palette=my_palette,
                    alpha=0.1, s=15, ax=ax
                )
                if row == 0:
                    ax.set_title(ctdim)
                ax.set_ylabel(f'{cohort}\nBetti' if col == 0 else '')
                ax.set_xlabel('radius' if row == n_rows - 1 else '')
                ax.grid(True)

        handles, labels = axes[0, 0].get_legend_handles_labels()
        fig.legend(handles, labels, loc='upper center', ncol=2, bbox_to_anchor=(0.5, 1.02))
        fig.suptitle(f'radii vs Betti ({adh})', y=1.05)

        for ax in axes.ravel():
            legend = ax.get_legend()
            if legend is not None:
                legend.remove()

        plt.savefig(base_path + f'radiivsBetti_scatter_{adh}.png', dpi=150, bbox_inches='tight')
        plt.close(fig)
        print(f'Saved: radiivsBetti_scatter_{adh}.png')

plot_radiivsBetti_scatterplot()


## Boxplots (value-uniform)
N_RADII_BOX = 20
PANEL_WIDTH = 14
PANEL_HEIGHT = 3

def get_value_uniform_radii(df, n=N_RADII_BOX):
    """Pick n radius values evenly spaced across the numeric range (0 to
    max), each snapped to the nearest radius value actually present in the
    data. May return fewer than n if snapping collapses duplicates in
    sparse regions."""
    radii = np.sort(df['radius'].unique())
    if len(radii) <= n:
        return radii.tolist()

    targets = np.linspace(radii.min(), radii.max(), n)

    idx = np.searchsorted(radii, targets)
    idx = np.clip(idx, 0, len(radii) - 1)

    # searchsorted gives the insertion point; check whether the neighbor
    # to the left is actually closer to the target than this index
    for i, t in enumerate(targets):
        j = idx[i]
        if j > 0 and abs(radii[j - 1] - t) < abs(radii[j] - t):
            idx[i] = j - 1

    idx = sorted(set(idx))  # dedupe in case snapping collapsed targets
    return radii[idx].tolist()

def plot_radiivsBetti_boxplots():
    n_rows = len(ctdim_categories)

    for adh in adh_categories:
        adh_subset = bettifrombd_long[bettifrombd_long['adh_comb'] == adh]

        fig, axes = plt.subplots(
            nrows=n_rows, ncols=1,
            figsize=(PANEL_WIDTH, PANEL_HEIGHT * n_rows),
        )
        if n_rows == 1:
            axes = [axes]

        legend_handles, legend_labels = None, None

        for row, ctdim in enumerate(ctdim_categories):
            ax = axes[row]
            ctd_subset = adh_subset[adh_subset['celltype-dimension'] == ctdim]

            radii_to_plot = get_value_uniform_radii(ctd_subset)
            plot_subset = ctd_subset[ctd_subset['radius'].isin(radii_to_plot)]

            sns.boxplot(
                data=plot_subset, x='radius', y='Betti',
                hue='group', palette=my_group_palette,
                order=radii_to_plot, hue_order=group_categories,
                width=0.8, fliersize=2, ax=ax
            )

            ax.set_ylabel(f'{ctdim}\nBetti', fontsize=9)
            ax.set_xlabel('')
            ax.grid(True, axis='y', alpha=0.3)
            ax.set_xticklabels([f'{r:.1f}' for r in radii_to_plot],
                                rotation=45, ha='right', fontsize=8)

            legend = ax.get_legend()
            if legend is not None:
                legend_handles = legend.legend_handles
                legend_labels = [t.get_text() for t in legend.get_texts()]
                legend.remove()

            if row == n_rows - 1:
                ax.set_xlabel('radius')

        if legend_handles is not None:
            fig.legend(legend_handles, legend_labels, loc='upper center',
                       ncol=2, bbox_to_anchor=(0.5, 1.01))

        fig.suptitle(f'Betti boxplots across radii ({adh})', y=1.02)
        fig.tight_layout()
        plt.savefig(
            base_path + f'radiivsBetti_boxplot_valu_{adh}.png',
            dpi=150, bbox_inches='tight'
        )
        plt.close(fig)
        print(f'Saved: radiivsBetti_boxplot_valu_{adh}.png')

plot_radiivsBetti_boxplots()


## Boxplots (rank uniform)
def get_rank_uniform_radii(df, n=N_RADII_BOX):
    """Pick n radius values evenly spaced by rank (index position) among
    the unique radii present, so dense clusters get proportionally more
    representation than sparse regions."""
    radii = np.sort(df['radius'].unique())
    if len(radii) <= n:
        return radii.tolist()

    idx = np.linspace(0, len(radii) - 1, n).round().astype(int)
    idx = sorted(set(idx))  # dedupe in case rounding collapsed neighbors
    return radii[idx].tolist()

def plot_betti_boxplots():
    n_rows = len(ctdim_categories)

    for adh in adh_categories:
        adh_subset = bettifrombd_long[bettifrombd_long['adh_comb'] == adh]

        fig, axes = plt.subplots(
            nrows=n_rows, ncols=1,
            figsize=(PANEL_WIDTH, PANEL_HEIGHT * n_rows),
        )
        if n_rows == 1:
            axes = [axes]

        legend_handles, legend_labels = None, None

        for row, ctdim in enumerate(ctdim_categories):
            ax = axes[row]
            ctd_subset = adh_subset[adh_subset['celltype-dimension'] == ctdim]

            radii_to_plot = get_rank_uniform_radii(ctd_subset)
            plot_subset = ctd_subset[ctd_subset['radius'].isin(radii_to_plot)]

            sns.boxplot(
                data=plot_subset, x='radius', y='Betti',
                hue='group', palette=my_group_palette,
                order=radii_to_plot, hue_order=group_categories,
                width=0.8, fliersize=2, ax=ax
            )

            ax.set_ylabel(f'{ctdim}\nBetti', fontsize=9)
            ax.set_xlabel('')
            ax.grid(True, axis='y', alpha=0.3)
            ax.set_xticklabels([f'{r:.1f}' for r in radii_to_plot],
                                rotation=45, ha='right', fontsize=8)

            legend = ax.get_legend()
            if legend is not None:
                legend_handles = legend.legend_handles
                legend_labels = [t.get_text() for t in legend.get_texts()]
                legend.remove()

            if row == n_rows - 1:
                ax.set_xlabel('radius')

        if legend_handles is not None:
            fig.legend(legend_handles, legend_labels, loc='upper center',
                       ncol=2, bbox_to_anchor=(0.5, 1.01))

        fig.suptitle(f'Betti boxplots across radii ({adh})', y=1.02)
        fig.tight_layout()
        plt.savefig(
            base_path + f'radiivsBetti_boxplot_ranku_{adh}.png',
            dpi=150, bbox_inches='tight'
        )
        plt.close(fig)
        print(f'Saved: radiivsBetti_boxplot_ranku_{adh}.png')

plot_betti_boxplots()