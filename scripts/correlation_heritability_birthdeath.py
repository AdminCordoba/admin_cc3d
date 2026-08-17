import pandas as pd
pd.set_option('display.max_colwidth', None)
pd.set_option('display.max_rows', None)
import itertools
from pathlib import Path
import matplotlib
matplotlib.use("Agg")  # non-interactive backend; no display/Qt needed for saving PNGs
import matplotlib.pyplot as plt
import numpy as np


# ## Parental vs f1 scatterplot
# """
# For each unique `adh_comb`, produces one figure with:
#   - 6 columns (vertical panels), one per (morphospace_type, celltype) combo,
#     ordered left -> right as: hetero-B, homo-B, hetero-A, homo-A, hetero-X, homo-X
#   - N_RADII_SAMPLE rows, one per a uniformly-sampled subset of the unique
#     radius values present for that adh_comb
#   - Each cell is a scatter of parental (x-axis) vs f1 (y-axis) Betti values,
#     at the row's radius, for that column's (morphospace_type, celltype).
#     Since parental/f1 cohorts can have different numbers of sim_id replicates,
#     all pairwise combinations (cartesian product) of parental x f1 sim values
#     are plotted. Betti_0 and Betti_1 are distinguished by hue. A small random
#     jitter is added to each point so that overlapping (identical) Betti
#     values can still be visually distinguished.
# """

# INPUT_CSV = "/home/adminc/Documents/admin_cc3d/Output/tda_heritability/bettifrombd.csv"
# OUTDIR = "/home/adminc/Documents/admin_cc3d/Figures/stats/6_heritability_topo_bd/cohort_analysis/"

# N_RADII_SAMPLE = 20
# SELECTED_RADII = np.linspace(1, 20, 20)

# # Left -> right column order (per the spec: each named panel sits to the
# # left of the one named before it, so the list below is already in the
# # final left-to-right spatial order).
# PANEL_ORDER = [
#     ("homo", "X"),
#     ("hetero", "X"),
#     ("homo", "A"),
#     ("hetero", "A"),
#     ("homo", "B"),
#     ("hetero", "B"),
# ]

# BETTI_COLS = ["Betti_0", "Betti_1"]
# BETTI_COLORS = {"Betti_0": "#1f77b4", "Betti_1": "#d62728"}
# BETTI_ZORDER = {"Betti_0": 3, "Betti_1": 2}

# POINT_SIZE = 8
# POINT_ALPHA = 0.5
# SUBPLOT_SIZE = (1.6, 1.4)  # (width, height) inches per cell
# DPI = 150

# PARENTAL_LABEL = "parental"
# F1_LABEL = "f1"

# # --- Jitter settings ---
# # Betti values are integers, so many points land exactly on top of each
# # other. JITTER_STD is the standard deviation (in data units) of the
# # Gaussian jitter added independently to x and y. JITTER_SEED keeps the
# # jitter reproducible across runs.
# JITTER_STD = 0.16
# JITTER_SEED = 0
# _rng = np.random.default_rng(JITTER_SEED)

# def add_jitter(values: np.ndarray, std: float = JITTER_STD) -> np.ndarray:
#     """Add Gaussian jitter to an array of values."""
#     values = np.asarray(values, dtype=float)
#     return values + _rng.normal(loc=0.0, scale=std, size=values.shape)

# def sample_radii(radii_values: np.ndarray, n: int) -> np.ndarray:
#     """Uniformly sample n values (by rank) from the sorted unique radii."""
#     uniq = np.sort(np.unique(radii_values))
#     if len(uniq) <= n:
#         return uniq
#     idx = np.linspace(0, len(uniq) - 1, n).round().astype(int)
#     idx = np.unique(idx)
#     return uniq[idx]

# def resolve_radii(radii_values: np.ndarray) -> np.ndarray:
#     """
#     Return the radii to plot: either SELECTED_RADII (each snapped to the
#     nearest value actually present), or N_RADII_SAMPLE uniformly-sampled
#     unique values.
#     """
#     uniq = np.sort(np.unique(radii_values))
#     if SELECTED_RADII is not None:
#         snapped = [uniq[np.abs(uniq - r).argmin()] for r in SELECTED_RADII]
#         return np.unique(snapped)
#     return sample_radii(radii_values, N_RADII_SAMPLE)

# def nearest_rows_at_radius(data: pd.DataFrame, target_radius: float) -> pd.DataFrame:
#     """
#     For each sim_id in `data`, pick the row whose radius is closest to
#     target_radius. Handles cohorts/sims that don't share an identical
#     radius grid.
#     """
#     if data.empty:
#         return data
#     idx = (
#         data.assign(_diff=(data["radius"] - target_radius).abs())
#         .groupby("sim_id")["_diff"]
#         .idxmin()
#     )
#     return data.loc[idx]

# def plot_cell(ax, cell_df: pd.DataFrame, radius: float):
#     parental = nearest_rows_at_radius(
#         cell_df[cell_df["cohort"] == PARENTAL_LABEL], radius
#     )
#     f1 = nearest_rows_at_radius(cell_df[cell_df["cohort"] == F1_LABEL], radius)

#     for betti_col in BETTI_COLS:
#         if parental.empty or f1.empty:
#             continue

#         x_vals, y_vals = zip(
#             *itertools.product(parental[betti_col], f1[betti_col])
#         )

#         x_jittered = add_jitter(x_vals)
#         y_jittered = add_jitter(y_vals)

#         ax.scatter(
#             x_jittered,
#             y_jittered,
#             s=POINT_SIZE,
#             alpha=POINT_ALPHA,
#             color=BETTI_COLORS[betti_col],
#             label=betti_col,
#             linewidths=0,
#             zorder=BETTI_ZORDER[betti_col]
#         )

#     ax.tick_params(labelsize=5)

# def plot_adh_comb(df: pd.DataFrame, adh_comb: str, outdir: Path):
#     sub = df[df["adh_comb"] == adh_comb]
#     radii = resolve_radii(sub["radius"].values)

#     n_rows = len(radii)
#     n_cols = len(PANEL_ORDER)

#     fig, axes = plt.subplots(
#         nrows=n_rows,
#         ncols=n_cols,
#         figsize=(SUBPLOT_SIZE[0] * n_cols, SUBPLOT_SIZE[1] * n_rows),
#         squeeze=False,
#     )

#     for row_idx, radius in enumerate(radii):
#         for col_idx, (morph, celltype) in enumerate(PANEL_ORDER):
#             ax = axes[row_idx, col_idx]
#             cell_df = sub[
#                 (sub["morphospace_type"] == morph) & (sub["celltype"] == celltype)
#             ]
#             plot_cell(ax, cell_df, radius)

#             # Column titles on top row
#             if row_idx == 0:
#                 ax.set_title(f"{morph}-{celltype}", fontsize=7)

#             # Row labels (radius) on leftmost column
#             if col_idx == 0:
#                 ax.set_ylabel(f"r={radius:.2f}\nf1", fontsize=5)
#             else:
#                 ax.set_ylabel("")

#             # x label only on bottom row
#             if row_idx == n_rows - 1:
#                 ax.set_xlabel("parental", fontsize=5)

#     # Single shared legend for Betti_0 / Betti_1
#     handles = [
#         plt.Line2D(
#             [0], [0], marker="o", color="w", markerfacecolor=BETTI_COLORS[c],
#             markersize=6, label=c,
#         )
#         for c in BETTI_COLS
#     ]
#     fig.legend(handles=handles, loc="upper center", ncol=2, fontsize=8,
#                bbox_to_anchor=(0.5, 1.005))

#     fig.suptitle(f"adh_comb = {adh_comb}", fontsize=10, y=1.02)
#     fig.tight_layout(rect=[0, 0, 1, 0.98])

#     outpath = outdir / f"parentalvsf1_betti_{adh_comb}.png"
#     fig.savefig(outpath, dpi=DPI, bbox_inches="tight")
#     plt.close(fig)
#     return outpath

# def main():
#     outdir = Path(OUTDIR)

#     df = pd.read_csv(INPUT_CSV)
 
#     for adh_comb in sorted(df["adh_comb"].unique()):
#         outpath = plot_adh_comb(df, adh_comb, outdir)
#         print(f"Saved {outpath}")

# if __name__ == "__main__":
#     main()


## Spearman correlation of parental vs f1 Betti values

