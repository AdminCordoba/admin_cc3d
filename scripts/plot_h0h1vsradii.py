import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")  # headless rendering, avoids Qt/Wayland issues
import matplotlib.pyplot as plt
import seaborn as sns

sm_topo = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/resultados_topologicos_same_mean/simplices.csv')
print(sm_topo.head(50))
print(sm_topo.columns)
print(sm_topo['adh_comb'].unique())
print(sm_topo.groupby(['adh_comb', 'morphospace_type'])['radius'].unique())


# #### Strip-plot H0 and H1 along radii ####
# """
# For each unique `adh_comb`, builds a grid of jittered stripplots of `radius`
# (x-axis, treated as a categorical/discrete variable) vs each of a list of
# numeric variables (y-axis), colored (hue) by `morphospace_type`. Points are
# randomly jittered horizontally so overlapping values fan out and remain
# visible, even in dense subplots. One PNG figure is saved per `adh_comb`
# value.
# """

# INPUT_PATH = "/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/resultados_topologicos_same_mean/simplices.csv"

OUTPUT_DIR = "/home/adminc/Documents/admin_cc3d/Figures/stats/samemean_topo"

# # Rows = metric type, columns = celltype. The grid is built as
# # ROW_METRICS x CELLTYPES, with each cell's column name assembled as
# # f"{metric}_{celltype}" (e.g. "H0_A", "simplices_dim2_total").
ROW_METRICS = [
    "H0",
    "H1",
    "simplices_dim0",
    "simplices_dim1",
    "simplices_dim2",
]

# CELLTYPES = ["A", "B", "A+B_sum", "total"]

X_VAR = "radius"
# HUE_VAR = "morphospace_type"
ADH_COMB_VAR = "adh_comb"


# def load_data(path: str) -> pd.DataFrame:
#     """Load the dataframe from CSV."""
#     return pd.read_csv(path)


# def plot_strip_grid_for_adh_comb(df_sub: pd.DataFrame, adh_comb_value, output_dir: str):
#     """Build one figure with a grid of jittered stripplots (radius vs each
#     variable) for a single adh_comb subset, colored by morphospace_type.
#     Rows correspond to metric type (H0, H1, simplices_dim0/1/2); columns
#     correspond to celltype (A, B, A+B_sum, total)."""

#     n_rows = len(ROW_METRICS)
#     n_cols = len(CELLTYPES)

#     fig, axes = plt.subplots(
#         n_rows, n_cols, figsize=(4.5 * n_cols, 3.8 * n_rows), squeeze=False
#     )

#     hue_order = sorted(df_sub[HUE_VAR].dropna().unique())

#     # Stripplot needs a categorical x-axis. Radius takes a fixed set of
#     # discrete values across simulations, so round it for clean grouping
#     # and sort numerically for the plotting order.
#     df_sub = df_sub.copy()
#     df_sub["_radius_cat"] = df_sub[X_VAR].round(3)
#     radius_order = sorted(df_sub["_radius_cat"].unique())

#     legend_captured = False

#     for row, metric in enumerate(ROW_METRICS):
#         for col, celltype in enumerate(CELLTYPES):
#             var = f"{metric}_{celltype}"
#             ax = axes[row, col]

#             if var not in df_sub.columns:
#                 ax.set_title(f"{var} (missing)", fontsize=9, color="red")
#                 ax.axis("off")
#                 continue

#             sns.stripplot(
#                 data=df_sub,
#                 x="_radius_cat",
#                 y=var,
#                 hue=HUE_VAR,
#                 order=radius_order,
#                 hue_order=hue_order,
#                 dodge=False,
#                 jitter=0.3,
#                 alpha=0.5,
#                 size=2.5,
#                 linewidth=0,
#                 ax=ax,
#                 legend=(not legend_captured),  # only show legend once
#             )
#             if not legend_captured and ax.get_legend() is not None:
#                 legend_captured = True

#             ax.set_ylabel(metric if col == 0 else "")
#             ax.set_xlabel(X_VAR if row == n_rows - 1 else "")
#             ax.tick_params(axis="x", rotation=90, labelsize=6)
#             if row != n_rows - 1:
#                 ax.tick_params(axis="x", labelbottom=False)

#             # Column headers (celltype) on the top row only
#             if row == 0:
#                 ax.set_title(celltype, fontsize=12, fontweight="bold")

#     # Find the axis that captured the legend and pull its handles/labels
#     legend_ax = next(a for a in axes.flatten() if a.get_legend() is not None)
#     handles, labels = legend_ax.get_legend_handles_labels()
#     legend_ax.get_legend().remove()
#     fig.legend(
#         handles,
#         labels,
#         title=HUE_VAR,
#         loc="upper center",
#         bbox_to_anchor=(0.5, 1.02),
#         ncol=len(hue_order),
#         frameon=False,
#     )

#     fig.suptitle(f"adh_comb = {adh_comb_value}", fontsize=14, y=1.05)
#     fig.tight_layout()

#     os.makedirs(output_dir, exist_ok=True)
#     out_path = os.path.join(output_dir, f"topologicalbyradius_{adh_comb_value}.png")
#     fig.savefig(out_path, dpi=150, bbox_inches="tight")
#     plt.close(fig)
#     print(f"Saved: {out_path}")


# def main():
#     df = load_data(INPUT_PATH)

#     missing_required = [c for c in (X_VAR, HUE_VAR, ADH_COMB_VAR) if c not in df.columns]
#     if missing_required:
#         raise KeyError(f"Missing required columns in dataframe: {missing_required}")

#     for adh_comb_value, df_sub in df.groupby(ADH_COMB_VAR):
#         plot_strip_grid_for_adh_comb(df_sub, adh_comb_value, OUTPUT_DIR)


# if __name__ == "__main__":
#     main()


# #### Boxplot H0 and H1 along radii ####
# """
# For each unique `adh_comb`, builds a 5x4 grid of boxplots: rows are metric
# type (H0, H1, simplices_dim0/1/2), columns are celltype (A, B, A+B_sum,
# total). At each unique `radius` value, two boxes are drawn side by side —
# one for the 'homo' morphospace_type and one for 'hetero'. One PNG figure is
# saved per `adh_comb` value.
# """
# HUE_ORDER = ["hetero", "homo"]

# def load_data(path: str) -> pd.DataFrame:
#     """Load the dataframe from CSV."""
#     return pd.read_csv(path)


# def plot_box_grid_for_adh_comb(df_sub: pd.DataFrame, adh_comb_value, output_dir: str):
#     """Build one figure with a grid of boxplots (radius vs each variable)
#     for a single adh_comb subset, with side-by-side homo/hetero boxes at
#     each radius value. Rows correspond to metric type (H0, H1,
#     simplices_dim0/1/2); columns correspond to celltype (A, B, A+B_sum,
#     total)."""

#     n_rows = len(ROW_METRICS)
#     n_cols = len(CELLTYPES)

#     fig, axes = plt.subplots(
#         n_rows, n_cols, figsize=(4.5 * n_cols, 3.8 * n_rows), squeeze=False
#     )

#     # Boxplot needs a categorical x-axis. Radius takes a fixed set of
#     # discrete values across simulations, so round it for clean grouping
#     # and sort numerically for the plotting order.
#     df_sub = df_sub.copy()
#     df_sub["_radius_cat"] = df_sub[X_VAR].round(3)
#     radius_order = sorted(df_sub["_radius_cat"].unique())

#     # Keep only homo/hetero rows (drops 'mixed' or any other category)
#     df_sub = df_sub[df_sub[HUE_VAR].isin(HUE_ORDER)]

#     legend_captured = False

#     for row, metric in enumerate(ROW_METRICS):
#         for col, celltype in enumerate(CELLTYPES):
#             var = f"{metric}_{celltype}"
#             ax = axes[row, col]

#             if var not in df_sub.columns:
#                 ax.set_title(f"{var} (missing)", fontsize=9, color="red")
#                 ax.axis("off")
#                 continue

#             sns.boxplot(
#                 data=df_sub,
#                 x="_radius_cat",
#                 y=var,
#                 hue=HUE_VAR,
#                 order=radius_order,
#                 hue_order=HUE_ORDER,
#                 dodge=True,
#                 width=0.7,
#                 fliersize=1.5,
#                 linewidth=0.7,
#                 ax=ax,
#                 legend=(not legend_captured),  # only show legend once
#             )
#             if not legend_captured and ax.get_legend() is not None:
#                 legend_captured = True

#             ax.set_ylabel(metric if col == 0 else "")
#             ax.set_xlabel(X_VAR if row == n_rows - 1 else "")
#             ax.tick_params(axis="x", rotation=90, labelsize=6)
#             if row != n_rows - 1:
#                 ax.tick_params(axis="x", labelbottom=False)

#             # Column headers (celltype) on the top row only
#             if row == 0:
#                 ax.set_title(celltype, fontsize=12, fontweight="bold")

#     # Find the axis that captured the legend and pull its handles/labels
#     legend_ax = next(a for a in axes.flatten() if a.get_legend() is not None)
#     handles, labels = legend_ax.get_legend_handles_labels()
#     legend_ax.get_legend().remove()
#     fig.legend(
#         handles,
#         labels,
#         title=HUE_VAR,
#         loc="upper center",
#         bbox_to_anchor=(0.5, 1.02),
#         ncol=len(HUE_ORDER),
#         frameon=False,
#     )

#     fig.suptitle(f"adh_comb = {adh_comb_value}", fontsize=14, y=1.05)
#     fig.tight_layout()

#     os.makedirs(output_dir, exist_ok=True)
#     out_path = os.path.join(output_dir, f"topobyrad_boxplot_{adh_comb_value}.png")
#     fig.savefig(out_path, dpi=150, bbox_inches="tight")
#     plt.close(fig)
#     print(f"Saved: {out_path}")


# def main():
#     df = load_data(INPUT_PATH)

#     missing_required = [c for c in (X_VAR, HUE_VAR, ADH_COMB_VAR) if c not in df.columns]
#     if missing_required:
#         raise KeyError(f"Missing required columns in dataframe: {missing_required}")

#     for adh_comb_value, df_sub in df.groupby(ADH_COMB_VAR):
#         plot_box_grid_for_adh_comb(df_sub, adh_comb_value, OUTPUT_DIR)


# if __name__ == "__main__":
#     main()


#### P-vals plots ####
INPUT_PATH = "/home/adminc/Documents/admin_cc3d/Figures/stats/samemean_topo/conover_results.csv"

CELLTYPES = ["A", "B", "A.B_sum", "total"]

pval_palette = {
    '≤ 0.01':          'red',
    '0.01 < p ≤ 0.05': 'orange',
    '> 0.05':          'steelblue'
}

def load_data(path: str) -> pd.DataFrame:
    """Load the dataframe from CSV."""
    return pd.read_csv(path)


def plot_pvals(df_sub: pd.DataFrame, adh_comb_value, output_dir: str):
    """Build one figure with a grid of scatter plots for the pvals from Conover test (radius vs each variable)
    for a single adh_comb subset. Rows correspond to metric type (H0, H1, simplices_dim0/1/2); columns 
    correspond to celltype (A, B, A.B_sum, total)."""

    n_rows = len(ROW_METRICS)
    n_cols = len(CELLTYPES)

    fig, axes = plt.subplots(
        n_rows, n_cols, figsize=(4.5 * n_cols, 3.8 * n_rows), squeeze=False
    )

    legend_captured = False

    for row, metric in enumerate(ROW_METRICS):
        for col, celltype in enumerate(CELLTYPES):

            var = f"{metric}_{celltype}"
            ax = axes[row, col]

            current = df_sub[df_sub["tested_var"] == var]

            if current.empty:
                ax.set_title(f"{var}\n(no data)", fontsize=9)
                ax.axis("off")
                continue

            sns.scatterplot(
                data=current,
                x="radius",
                y="p_value",
                hue="significance",
                hue_order=['≤ 0.01', '0.01 < p ≤ 0.05', '> 0.05'],
                palette=pval_palette,
                s=50,
                ax=ax,
                legend=not legend_captured,
            )

            if not legend_captured and ax.get_legend() is not None:
                legend_captured = True
            
            ax.axhline(y=0.05, color='orange', linestyle='--', linewidth=1)
            ax.axhline(y=0.01, color='red',    linestyle='--', linewidth=1)

            ax.set_ylabel(metric if col == 0 else "")
            ax.set_xlabel(X_VAR if row == n_rows - 1 else "")
            ax.tick_params(axis="x", rotation=90, labelsize=6)
            if row != n_rows - 1:
                ax.tick_params(axis="x", labelbottom=False)

            # Column headers (celltype) on the top row only
            if row == 0:
                ax.set_title(celltype, fontsize=12, fontweight="bold")

    # Find the axis that captured the legend and pull its handles/labels
    legend_ax = None
    for a in axes.flatten():
        if a.get_legend() is not None:
            legend_ax = a
            break

    if legend_ax is not None:
        handles, labels = legend_ax.get_legend_handles_labels()
        legend_ax.get_legend().remove()

    fig.legend(
        handles,
        labels,
        title="significance",
        loc="upper center",
        bbox_to_anchor=(0.5, 1.02),
        ncol=3,
        frameon=False,
    )

    fig.suptitle(f"adh_comb = {adh_comb_value}", fontsize=14, y=1.05)
    fig.tight_layout()

    os.makedirs(output_dir, exist_ok=True)
    out_path = os.path.join(output_dir, f"pvals_{adh_comb_value}.png")
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_path}")


def main():
    df = load_data(INPUT_PATH)

    for adh_comb_value, df_sub in df.groupby(ADH_COMB_VAR):
        plot_pvals(df_sub, adh_comb_value, OUTPUT_DIR)


if __name__ == "__main__":
    main()
