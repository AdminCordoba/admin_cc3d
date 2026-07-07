import math
import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")  # headless rendering, avoids Qt/Wayland issues
import matplotlib.pyplot as plt
import seaborn as sns

# Plot H0 and H1 along radii
"""
plot_radius_swarmplots.py

For each unique `adh_comb`, builds a grid of jittered stripplots of `radius`
(x-axis, treated as a categorical/discrete variable) vs each of a list of
numeric variables (y-axis), colored (hue) by `morphospace_type`. Points are
randomly jittered horizontally so overlapping values fan out and remain
visible, even in dense subplots. One PNG figure is saved per `adh_comb`
value.
"""

samemean_topological = pd.read_csv('/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/resultados_topologicos_same_mean/simplices.csv')
print(samemean_topological.head(50))
print(samemean_topological.columns)
print(samemean_topological['adh_comb'].unique())
print(samemean_topological.groupby(['adh_comb', 'morphospace_type'])['radius'].unique())

INPUT_PATH = "/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/resultados_topologicos_same_mean/simplices.csv"

OUTPUT_DIR = "/home/adminc/Documents/admin_cc3d/Figures/stats/samemean_topo"

VARIABLES = [
    "H0_A",
    "H1_A",
    "H0_B",
    "H1_B",
    "H0_A+B_sum",
    "H1_A+B_sum",
    "H0_total",
    "H1_total",
    "simplices_dim0_A",
    "simplices_dim1_A",
    "simplices_dim2_A",
    "simplices_dim0_B",
    "simplices_dim1_B",
    "simplices_dim2_B",
    "simplices_dim0_A+B_sum",
    "simplices_dim1_A+B_sum",
    "simplices_dim2_A+B_sum",
    "simplices_dim0_total",
    "simplices_dim1_total",
    "simplices_dim2_total",
]

X_VAR = "radius"
HUE_VAR = "morphospace_type"
ADH_COMB_VAR = "adh_comb"

N_COLS = 4  # subplot grid columns; rows are computed automatically


def load_data(path: str) -> pd.DataFrame:
    """Load the dataframe from CSV."""
    return pd.read_csv(path)


def plot_strip_grid_for_adh_comb(df_sub: pd.DataFrame, adh_comb_value, output_dir: str):
    """Build one figure with a grid of jittered stripplots (radius vs each
    variable) for a single adh_comb subset, colored by morphospace_type."""

    n_vars = len(VARIABLES)
    n_rows = math.ceil(n_vars / N_COLS)

    fig, axes = plt.subplots(
        n_rows, N_COLS, figsize=(4.5 * N_COLS, 3.8 * n_rows), squeeze=False
    )
    axes_flat = axes.flatten()

    hue_order = sorted(df_sub[HUE_VAR].dropna().unique())

    # Stripplot needs a categorical x-axis. Radius takes a fixed set of
    # discrete values across simulations, so round it for clean grouping
    # and sort numerically for the plotting order.
    df_sub = df_sub.copy()
    df_sub["_radius_cat"] = df_sub[X_VAR].round(3)
    radius_order = sorted(df_sub["_radius_cat"].unique())

    for i, var in enumerate(VARIABLES):
        ax = axes_flat[i]
        if var not in df_sub.columns:
            ax.set_title(f"{var} (missing)", fontsize=9, color="red")
            ax.axis("off")
            continue

        sns.stripplot(
            data=df_sub,
            x="_radius_cat",
            y=var,
            hue=HUE_VAR,
            order=radius_order,
            hue_order=hue_order,
            dodge=False,
            jitter=0.3,
            alpha=0.5,
            size=2.5,
            linewidth=0,
            ax=ax,
            legend=(i == 0),  # only show legend once, on first subplot
        )
        ax.set_title(var, fontsize=10)
        ax.set_xlabel(X_VAR)
        ax.set_ylabel("")
        ax.tick_params(axis="x", rotation=90, labelsize=6)

    # Turn off any unused axes (if n_vars doesn't fill the grid exactly)
    for j in range(n_vars, len(axes_flat)):
        axes_flat[j].axis("off")

    # Move the legend (captured from first subplot) to a shared location
    handles, labels = axes_flat[0].get_legend_handles_labels()
    if axes_flat[0].get_legend() is not None:
        axes_flat[0].get_legend().remove()
    fig.legend(
        handles,
        labels,
        title=HUE_VAR,
        loc="upper center",
        bbox_to_anchor=(0.5, 1.02),
        ncol=len(hue_order),
        frameon=False,
    )

    fig.suptitle(f"adh_comb = {adh_comb_value}", fontsize=14, y=1.05)
    fig.tight_layout()

    os.makedirs(output_dir, exist_ok=True)
    out_path = os.path.join(output_dir, f"topologicalbyradius_{adh_comb_value}.png")
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_path}")


def main():
    df = load_data(INPUT_PATH)

    missing_required = [c for c in (X_VAR, HUE_VAR, ADH_COMB_VAR) if c not in df.columns]
    if missing_required:
        raise KeyError(f"Missing required columns in dataframe: {missing_required}")

    for adh_comb_value, df_sub in df.groupby(ADH_COMB_VAR):
        plot_strip_grid_for_adh_comb(df_sub, adh_comb_value, OUTPUT_DIR)


if __name__ == "__main__":
    main()