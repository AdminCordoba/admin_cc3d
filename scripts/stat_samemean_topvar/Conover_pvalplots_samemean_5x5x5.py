import pandas as pd
import matplotlib
matplotlib.use("Agg")  # headless rendering, avoids Qt/Wayland issues
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
from matplotlib.ticker import MaxNLocator


#### P-vals plots ####
"""
For each adh_comb in the input data, produces one figure with 6 horizontal
panels (X-0, X-1, A-0, A-1, B-0, B-1), plotting p_value vs radius, colored
by significance category.
"""

INPUT_CSV = "/home/adminc/Documents/admin_cc3d/Figures/stats/5_samemean_topo_bd/5x5x5/radii0_5_rmax/conover_results.csv" 
OUTPUT_DIR = "/home/adminc/Documents/admin_cc3d/Figures/stats/5_samemean_topo_bd/5x5x5/radii0_5_rmax/"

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
