"""
Plots de Betti vs radio (1 figura por adh_comb):

  python plot_betti.py                       # corre los tres tipos
  python plot_betti.py scatter hist          # sólo algunos
  python plot_betti.py boxplot

  scatter : radius vs Betti, 1 panel por celltype-dimension
  hist    : histogramas de Betti a radios adaptativos
  boxplot : boxplots a lo largo de los radios (N_RADII_BOX radios equiespaciados del grid)

Requiere el CSV de Betti generado por el pipeline (python betti_pipeline.py compute).
Cada grupo (adh_comb, celltype, dimension) tiene su propio grid de radios 0, 0.5, 1, ... hasta
cubrir su radio máximo de muerte (columna r_max_death; ver betti_pipeline.py);
homo y hetero comparten el grid dentro de cada panel.
"""
import argparse

import matplotlib
matplotlib.use("Agg")  # headless rendering
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.patches import Patch

import compute_betti_from_birthdeath_samemean_5x5x5 as bp

# ----------------------------------------------------------------------
# CONFIG: scatter
# ----------------------------------------------------------------------
SCATTER_NROWS, SCATTER_NCOLS = 2, 3
SCATTER_FIG_SIZE = (15, 10)
SCATTER_ALPHA = 0.1
SCATTER_POINT_SIZE = 15

# ----------------------------------------------------------------------
# CONFIG: histogramas
# ----------------------------------------------------------------------
N_RADII_HIST = 10
HIST_PANEL_WIDTH = 3.0
HIST_PANEL_HEIGHT = 2.6

# ----------------------------------------------------------------------
# CONFIG: boxplots
# ----------------------------------------------------------------------
N_RADII_BOX = 20
BOX_PANEL_WIDTH = 14
BOX_PANEL_HEIGHT = 3
HUE_ORDER = ["homo", "hetero"]


# ======================================================================
# CARGA
# ======================================================================
def read_betti():
    """Lee bp.BETTI_CSV (generado con `python betti_pipeline.py compute`)."""
    betti_df = pd.read_csv(bp.BETTI_CSV, dtype={"adh_comb": str, "sim_name": str,
                                                "celltype": str, "morphospace_type": str})
    print(f"{bp.BETTI_CSV.name}: {betti_df.shape}")
    betti_df["celltype-dimension"] = (betti_df["celltype"].astype(str) + "-"
                                      + betti_df["dimension"].astype(str))
    return betti_df


# ======================================================================
# SCATTER
# ======================================================================
def plot_scatter(betti_df, adh_categories, ctdim_categories):
    for adh in adh_categories:
        subset = betti_df[betti_df["adh_comb"] == adh]

        fig, axes = plt.subplots(nrows=SCATTER_NROWS, ncols=SCATTER_NCOLS,
                                 figsize=SCATTER_FIG_SIZE)
        axes_flat = axes.ravel("F")  # columnas = celltype, filas = dimensión

        for ax, ctdim in zip(axes_flat, ctdim_categories):
            ctd_subset = subset[subset["celltype-dimension"] == ctdim]
            sns.scatterplot(
                data=ctd_subset, x="radius", y="Betti",
                hue="morphospace_type", palette=bp.PALETTE,
                alpha=SCATTER_ALPHA, s=SCATTER_POINT_SIZE, ax=ax,
            )
            ax.set_xlabel(ctdim)
            ax.grid(True)

        handles, labels = axes_flat[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.02))
        fig.suptitle(f"radii vs Betti ({adh})")

        for ax in axes_flat:
            legend = ax.get_legend()
            if legend is not None:
                legend.remove()

        bp.save_fig(fig, f"radiivsBetti_scatter_{adh}.png")
        plt.close(fig)


# ======================================================================
# HISTOGRAMAS
# ======================================================================
def get_adaptive_radii(df, n=N_RADII_HIST):
    """Elige n radios concentrados donde la mediana de Betti cambia más rápido.
    Si la señal es plana, cae a espaciado uniforme por rango."""
    radii = np.sort(df["radius"].unique())
    if len(radii) <= n:
        return radii.tolist()

    medians = df.groupby("radius")["Betti"].median().reindex(radii)
    medians = medians.ffill().bfill()

    diffs = np.abs(np.diff(medians.values))
    cum = np.concatenate([[0], np.cumsum(diffs)])

    if cum[-1] == 0:
        idx = np.linspace(0, len(radii) - 1, n).round().astype(int)
        return np.sort(radii[idx]).tolist()

    cum_norm = cum / cum[-1]
    targets = np.linspace(0, 1, n)
    chosen_idx = sorted(set(
        min(np.searchsorted(cum_norm, t), len(radii) - 1) for t in targets
    ))

    # si los duplicados bajaron el conteo, rellenar con índices uniformes
    if len(chosen_idx) < n:
        all_idx = np.linspace(0, len(radii) - 1, n * 2).round().astype(int)
        for i in all_idx:
            if len(chosen_idx) >= n:
                break
            if i not in chosen_idx:
                chosen_idx.append(int(i))
        chosen_idx = sorted(set(chosen_idx))

    return radii[chosen_idx].tolist()


def plot_hist(betti_df, adh_categories, ctdim_categories):
    n_cols = len(ctdim_categories)

    for adh in adh_categories:
        adh_subset = betti_df[betti_df["adh_comb"] == adh]

        col_radii = {
            ctdim: get_adaptive_radii(adh_subset[adh_subset["celltype-dimension"] == ctdim])
            for ctdim in ctdim_categories
        }
        n_rows = max(len(r) for r in col_radii.values())

        fig, axes = plt.subplots(
            nrows=n_rows, ncols=n_cols,
            figsize=(HIST_PANEL_WIDTH * n_cols, HIST_PANEL_HEIGHT * n_rows),
            squeeze=False,
        )

        for col, ctdim in enumerate(ctdim_categories):
            ctd_subset = adh_subset[adh_subset["celltype-dimension"] == ctdim]
            radii_to_plot = col_radii[ctdim]

            for row in range(n_rows):
                ax = axes[row, col]

                if row >= len(radii_to_plot):
                    ax.axis("off")
                    continue

                r = radii_to_plot[row]
                r_subset = ctd_subset[ctd_subset["radius"] == r]

                sns.histplot(
                    data=r_subset, x="Betti", hue="morphospace_type",
                    palette=bp.PALETTE, multiple="dodge", discrete=True,
                    shrink=0.8, ax=ax,
                )
                ax.grid(True, axis="y", alpha=0.3)
                ax.set_xlabel("")
                ax.set_ylabel("")
                ax.set_title(f"r={r:.2f}", fontsize=8)

                legend = ax.get_legend()
                if legend is not None:
                    legend.remove()

                if row == n_rows - 1:
                    ax.set_xlabel("Betti")

            axes[0, col].annotate(
                ctdim, xy=(0.5, 1.35), xycoords="axes fraction",
                ha="center", fontsize=11, fontweight="bold",
            )

        legend_handles = [Patch(facecolor=color, label=label)
                          for label, color in bp.PALETTE.items()]
        fig.legend(legend_handles, list(bp.PALETTE.keys()), loc="upper center",
                   ncol=2, bbox_to_anchor=(0.5, 1.02))

        fig.suptitle(f"Betti distribution across radii ({adh})", y=1.05)
        fig.tight_layout()
        bp.save_fig(fig, f"radiivsBetti_hist_{adh}.png")
        plt.close(fig)


# ======================================================================
# BOXPLOTS
# ======================================================================
def get_box_radii(df, n=N_RADII_BOX):
    """n radios equiespaciados por posición entre los radios únicos presentes
    (el grid ya es uniforme, así que equivale a equiespaciarlos por valor)."""
    radii = np.sort(df["radius"].unique())
    if len(radii) <= n:
        return radii.tolist()

    idx = np.linspace(0, len(radii) - 1, n).round().astype(int)
    idx = sorted(set(idx))
    return radii[idx].tolist()


def plot_boxplot(betti_df, adh_categories, ctdim_categories):
    n_rows = len(ctdim_categories)

    for adh in adh_categories:
        adh_subset = betti_df[betti_df["adh_comb"] == adh]

        fig, axes = plt.subplots(
            nrows=n_rows, ncols=1,
            figsize=(BOX_PANEL_WIDTH, BOX_PANEL_HEIGHT * n_rows),
            squeeze=False,
        )
        axes = axes.ravel()

        legend_handles, legend_labels = None, None

        for row, ctdim in enumerate(ctdim_categories):
            ax = axes[row]
            ctd_subset = adh_subset[adh_subset["celltype-dimension"] == ctdim]

            radii_to_plot = get_box_radii(ctd_subset)
            plot_subset = ctd_subset[ctd_subset["radius"].isin(radii_to_plot)]

            sns.boxplot(
                data=plot_subset, x="radius", y="Betti",
                hue="morphospace_type", palette=bp.PALETTE,
                order=radii_to_plot, hue_order=HUE_ORDER,
                width=0.7, fliersize=2, ax=ax,
            )

            ax.set_ylabel(f"{ctdim}\nBetti", fontsize=9)
            ax.set_xlabel("")
            ax.grid(True, axis="y", alpha=0.3)
            ax.set_xticks(range(len(radii_to_plot)))
            ax.set_xticklabels([f"{r:.1f}" for r in radii_to_plot],
                               rotation=45, ha="right", fontsize=8)

            legend = ax.get_legend()
            if legend is not None:
                legend_handles = legend.legend_handles
                legend_labels = [t.get_text() for t in legend.get_texts()]
                legend.remove()

            if row == n_rows - 1:
                ax.set_xlabel("radius")

        if legend_handles is not None:
            fig.legend(legend_handles, legend_labels, loc="upper center",
                       ncol=2, bbox_to_anchor=(0.5, 1.01))

        fig.suptitle(f"Betti boxplots across radii ({adh})", y=1.02)
        fig.tight_layout()
        bp.save_fig(fig, f"radiivsBetti_boxplot_{adh}.png")
        plt.close(fig)


# ======================================================================
# MAIN
# ======================================================================
PLOTS = {"scatter": plot_scatter, "hist": plot_hist, "boxplot": plot_boxplot}

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("plots", nargs="*", choices=list(PLOTS),
                        help="tipos a generar (por defecto, todos)")
    args = parser.parse_args()

    betti_df = read_betti()
    adh_categories = sorted(betti_df["adh_comb"].unique())
    ctdim_categories = sorted(betti_df["celltype-dimension"].unique())

    for name in (args.plots or list(PLOTS)):
        print(f"\n--- {name} ---")
        PLOTS[name](betti_df, adh_categories, ctdim_categories)
