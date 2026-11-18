"""
Heatmap de los resultados de bootstrap_varratio_heritability_5x5x5.py.

  python plots_bootstrap_varratio_heritability_5x5x5.py

Filas = adh_comb (orden numérico), columnas = celltype-dimensión. Cada celda = nº de
replicados hetero (de 10) con H0 rechazada tras BH dentro de su adh_comb
(H1: Var(f)/Var(p) mayor en hetero que en homo).
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap

# ----------------------------------------------------------------------
# CONFIG
# ----------------------------------------------------------------------
OUT_DIR = Path("/home/adminc/Documents/admin_cc3d/Figures/stats/7_heritability_topo_bd/"
               "5x5x5/bootstrap_varratio")
RESULTS_CSV = OUT_DIR / "bootstrap_varratio_summaries.csv"
HEATMAP_FILE = OUT_DIR / "heatmap_n_replicates_signif_bh"   # se guarda .png y .pdf

CELLTYPE_ORDER = ["X", "A", "B"]
DIM_ORDER = [0, 1]
N_REPLICATES = 10
COL_LABELS = {0: "dim0\npers. media", 1: "dim1\npers. total"}

# rampa secuencial azul (0 = casi el fondo, 10 = máximo)
SEQ_RAMP = ["#f4f3f0", "#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#104281"]
GRID_COLOR = "white"
FIGSIZE = (6.5, 26)
DPI = 200
YTICK_FONTSIZE = 6


def adh_sort_key(adh):
    return tuple(int(v) for v in adh.split("_"))


def main():
    res = pd.read_csv(RESULTS_CSV)
    res["signif"] = res["reject_h0_bh"].fillna(False).astype(bool)
    counts = (res.groupby(["adh_comb", "celltype", "dimension"])["signif"].sum()
              .unstack(["celltype", "dimension"]))
    cols = [(c, d) for c in CELLTYPE_ORDER for d in DIM_ORDER]
    counts = counts.reindex(index=sorted(counts.index, key=adh_sort_key), columns=cols)
    total = counts.sum(axis=1)

    cmap = LinearSegmentedColormap.from_list("seq_blue", SEQ_RAMP, N=N_REPLICATES + 1)
    norm = BoundaryNorm(np.arange(-0.5, N_REPLICATES + 1.5), cmap.N)

    fig, (ax, axt) = plt.subplots(1, 2, figsize=FIGSIZE, sharey=True,
                                  gridspec_kw={"width_ratios": [6, 1.4], "wspace": 0.05})
    im = ax.imshow(counts.to_numpy(float), aspect="auto", cmap=cmap, norm=norm,
                   interpolation="nearest")
    # separadores finos entre celdas y gruesos entre celltypes
    ax.set_xticks(np.arange(-0.5, len(cols)), minor=True)
    ax.set_yticks(np.arange(-0.5, len(counts)), minor=True)
    ax.grid(which="minor", color=GRID_COLOR, linewidth=0.4)
    for x in (1.5, 3.5):
        ax.axvline(x, color=GRID_COLOR, linewidth=2.5)
    ax.tick_params(which="minor", length=0)

    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([f"celltype {c}\n{COL_LABELS[d]}" for c, d in cols], fontsize=7)
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(counts)))
    ax.set_yticklabels(counts.index, fontsize=YTICK_FONTSIZE)
    ax.set_ylabel("adh_comb")
    for s in ax.spines.values():
        s.set_visible(False)

    # total por adh_comb (de 60 tests)
    axt.barh(range(len(total)), total.to_numpy(), color=SEQ_RAMP[4], height=0.7)
    axt.set_xlim(0, len(cols) * N_REPLICATES)
    axt.xaxis.tick_top()
    axt.set_xlabel("total (de 60)", fontsize=7)
    axt.xaxis.set_label_position("top")
    axt.tick_params(axis="x", labelsize=6)
    axt.tick_params(axis="y", length=0)
    axt.grid(axis="x", color="#dddddd", linewidth=0.5)
    axt.set_axisbelow(True)
    for s in ("right", "bottom", "left"):
        axt.spines[s].set_visible(False)

    cb = fig.colorbar(im, ax=[ax, axt], orientation="horizontal", fraction=0.012, pad=0.01,
                      ticks=range(N_REPLICATES + 1))
    cb.set_label(f"nº de replicados hetero (de {N_REPLICATES}) con H0 rechazada (BH por adh_comb, α = 0.05)",
                 fontsize=7)
    cb.ax.tick_params(labelsize=6)
    cb.outline.set_visible(False)

    ax.set_title("Var(f)/Var(p) mayor en hetero que en homo:\n"
                 "replicados significativos por adh_comb", fontsize=11, fontweight="bold",
                 loc="left", pad=12)
    for ext in ("png", "pdf"):
        fig.savefig(HEATMAP_FILE.with_suffix(f".{ext}"), dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    print(f"Guardado: {HEATMAP_FILE}.png / .pdf")


if __name__ == "__main__":
    main()
