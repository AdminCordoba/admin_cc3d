"""
Pipeline de Betti a partir de birth_death.csv.

  python betti_pipeline.py diagnose   # sólo diagnóstico de radios (tablas + figuras)
  python betti_pipeline.py compute    # diagnóstico + cálculo y guardado de bettifrombd.csv

Pasos:
  1. Carga birth_death.csv
  2. Diagnóstico del rango de radios POR GRUPO = (adh_comb, celltype, dimension).
     Cada grupo contiene las sims homo y hetero de esa combinación (~200 unidades),
     que comparten el mismo grid para poder compararse radio a radio.
  3. Un grid de radios (linspace) por grupo (125 adh_comb x 3 celltype x 2 dim = 750)
  4. Curva de Betti por (adh_comb, sim_name, celltype, dimension), evaluada en el
     grid de SU grupo
  5. Guarda / recarga bettifrombd.csv

Unidad de análisis = (adh_comb, sim_name, celltype)
"""
import argparse
import math

import matplotlib
matplotlib.use("Agg")  # headless rendering
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator
from pathlib import Path

# ----------------------------------------------------------------------
# CONFIG: rutas
# ----------------------------------------------------------------------
BASE_DIR = Path("/home/adminc/Documents/admin_cc3d/Output/tda_same_mean")
BIRTH_DEATH_CSV = BASE_DIR / "5x5x5" / "birth_death.csv"
BETTI_CSV = BASE_DIR / "5x5x5" / "bettifrombd.csv"
UNIT_MAX_CSV = BASE_DIR / "5x5x5" / "unit_max_death.csv"
GROUP_TABLE_CSV = BASE_DIR / "5x5x5" / "radii_diagnostic_by_group.csv"
RADII_CSV = BASE_DIR / "5x5x5" / "radii_grids.csv"
FIG_DIR = Path("/home/adminc/Documents/admin_cc3d/Figures/stats/5_samemean_topo_bd/")

# ----------------------------------------------------------------------
# CONFIG: columnas y estructura esperada
# ----------------------------------------------------------------------
UNIT_COLS = ["adh_comb", "sim_name", "celltype"]
ID_COLS = UNIT_COLS + ["morphospace_type", "dimension"]
GROUP_COLS = ["adh_comb", "celltype", "dimension"]  # un grid de radios por grupo
EXPECTED_SIMS_PER_GROUP = 100  # sims por (adh_comb, morphospace_type, celltype, dimension)

# ----------------------------------------------------------------------
# CONFIG: grid de radios (se aplica a cada grupo por separado)
# ----------------------------------------------------------------------
N_RADII_GRID = 80
# 'global'   -> r_max = máximo death finito del grupo
# 'quantile' -> r_max = cuantil RADIUS_QUANTILE de los máximos por unidad del grupo
# 'auto'     -> 'global' si suficientes unidades del grupo llegan cerca del máximo;
#               si no, 'quantile'
RADIUS_MODE = "auto"
RADIUS_QUANTILE = 0.99
NEAR_MAX_TOL = 0.05              # "cerca del máximo" = >= (1 - tol) * máx. del grupo
MIN_UNITS_NEAR_MAX_FRAC = 0.01   # 'auto': fracción mínima de unidades cerca del máximo...
MIN_UNITS_NEAR_MAX_ABS = 5       # ...y piso absoluto (con ~200 unidades, 1% = 2 es muy poco)
N_WORST_GROUPS_REPORTED = 10

# ----------------------------------------------------------------------
# CONFIG: cache y estilo
# ----------------------------------------------------------------------
RECOMPUTE_BETTI = False  # True = ignora bettifrombd.csv existente y recalcula
PALETTE = {"hetero": "limegreen", "homo": "dodgerblue"}
DIM_COLORS = {0: "tab:blue", 1: "tab:red"}
DPI = 150
DIAG_PANEL_WIDTH = 5.0
DIAG_PANEL_HEIGHT = 3.8
CURVE_ALPHA = 0.25
N_HIST_BINS = 15  # (figura desactivada) bins del histograma de n_near_max
N_BINS_GROUP = 25    # bins de cada histograma por grupo (~200 unidades)
N_BINS_POOLED = 60   # bins de los histogramas agregados por celltype-dimensión
SHOW_REFERENCE_LINES = True  # líneas de máximo / cuantil / r_max usado en los histogramas por grupo


# ----------------------------------------------------------------------
# CARGA
# ----------------------------------------------------------------------
def load_birth_death() -> pd.DataFrame:
    df = pd.read_csv(
        BIRTH_DEATH_CSV,
        dtype={"adh_comb": str, "sim_name": str, "celltype": str, "morphospace_type": str},
    )
    print(f"birth_death: {df.shape}")
    print(f"  NaN en alguna columna: {df.isna().any().any()}")
    print(f"  dimensiones: {sorted(df['dimension'].unique())}")
    print(f"  celltypes: {sorted(df['celltype'].unique())}")
    print(f"  morphospace_type: {sorted(df['morphospace_type'].unique())}")
    print(f"  adh_comb únicos: {df['adh_comb'].nunique()}")
    print(f"  deaths infinitos: {(~np.isfinite(df['death'])).sum()}")
    return df


def save_fig(fig, filename: str) -> Path:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    path = FIG_DIR / filename
    fig.savefig(path, dpi=DPI, bbox_inches="tight")
    print(f"Saved: {path.name}")
    return path


# ----------------------------------------------------------------------
# DIAGNÓSTICO DEL RANGO DE RADIOS (por grupo adh_comb x celltype x dimension)
# ----------------------------------------------------------------------
def unit_max_death(df: pd.DataFrame) -> pd.DataFrame:
    """Máximo death FINITO por (unidad, dimensión). Las unidades sin ningún
    feature finito en esa dimensión no aparecen."""
    finite = df[np.isfinite(df["death"])]
    keys = UNIT_COLS + ["morphospace_type", "dimension"]
    return (finite.groupby(keys, sort=False)["death"].max()
            .rename("max_death").reset_index())


def diagnose_groups(df: pd.DataFrame):
    """Devuelve (per_unit, group_table). group_table tiene una fila por grupo
    (adh_comb, celltype, dimension) con su rango de radios y estadísticos."""
    per_unit = unit_max_death(df)
    r_min_by_group = df.groupby(GROUP_COLS)["birth"].min().rename("r_min")

    rows = []
    for key, sub in per_unit.groupby(GROUP_COLS, sort=True):
        vals = np.sort(sub["max_death"].to_numpy())[::-1]
        n = len(vals)
        gmax = float(vals[0])
        second = float(vals[1]) if n > 1 else float("nan")
        near = vals >= (1 - NEAR_MAX_TOL) * gmax
        n_near = int(near.sum())
        min_near = max(MIN_UNITS_NEAR_MAX_ABS, math.ceil(MIN_UNITS_NEAR_MAX_FRAC * n))
        r_quantile = float(np.quantile(vals, RADIUS_QUANTILE))

        if RADIUS_MODE in ("global", "quantile"):
            mode_used = RADIUS_MODE
        elif RADIUS_MODE == "auto":
            mode_used = "global" if n_near >= min_near else "quantile"
        else:
            raise ValueError(f"RADIUS_MODE inválido: {RADIUS_MODE!r}")
        r_max = gmax if mode_used == "global" else r_quantile

        rows.append(dict(
            adh_comb=key[0], celltype=key[1], dimension=int(key[2]),
            n_units=n, global_max=gmax, second_max=second,
            ratio_second_first=second / gmax if n > 1 else float("nan"),
            n_tie_at_max=int(np.isclose(vals, gmax).sum()),
            n_near_max=n_near, min_units_near=min_near,
            median=float(np.median(vals)), r_quantile=r_quantile,
            mode_used=mode_used, r_max=r_max, n_cut=int((vals > r_max).sum()),
        ))

    table = pd.DataFrame(rows).merge(r_min_by_group.reset_index(), on=GROUP_COLS, how="left")

    # grupos que existen (adh_comb x celltype x dimensión) pero sin ningún death finito
    expected = (df[["adh_comb", "celltype"]].drop_duplicates()
                .merge(pd.DataFrame({"dimension": sorted(df["dimension"].unique())}), how="cross"))
    missing = expected.merge(table[GROUP_COLS], on=GROUP_COLS, how="left", indicator=True)
    missing = missing[missing["_merge"] == "left_only"].drop(columns="_merge")
    if not missing.empty:
        fb = table.groupby("dimension")[["r_min", "r_max"]].median()
        missing = missing.assign(
            n_units=0, mode_used="fallback",
            r_min=missing["dimension"].map(fb["r_min"]),
            r_max=missing["dimension"].map(fb["r_max"]),
        )
        print(f"\nWARNING: {len(missing)} grupo(s) sin features con death finito; "
              f"usan la mediana de r_min/r_max de su dimensión (Betti = 0 en todo el grid):")
        print(missing[GROUP_COLS].head(20).to_string(index=False))
        table = pd.concat([table, missing], ignore_index=True)

    bad = table[table["r_max"] <= table["r_min"]]
    if not bad.empty:
        print(f"\nWARNING: {len(bad)} grupo(s) con r_max <= r_min (grid degenerado):")
        print(bad[GROUP_COLS + ["r_min", "r_max"]].head(20).to_string(index=False))

    return per_unit, table.sort_values(GROUP_COLS).reset_index(drop=True)


def print_group_summary(table: pd.DataFrame) -> None:
    t = table[table["mode_used"] != "fallback"]
    print(f"\n{'=' * 70}\n=== Diagnóstico por grupo (adh_comb x celltype x dimensión) ===\n{'=' * 70}")
    print(f"grupos: {len(table)} | unidades por grupo (mediana): {t['n_units'].median():.0f}")
    print(f"RADIUS_MODE={RADIUS_MODE!r}, cuantil={RADIUS_QUANTILE:g}, "
          f"tol cerca-del-máximo={NEAR_MAX_TOL:.0%}, "
          f"mínimo cerca del máximo = max({MIN_UNITS_NEAR_MAX_ABS}, "
          f"{MIN_UNITS_NEAR_MAX_FRAC:.0%} del grupo)")

    print("\nModo usado por dimensión x celltype (nº de grupos):")
    print(table.groupby(["dimension", "celltype"])["mode_used"]
          .value_counts().unstack(fill_value=0).to_string())

    print("\nDistribución de r_max entre grupos, por dimensión:")
    print(table.groupby("dimension")["r_max"].describe()
          [["min", "25%", "50%", "75%", "max"]].round(4).to_string())

    print("\nUnidades cerca del máximo por grupo (n_near_max), por dimensión:")
    print(t.groupby("dimension")["n_near_max"].describe()
          [["min", "25%", "50%", "75%", "max"]].to_string())

    cols = GROUP_COLS + ["n_units", "global_max", "second_max", "ratio_second_first",
                         "n_near_max", "mode_used", "r_max"]
    print(f"\n{N_WORST_GROUPS_REPORTED} grupos con menor n_near_max (máximo más aislado):")
    print(t.sort_values(["n_near_max", "ratio_second_first"])[cols]
          .head(N_WORST_GROUPS_REPORTED).round(4).to_string(index=False))
    print(f"\n{N_WORST_GROUPS_REPORTED} grupos con menor razón segundo/primero:")
    print(t.sort_values("ratio_second_first")[cols]
          .head(N_WORST_GROUPS_REPORTED).round(4).to_string(index=False))

    trunc = t[t["n_cut"] > 0]
    print(f"\nGrupos que truncan unidades (modo quantile): {len(trunc)}; "
          f"unidades con death > r_max en total: {int(t['n_cut'].sum())} "
          f"de {int(t['n_units'].sum())}")


def get_radii_by_group(df: pd.DataFrame, verbose: bool = True):
    per_unit, table = diagnose_groups(df)
    if verbose:
        print_group_summary(table)
    radii_by_group = {
        (r.adh_comb, r.celltype, int(r.dimension)): np.linspace(r.r_min, r.r_max, num=N_RADII_GRID)
        for r in table.itertuples()
    }
    return radii_by_group, per_unit, table


# ----------------------------------------------------------------------
# FIGURAS DEL DIAGNÓSTICO ANTERIORES (DESACTIVADAS; se reemplazaron por los
# histogramas de max_death de más abajo). Descomenta la función y su llamada
# en run_diagnostic() para reactivarlas.
# ----------------------------------------------------------------------
# def plot_survival_overlay(per_unit: pd.DataFrame, table: pd.DataFrame) -> None:
#     """Un panel por dimensión x celltype; una curva por adh_comb (grupo).
#     Curva = fracción de unidades del grupo con max_death >= x (actividad aún
#     no terminada a ese radio). Punto naranja = r_max elegido para ese grupo."""
#     dims = sorted(table["dimension"].unique())
#     celltypes = sorted(table["celltype"].unique())
#     fig, axes = plt.subplots(len(dims), len(celltypes), squeeze=False,
#                              figsize=(DIAG_PANEL_WIDTH * len(celltypes),
#                                       DIAG_PANEL_HEIGHT * len(dims)))
#     r_max_lookup = table.set_index(GROUP_COLS)["r_max"]
#
#     for (adh, ct, dim), sub in per_unit.groupby(GROUP_COLS):
#         ax = axes[dims.index(dim), celltypes.index(ct)]
#         x = np.sort(sub["max_death"].to_numpy())
#         y = 1 - np.arange(len(x)) / len(x)
#         ax.step(x, y, where="post", color=DIM_COLORS.get(dim, "gray"),
#                 alpha=CURVE_ALPHA, lw=0.8)
#         r_max = r_max_lookup[(adh, ct, dim)]
#         ax.plot(r_max, (x >= r_max).mean(), "o", color="orange", ms=3, alpha=0.7)
#
#     for i, dim in enumerate(dims):
#         for j, ct in enumerate(celltypes):
#             ax = axes[i, j]
#             ax.set_title(f"H{dim} - celltype {ct}", fontsize=9)
#             ax.grid(True, alpha=0.3)
#             if j == 0:
#                 ax.set_ylabel("fracción con max_death ≥ x")
#             if i == len(dims) - 1:
#                 ax.set_xlabel("max death finito por unidad")
#     fig.suptitle("Una curva por adh_comb; punto naranja = r_max del grupo", y=1.02)
#     fig.tight_layout()
#     save_fig(fig, "radii_diagnostic_survival.png")
#     plt.close(fig)


# def plot_group_summary(table: pd.DataFrame) -> None:
#     """Un panel por dimensión x celltype: máximo, cuantil, mediana y r_max usado
#     de cada adh_comb, ordenados por el máximo del grupo."""
#     t = table[table["mode_used"] != "fallback"]
#     dims = sorted(t["dimension"].unique())
#     celltypes = sorted(t["celltype"].unique())
#     fig, axes = plt.subplots(len(dims), len(celltypes), squeeze=False,
#                              figsize=(DIAG_PANEL_WIDTH * len(celltypes),
#                                       DIAG_PANEL_HEIGHT * len(dims)))
#     for i, dim in enumerate(dims):
#         for j, ct in enumerate(celltypes):
#             ax = axes[i, j]
#             s = t[(t["dimension"] == dim) & (t["celltype"] == ct)] \
#                 .sort_values("global_max").reset_index(drop=True)
#             ax.plot(s.index, s["global_max"], "-", color="k", lw=1, label="máximo")
#             ax.plot(s.index, s["r_quantile"], "-", color="green", lw=1,
#                     label=f"cuantil {RADIUS_QUANTILE:g}")
#             ax.plot(s.index, s["median"], "-", color="tab:blue", lw=1, label="mediana")
#             ax.plot(s.index, s["r_max"], ".", color="orange", ms=4, label="r_max usado")
#             ax.set_title(f"H{dim} - celltype {ct} ({len(s)} adh_comb)", fontsize=9)
#             ax.grid(True, alpha=0.3)
#             if j == 0:
#                 ax.set_ylabel("max_death")
#             if i == len(dims) - 1:
#                 ax.set_xlabel("adh_comb (rango por máximo)")
#     axes[0, -1].legend(fontsize=7)
#     fig.tight_layout()
#     save_fig(fig, "radii_diagnostic_by_group.png")
#     plt.close(fig)


# def plot_n_near_hist(table: pd.DataFrame) -> None:
#     """Histograma (eje x log) de n_near_max entre grupos, por dimensión x celltype.
#     n_near_max = unidades del grupo con max_death >= (1 - NEAR_MAX_TOL) * máximo del grupo.
#     La línea naranja es el umbral de 'auto': a su derecha el grupo usa el máximo."""
#     t = table[table["mode_used"] != "fallback"]
#     dims = sorted(t["dimension"].unique())
#     celltypes = sorted(t["celltype"].unique())
#     n_max = int(t["n_near_max"].max())
#     edges = np.unique(np.round(np.geomspace(1, n_max + 1, N_HIST_BINS)))
#     bins = np.unique(np.concatenate([[0.5], edges + 0.5]))  # bins alineados a enteros
#
#     fig, axes = plt.subplots(len(dims), len(celltypes), squeeze=False, sharex=True,
#                              figsize=(DIAG_PANEL_WIDTH * len(celltypes),
#                                       DIAG_PANEL_HEIGHT * len(dims)))
#     for i, dim in enumerate(dims):
#         for j, ct in enumerate(celltypes):
#             ax = axes[i, j]
#             s = t[(t["dimension"] == dim) & (t["celltype"] == ct)]
#             ax.hist(s["n_near_max"], bins=bins, color=DIM_COLORS.get(dim, "gray"),
#                     alpha=0.85, edgecolor="white")
#             thr = float(s["min_units_near"].median())
#             ax.axvline(thr, color="orange", ls="--", lw=1.3, label=f"umbral 'auto' ({thr:.0f})")
#             ax.axvline(s["n_near_max"].median(), color="k", ls=":", lw=1.2,
#                        label=f"mediana ({s['n_near_max'].median():.0f})")
#             ax.set_xscale("log")
#             frac = (s["n_near_max"] >= s["min_units_near"]).mean()
#             ax.set_title(f"H{dim} - celltype {ct}: {frac:.0%} de grupos ≥ umbral", fontsize=9)
#             ax.grid(True, alpha=0.3)
#             if j == 0:
#                 ax.set_ylabel("nº de grupos")
#             if i == len(dims) - 1:
#                 ax.set_xlabel("n_near_max (log)")
#     axes[0, -1].legend(fontsize=7)
#     fig.suptitle(f"Unidades por grupo con max_death ≥ {(1 - NEAR_MAX_TOL):.0%} del máximo del grupo",
#                  y=1.02)
#     fig.tight_layout()
#     save_fig(fig, "radii_diagnostic_n_near_hist.png")
#     plt.close(fig)


# ----------------------------------------------------------------------
# HISTOGRAMAS DEL RADIO MÁXIMO DE MUERTE (max_death por unidad)
# ----------------------------------------------------------------------
def plot_max_death_hist_by_group(per_unit: pd.DataFrame, table: pd.DataFrame) -> None:
    """Un histograma por grupo (adh_comb, celltype, dimension), de los ~200 valores
    de max_death (máximo death finito de cada simulación). Se agrupan por adh_comb:
    1 figura por adh_comb, filas = dimensión, columnas = celltype."""
    dims = sorted(per_unit["dimension"].unique())
    celltypes = sorted(per_unit["celltype"].unique())
    info = table.set_index(GROUP_COLS)

    for adh, adh_sub in per_unit.groupby("adh_comb"):
        fig, axes = plt.subplots(len(dims), len(celltypes), squeeze=False,
                                 figsize=(DIAG_PANEL_WIDTH * len(celltypes),
                                          DIAG_PANEL_HEIGHT * len(dims)))
        for i, dim in enumerate(dims):
            for j, ct in enumerate(celltypes):
                ax = axes[i, j]
                vals = adh_sub[(adh_sub["dimension"] == dim)
                               & (adh_sub["celltype"] == ct)]["max_death"]
                if vals.empty:
                    ax.axis("off")
                    continue
                ax.hist(vals, bins=N_BINS_GROUP, color=DIM_COLORS.get(dim, "gray"),
                        alpha=0.85, edgecolor="white")
                if SHOW_REFERENCE_LINES:
                    row = info.loc[(adh, ct, dim)]
                    ax.axvline(row["global_max"], color="k", ls="--", lw=1,
                               label=f"máximo ({row['global_max']:.1f})")
                    ax.axvline(row["r_quantile"], color="green", ls=":", lw=1.5,
                               label=f"cuantil {RADIUS_QUANTILE:g} ({row['r_quantile']:.1f})")
                ax.set_title(f"H{dim} - celltype {ct} (n={len(vals)})", fontsize=9)
                ax.grid(True, axis="y", alpha=0.3)
                ax.yaxis.set_major_locator(MaxNLocator(integer=True))
                if SHOW_REFERENCE_LINES:
                    ax.legend(fontsize=7)
                if j == 0:
                    ax.set_ylabel("nº de simulaciones")
                if i == len(dims) - 1:
                    ax.set_xlabel("max death finito por simulación")
        fig.suptitle(f"Distribución del radio máximo de muerte ({adh})", y=1.02)
        fig.tight_layout()
        save_fig(fig, f"radii_maxdeath_hist_group_{adh}.png")
        plt.close(fig)


def plot_max_death_hist_pooled(per_unit: pd.DataFrame) -> None:
    """Un histograma por celltype-dimension (X-dim0, X-dim1, A-dim0, ...) que junta
    las simulaciones de TODOS los adh_comb. Una figura con 6 paneles."""
    dims = sorted(per_unit["dimension"].unique())
    celltypes = sorted(per_unit["celltype"].unique())
    fig, axes = plt.subplots(len(dims), len(celltypes), squeeze=False,
                             figsize=(DIAG_PANEL_WIDTH * len(celltypes),
                                      DIAG_PANEL_HEIGHT * len(dims)))
    for i, dim in enumerate(dims):
        for j, ct in enumerate(celltypes):
            ax = axes[i, j]
            vals = per_unit[(per_unit["dimension"] == dim)
                            & (per_unit["celltype"] == ct)]["max_death"]
            ax.hist(vals, bins=N_BINS_POOLED, color=DIM_COLORS.get(dim, "gray"),
                    alpha=0.85, edgecolor="white")
            ax.axvline(vals.median(), color="tab:blue", ls="-", lw=1,
                       label=f"mediana ({vals.median():.1f})")
            q = vals.quantile(RADIUS_QUANTILE)
            ax.axvline(q, color="green", ls=":", lw=1.5,
                       label=f"cuantil {RADIUS_QUANTILE:g} ({q:.1f})")
            ax.axvline(vals.max(), color="k", ls="--", lw=1, label=f"máximo ({vals.max():.1f})")
            ax.set_title(f"{ct}-dim{dim} (n={len(vals)})", fontsize=9)
            ax.grid(True, axis="y", alpha=0.3)
            ax.yaxis.set_major_locator(MaxNLocator(integer=True))
            ax.legend(fontsize=7)
            if j == 0:
                ax.set_ylabel("nº de simulaciones")
            if i == len(dims) - 1:
                ax.set_xlabel("max death finito por simulación")
    fig.suptitle("Distribución del radio máximo de muerte, todos los adh_comb juntos", y=1.02)
    fig.tight_layout()
    save_fig(fig, "radii_maxdeath_hist_pooled.png")
    plt.close(fig)


def run_diagnostic(df: pd.DataFrame):
    radii_by_group, per_unit, table = get_radii_by_group(df, verbose=True)

    per_unit.to_csv(UNIT_MAX_CSV, index=False)
    table.to_csv(GROUP_TABLE_CSV, index=False)
    pd.DataFrame(
        [(a, c, d, i, r) for (a, c, d), radii in radii_by_group.items()
         for i, r in enumerate(radii)],
        columns=GROUP_COLS + ["radius_idx", "radius"],
    ).to_csv(RADII_CSV, index=False)
    print(f"\nGuardado: {UNIT_MAX_CSV.name}, {GROUP_TABLE_CSV.name}, {RADII_CSV.name}")

    # plot_survival_overlay(per_unit, table)   # desactivada
    # plot_group_summary(table)                # desactivada
    # plot_n_near_hist(table)                  # desactivada
    plot_max_death_hist_by_group(per_unit, table)
    plot_max_death_hist_pooled(per_unit)
    return radii_by_group, per_unit, table


# ----------------------------------------------------------------------
# BETTI
# ----------------------------------------------------------------------
def compute_betti(df: pd.DataFrame, radii_by_group: dict) -> pd.DataFrame:
    """
    Betti(r) = # features con birth <= r < death, por (unidad, dimensión), con el
    grid de radios del grupo (adh_comb, celltype, dimension) de cada unidad.
    Las combinaciones unidad x dimensión sin features (p.ej. sims sin H1) se
    rellenan con Betti = 0 en todos los radios.
    """
    df = df.reset_index(drop=True)
    units = df[UNIT_COLS + ["morphospace_type"]].drop_duplicates()
    dims = pd.DataFrame({"dimension": sorted(df["dimension"].unique())})
    full_ids = units.merge(dims, how="cross").reset_index(drop=True)

    n_present = len(df[ID_COLS].drop_duplicates())
    print(f"\nCombinaciones unidad x dimensión: {len(full_ids)} "
          f"({len(full_ids) - n_present} sin ningún feature -> Betti = 0)")

    full_ids["_key"] = np.arange(len(full_ids))
    keys = df[ID_COLS].merge(full_ids, on=ID_COLS, how="left")["_key"].to_numpy()
    births = df["birth"].to_numpy()
    deaths = df["death"].to_numpy()  # inf se compara bien: inf > r

    ids_by_group = full_ids.groupby(GROUP_COLS).indices
    rows_by_group = df.groupby(GROUP_COLS).indices
    empty = np.array([], dtype=int)

    blocks = []
    for n_done, (gkey, ids_pos) in enumerate(ids_by_group.items(), start=1):
        gkey = (gkey[0], gkey[1], int(gkey[2]))
        radii = radii_by_group[gkey]
        ids_pos = np.sort(ids_pos)  # _key == posición en full_ids
        n_g = len(ids_pos)

        rows = rows_by_group.get(gkey, empty)
        local = np.searchsorted(ids_pos, keys[rows])  # llave global -> posición local
        b, d = births[rows], deaths[rows]

        betti = np.empty((len(radii), n_g), dtype=np.int32)
        for i, r in enumerate(radii):
            alive = (b <= r) & (d > r)
            betti[i] = np.bincount(local[alive], minlength=n_g)

        block = (full_ids.drop(columns="_key").iloc[ids_pos]
                 .iloc[np.tile(np.arange(n_g), len(radii))].reset_index(drop=True))
        block["Betti"] = betti.ravel()
        block["radius"] = np.repeat(radii, n_g)
        blocks.append(block)

        if n_done % 100 == 0:
            print(f"  grupos procesados: {n_done}/{len(ids_by_group)}")

    return pd.concat(blocks, ignore_index=True)


def check_group_sizes(betti_df: pd.DataFrame) -> None:
    first_radius = betti_df.groupby(GROUP_COLS)["radius"].transform("min")
    one_radius = betti_df[betti_df["radius"] == first_radius]
    sizes = one_radius.groupby(["adh_comb", "morphospace_type", "celltype", "dimension"]).size()
    ok = sizes.eq(EXPECTED_SIMS_PER_GROUP)
    print(f"Grupos con exactamente {EXPECTED_SIMS_PER_GROUP} sims: {ok.all()}")
    if not ok.all():
        print(sizes[~ok].head(20).to_string())


def load_betti(force_recompute: bool = False) -> pd.DataFrame:
    if BETTI_CSV.exists() and not (RECOMPUTE_BETTI or force_recompute):
        print(f"Cargando Betti existente: {BETTI_CSV}\n"
              f"  (si es de una corrida anterior con otro esquema de grids, o con otra "
              f"config, usa RECOMPUTE_BETTI = True)")
        betti_df = pd.read_csv(BETTI_CSV, dtype={"adh_comb": str, "sim_name": str,
                                                  "celltype": str, "morphospace_type": str})
    else:
        bd = load_birth_death()
        radii_by_group, _, _ = get_radii_by_group(bd, verbose=True)
        betti_df = compute_betti(bd, radii_by_group)
        BETTI_CSV.parent.mkdir(parents=True, exist_ok=True)
        betti_df.to_csv(BETTI_CSV, index=False)
        print(f"Guardado: {BETTI_CSV}")

    print(betti_df.shape)
    check_group_sizes(betti_df)
    betti_df["celltype-dimension"] = (betti_df["celltype"].astype(str) + "-"
                                      + betti_df["dimension"].astype(str))
    return betti_df


def get_categories(betti_df: pd.DataFrame):
    adh_categories = sorted(betti_df["adh_comb"].unique())
    ctdim_categories = sorted(betti_df["celltype-dimension"].unique())
    return adh_categories, ctdim_categories


# ----------------------------------------------------------------------
# MAIN
# ----------------------------------------------------------------------
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("action", nargs="?", default="diagnose",
                        choices=["diagnose", "compute"])
    args = parser.parse_args()

    if args.action == "diagnose":
        run_diagnostic(load_birth_death())
    else:
        load_betti(force_recompute=True)
