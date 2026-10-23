"""
Pipeline de Betti a partir de birth_death.csv.

  python betti_pipeline.py diagnose   # diagnóstico de radios: tablas, CSV e histogramas
  python betti_pipeline.py compute    # diagnóstico en consola + cálculo y guardado de bettifrombd.csv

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
BASE_DIR = Path("/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/5x5x5")
BIRTH_DEATH_CSV = BASE_DIR / "birth_death.csv"
BETTI_CSV = BASE_DIR / "bettifrombd.csv"
UNIT_MAX_CSV = BASE_DIR / "unit_max_death.csv"
UNIT_MIN_CSV = BASE_DIR / "unit_min_birth.csv"
GROUP_TABLE_CSV = BASE_DIR / "radii_diagnostic_by_group.csv"
RADII_CSV = BASE_DIR / "radii_grids.csv"
FIG_DIR = Path("/home/adminc/Documents/admin_cc3d/Figures/stats/5_samemean_topo_bd/5x5x5")

# ----------------------------------------------------------------------
# CONFIG: columnas y estructura esperada
# ----------------------------------------------------------------------
UNIT_COLS = ["adh_comb", "sim_name", "celltype"]
UNIT_DIM_COLS = UNIT_COLS + ["morphospace_type", "dimension"]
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
# CONFIG: cache, histogramas y estilo
# ----------------------------------------------------------------------
RECOMPUTE_BETTI = False  # True = ignora bettifrombd.csv existente y recalcula
PALETTE = {"hetero": "limegreen", "homo": "dodgerblue"}
MORPH_ORDER = ["homo", "hetero"]
DPI = 150
DIAG_PANEL_WIDTH = 5.0
DIAG_PANEL_HEIGHT = 3.8
N_BINS_GROUP = 25    # bins de cada histograma por grupo (~200 unidades)
N_BINS_POOLED = 60   # bins de los histogramas agregados por celltype-dimensión
SHOW_REFERENCE_LINES = True  # líneas de mediana / mínimo / máximo / cuantil en los histogramas
MEDIAN_LINE = ("mediana", "dimgray", "-")
MIN_LINE = ("mínimo", "k", "--")
MAX_LINE = ("máximo", "k", "--")
QUANTILE_LINE = (f"cuantil {RADIUS_QUANTILE:g}", "crimson", ":")

# Histogramas del diagnóstico: valor por simulación (unidad x dimensión) que se grafica
HIST_SPECS = {
    "maxdeath": dict(col="max_death", title="radio máximo de muerte",
                     xlabel="max death finito por simulación"),
    "minbirth": dict(col="min_birth", title="radio mínimo de nacimiento",
                     xlabel="birth mínimo por simulación"),
}


# ----------------------------------------------------------------------
# CARGA Y UTILIDADES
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
    return (finite.groupby(UNIT_DIM_COLS, sort=False)["death"].max()
            .rename("max_death").reset_index())


def unit_min_birth(df: pd.DataFrame) -> pd.DataFrame:
    """Birth mínimo por (unidad, dimensión)."""
    return (df.groupby(UNIT_DIM_COLS, sort=False)["birth"].min()
            .rename("min_birth").reset_index())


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
        n_near = int((vals >= (1 - NEAR_MAX_TOL) * gmax).sum())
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
            n_near_max=n_near, min_units_near=min_near, r_quantile=r_quantile,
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
# HISTOGRAMAS: radio máximo de muerte y radio mínimo de nacimiento por simulación
# ----------------------------------------------------------------------
def draw_hist(ax, data: pd.DataFrame, spec_name: str, n_bins: int, pooled: bool) -> None:
    """Histograma del valor por simulación, con homo y hetero en barras de colores
    lado a lado (mismos bins). Líneas de referencia opcionales."""
    col = HIST_SPECS[spec_name]["col"]
    vals = data[col]
    bins = np.histogram_bin_edges(vals, bins=n_bins)
    by_morph = [data.loc[data["morphospace_type"] == m, col] for m in MORPH_ORDER]
    ax.hist(by_morph, bins=bins, color=[PALETTE[m] for m in MORPH_ORDER],
            label=MORPH_ORDER, edgecolor="white")

    if SHOW_REFERENCE_LINES:
        lines = [(MEDIAN_LINE, vals.median())] if pooled else []
        if spec_name == "maxdeath":
            lines += [(MAX_LINE, vals.max()), (QUANTILE_LINE, vals.quantile(RADIUS_QUANTILE))]
        else:
            lines += [(MIN_LINE, vals.min())]
        for (label, color, style), x in lines:
            ax.axvline(x, color=color, ls=style, lw=1.2, label=f"{label} ({x:.2f})")

    ax.grid(True, axis="y", alpha=0.3)
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.legend(fontsize=7)


def plot_hist_by_group(unit_values: pd.DataFrame, spec_name: str) -> None:
    """Un histograma por grupo (adh_comb, celltype, dimension): 1 figura por adh_comb,
    filas = dimensión, columnas = celltype."""
    spec = HIST_SPECS[spec_name]
    dims = sorted(unit_values["dimension"].unique())
    celltypes = sorted(unit_values["celltype"].unique())

    for adh, adh_sub in unit_values.groupby("adh_comb"):
        fig, axes = plt.subplots(len(dims), len(celltypes), squeeze=False,
                                 figsize=(DIAG_PANEL_WIDTH * len(celltypes),
                                          DIAG_PANEL_HEIGHT * len(dims)))
        for i, dim in enumerate(dims):
            for j, ct in enumerate(celltypes):
                ax = axes[i, j]
                sub = adh_sub[(adh_sub["dimension"] == dim) & (adh_sub["celltype"] == ct)]
                if sub.empty:
                    ax.axis("off")
                    continue
                draw_hist(ax, sub, spec_name, N_BINS_GROUP, pooled=False)
                ax.set_title(f"H{dim} - celltype {ct} (n={len(sub)})", fontsize=9)
                if j == 0:
                    ax.set_ylabel("nº de simulaciones")
                if i == len(dims) - 1:
                    ax.set_xlabel(spec["xlabel"])
        fig.suptitle(f"Distribución del {spec['title']} ({adh})", y=1.02)
        fig.tight_layout()
        save_fig(fig, f"radii_{spec_name}_hist_group_{adh}.png")
        plt.close(fig)


def plot_hist_pooled(unit_values: pd.DataFrame, spec_name: str) -> None:
    """Un histograma por celltype-dimensión (X-dim0, A-dim0, ...) que junta las
    simulaciones de TODOS los adh_comb. Una figura con 6 paneles."""
    spec = HIST_SPECS[spec_name]
    dims = sorted(unit_values["dimension"].unique())
    celltypes = sorted(unit_values["celltype"].unique())

    fig, axes = plt.subplots(len(dims), len(celltypes), squeeze=False,
                             figsize=(DIAG_PANEL_WIDTH * len(celltypes),
                                      DIAG_PANEL_HEIGHT * len(dims)))
    for i, dim in enumerate(dims):
        for j, ct in enumerate(celltypes):
            ax = axes[i, j]
            sub = unit_values[(unit_values["dimension"] == dim)
                              & (unit_values["celltype"] == ct)]
            draw_hist(ax, sub, spec_name, N_BINS_POOLED, pooled=True)
            ax.set_title(f"{ct}-dim{dim} (n={len(sub)})", fontsize=9)
            if j == 0:
                ax.set_ylabel("nº de simulaciones")
            if i == len(dims) - 1:
                ax.set_xlabel(spec["xlabel"])
    fig.suptitle(f"Distribución del {spec['title']}, todos los adh_comb juntos", y=1.02)
    fig.tight_layout()
    save_fig(fig, f"radii_{spec_name}_hist_pooled.png")
    plt.close(fig)


def run_diagnostic(df: pd.DataFrame):
    radii_by_group, per_unit_max, table = get_radii_by_group(df, verbose=True)
    per_unit_min = unit_min_birth(df)

    per_unit_max.to_csv(UNIT_MAX_CSV, index=False)
    per_unit_min.to_csv(UNIT_MIN_CSV, index=False)
    table.to_csv(GROUP_TABLE_CSV, index=False)
    pd.DataFrame(
        [(a, c, d, i, r) for (a, c, d), radii in radii_by_group.items()
         for i, r in enumerate(radii)],
        columns=GROUP_COLS + ["radius_idx", "radius"],
    ).to_csv(RADII_CSV, index=False)
    print(f"\nGuardado: {UNIT_MAX_CSV.name}, {UNIT_MIN_CSV.name}, "
          f"{GROUP_TABLE_CSV.name}, {RADII_CSV.name}")

    unit_values = {"maxdeath": per_unit_max, "minbirth": per_unit_min}
    for spec_name, values in unit_values.items():
        plot_hist_by_group(values, spec_name)
        plot_hist_pooled(values, spec_name)
    return radii_by_group, table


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

    n_present = len(df[UNIT_DIM_COLS].drop_duplicates())
    print(f"\nCombinaciones unidad x dimensión: {len(full_ids)} "
          f"({len(full_ids) - n_present} sin ningún feature -> Betti = 0)")

    full_ids["_key"] = np.arange(len(full_ids))
    keys = df[UNIT_DIM_COLS].merge(full_ids, on=UNIT_DIM_COLS, how="left")["_key"].to_numpy()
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
