"""
Pipeline de Betti a partir de birth_death.csv.

  python betti_pipeline.py diagnose   # resumen en consola + histogramas de max death / min birth
  python betti_pipeline.py compute    # resumen en consola + cálculo y guardado de bettifrombd.csv
                                      # (siempre recalcula; no busca archivos de corridas anteriores)

Pasos:
  1. Carga birth_death.csv
  2. Para cada grupo = (adh_comb, celltype, dimension), que contiene las sims homo y hetero
     de esa combinación (~200 unidades), se calcula r_q99: el radio en el que el 99% de las
     sims del grupo ya terminó su actividad (cuantil RADIUS_QUANTILE del max death finito
     por simulación)
  3. Un grid de radios por grupo: 0, RADIUS_STEP, 2*RADIUS_STEP, ... hasta cubrir su r_q99
     (el último radio es el primer múltiplo de RADIUS_STEP >= r_q99). Todos los grupos
     comparten el mismo paso y origen; homo y hetero comparten el grid dentro del grupo
     para poder compararse radio a radio
  4. Curva de Betti por (adh_comb, sim_name, celltype, dimension), evaluada en el grid de
     SU grupo; la columna r_q<cuantil> (r_q99 con RADIUS_QUANTILE = 0.99) indica el radio
     cuantil de cada grupo; vale NA en los grupos sin ningún feature con death finito
  5. Guarda bettifrombd.csv (único CSV que genera el pipeline); plot_betti.py lo lee

Unidad de análisis = (adh_comb, sim_name, celltype)
"""
import argparse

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
BETTI_CSV = BASE_DIR / "bettifrombd_05radii.csv"
FIG_DIR = Path("/home/adminc/Documents/admin_cc3d/Figures/stats/5_samemean_topo_bd/5x5x5/radii0_5")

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
RADIUS_STEP = 0.5       # paso del grid: 0, 0.5, 1, 1.5, ... hasta cubrir r_max del grupo
RADIUS_QUANTILE = 0.99  # r_max del grupo = este cuantil del max death por simulación
# nombre de la columna con el radio cuantil de cada grupo en bettifrombd.csv: depende de
# RADIUS_QUANTILE (0.99 -> r_q99, 0.95 -> r_q95, 0.995 -> r_q99_5)
R_Q_COL = f"r_q{RADIUS_QUANTILE * 100:g}".replace(".", "_")
NA_REP = "NA"  # cómo se escribe un valor ausente en bettifrombd.csv
N_WORST_GROUPS_REPORTED = 10

# ----------------------------------------------------------------------
# CONFIG: histogramas y estilo
# ----------------------------------------------------------------------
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
# RADIO CUANTIL POR GRUPO (adh_comb x celltype x dimension)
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


def compute_group_radii(df: pd.DataFrame):
    """Devuelve (per_unit, group_table). group_table tiene una fila por grupo
    (adh_comb, celltype, dimension) con:
      R_Q_COL     cuantil RADIUS_QUANTILE del max death por simulación del grupo;
                  NaN si el grupo no tiene ningún feature con death finito
      r_grid_max  radio hasta el que se cubre el grid (= R_Q_COL; en grupos sin
                  features, un valor de relleno)
    """
    per_unit = unit_max_death(df)

    by_group = per_unit.groupby(GROUP_COLS)["max_death"]
    table = by_group.size().rename("n_units").reset_index()
    table = table.merge(by_group.quantile(RADIUS_QUANTILE).rename(R_Q_COL).reset_index(),
                        on=GROUP_COLS)
    above = (per_unit.merge(table[GROUP_COLS + [R_Q_COL]], on=GROUP_COLS)
             .assign(above=lambda t: t["max_death"] > t[R_Q_COL])
             .groupby(GROUP_COLS)["above"].sum().rename("n_above").reset_index())
    table = table.merge(above, on=GROUP_COLS)
    table["r_grid_max"] = table[R_Q_COL]

    # grupos que existen (adh_comb x celltype x dimensión) pero sin ningún death finito:
    # no tienen cuantil (R_Q_COL = NA); su grid de relleno (hasta la mediana de R_Q_COL
    # de su dimensión) sólo sirve para escribir sus filas con Betti = 0
    expected = (df[["adh_comb", "celltype"]].drop_duplicates()
                .merge(pd.DataFrame({"dimension": sorted(df["dimension"].unique())}), how="cross"))
    missing = expected.merge(table[GROUP_COLS], on=GROUP_COLS, how="left", indicator=True)
    missing = missing[missing["_merge"] == "left_only"].drop(columns="_merge")
    if not missing.empty:
        fb = table.groupby("dimension")[R_Q_COL].median()
        missing = missing.assign(
            n_units=0, n_above=0,
            r_grid_max=missing["dimension"].map(fb),
        )
        print(f"\nWARNING: {len(missing)} grupo(s) sin features con death finito: {R_Q_COL} = NA, "
              f"Betti = 0 en un grid de relleno (hasta la mediana de {R_Q_COL} de su dimensión):")
        print(missing[GROUP_COLS].head(20).to_string(index=False))
        table = pd.concat([table, missing], ignore_index=True)

    return per_unit, table.sort_values(GROUP_COLS).reset_index(drop=True)


def print_group_summary(table: pd.DataFrame) -> None:
    n_na = int(table[R_Q_COL].isna().sum())
    print(f"\n{'=' * 70}\n=== Radio cuantil {RADIUS_QUANTILE:g} ({R_Q_COL}) por grupo "
          f"(adh_comb x celltype x dimensión) ===\n{'=' * 70}")
    print(f"grupos: {len(table)} (sin features, {R_Q_COL} = NA: {n_na}) | "
          f"simulaciones por grupo (mediana): {table.loc[table['n_units'] > 0, 'n_units'].median():.0f}")

    print(f"\nDistribución de {R_Q_COL} entre grupos, por dimensión x celltype:")
    print(table.groupby(["dimension", "celltype"])[R_Q_COL].describe()
          [["min", "25%", "50%", "75%", "max"]].round(4).to_string())

    print(f"\n{N_WORST_GROUPS_REPORTED} grupos con mayor {R_Q_COL}:")
    print(table.nlargest(N_WORST_GROUPS_REPORTED, R_Q_COL)
          [GROUP_COLS + ["n_units", R_Q_COL]].round(4).to_string(index=False))

    print(f"\nSimulaciones con max death > {R_Q_COL} (quedan truncadas en el grid): "
          f"{int(table['n_above'].sum())} de {int(table['n_units'].sum())}")


def make_radii_grid(r_max: float) -> np.ndarray:
    """0, RADIUS_STEP, 2*RADIUS_STEP, ... hasta el primer múltiplo de RADIUS_STEP >= r_max
    (así el grid siempre cubre r_max). Se multiplica un entero por el paso, en vez de
    acumular sumas, para evitar error de punto flotante."""
    return np.arange(int(np.ceil(r_max / RADIUS_STEP)) + 1) * RADIUS_STEP


def get_radii_by_group(df: pd.DataFrame, verbose: bool = True):
    """Devuelve ({grupo: grid de radios}, {grupo: radio cuantil o NaN}, per_unit, group_table)."""
    per_unit, table = compute_group_radii(df)
    if verbose:
        print_group_summary(table)
    radii_by_group = {
        (r.adh_comb, r.celltype, int(r.dimension)): make_radii_grid(r.r_grid_max)
        for r in table.itertuples()
    }
    r_q_by_group = {
        (row["adh_comb"], row["celltype"], int(row["dimension"])): row[R_Q_COL]
        for _, row in table.iterrows()
    }
    return radii_by_group, r_q_by_group, per_unit, table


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


def run_diagnostic(df: pd.DataFrame) -> None:
    _, _, per_unit_max, _ = get_radii_by_group(df, verbose=True)
    unit_values = {"maxdeath": per_unit_max, "minbirth": unit_min_birth(df)}
    for spec_name, values in unit_values.items():
        plot_hist_by_group(values, spec_name)
        plot_hist_pooled(values, spec_name)


# ----------------------------------------------------------------------
# BETTI
# ----------------------------------------------------------------------
def compute_betti(df: pd.DataFrame, radii_by_group: dict, r_q_by_group: dict) -> pd.DataFrame:
    """
    Betti(r) = # features con birth <= r < death, por (unidad, dimensión), con el
    grid de radios del grupo (adh_comb, celltype, dimension) de cada unidad.
    Las combinaciones unidad x dimensión sin features (p.ej. sims sin H1) se
    rellenan con Betti = 0 en todos los radios. La columna R_Q_COL es el radio
    cuantil del grupo (NA si el grupo no tiene ningún feature con death finito).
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
        block[R_Q_COL] = r_q_by_group[gkey]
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


def compute_and_save_betti() -> pd.DataFrame:
    """Calcula Betti desde birth_death.csv y lo guarda en BETTI_CSV (siempre recalcula)."""
    bd = load_birth_death()
    radii_by_group, r_q_by_group, _, _ = get_radii_by_group(bd, verbose=True)
    betti_df = compute_betti(bd, radii_by_group, r_q_by_group)
    print(betti_df.shape)
    check_group_sizes(betti_df)
    BETTI_CSV.parent.mkdir(parents=True, exist_ok=True)
    betti_df.to_csv(BETTI_CSV, index=False, na_rep=NA_REP)
    print(f"Guardado: {BETTI_CSV}")
    return betti_df


def read_betti() -> pd.DataFrame:
    """Lee BETTI_CSV (generado con `python betti_pipeline.py compute`) para graficar."""
    betti_df = pd.read_csv(BETTI_CSV, dtype={"adh_comb": str, "sim_name": str,
                                              "celltype": str, "morphospace_type": str})
    print(f"{BETTI_CSV.name}: {betti_df.shape}")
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
        compute_and_save_betti()
