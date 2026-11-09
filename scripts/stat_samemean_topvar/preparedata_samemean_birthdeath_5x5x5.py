import re
from pathlib import Path

import pandas as pd

"""
Integra todos los CSV de diagramas de persistencia en un solo dataframe.

Fuentes:
  rips_5x5x5       -> celltype 'X'  (sin sufijo en el nombre del csv)
  rips_grupos-002  -> celltype 'A' o 'B' (sufijo _A / _B en el nombre del csv)

Columnas del dataframe final:
  dimension, birth, death   -> contenido del csv
  adh_comb                  -> carpeta 'samemean_<a>_<b>_<c>' (ej. '1_1_25')
  sim_name                  -> nombre del csv antes de '_30500_centroides'
  celltype                  -> 'A' / 'B' / 'X'
  morphospace_type          -> 'hetero' u 'homo', inferido de sim_name
"""

# ----------------------------------------------------------------------
# CONFIG
# ----------------------------------------------------------------------
BASE_DIR = Path("/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/5x5x5")

# (carpeta raíz, celltype esperado: None = viene del nombre del csv)
ROOT_DIRS = [
    BASE_DIR / "rips_5x5x5" / "rips",
    BASE_DIR / "rips_grupos-002" / "rips_grupos",
]

OUTPUT_CSV = BASE_DIR / "birth_death.csv"

DEFAULT_CELLTYPE = "X"
EXPECTED_COLUMNS = ["dimension", "birth", "death"]
FINAL_COLUMNS = EXPECTED_COLUMNS + ["adh_comb", "sim_name", "celltype", "morphospace_type"]

# <sim_name>_30500_centroides[_A|_B].csv
FILENAME_RE = re.compile(r"^(?P<sim_name>.+)_30500_centroides(?:_(?P<celltype>[AB]))?\.csv$")

# Carpetas tipo 'samemean_1_1_25'
ADHCOMB_RE = re.compile(r"^samemean_(?P<adh_comb>\d+_\d+_\d+)$")


# ----------------------------------------------------------------------
# HELPERS
# ----------------------------------------------------------------------
def classify_morphospace(sim_name: str) -> str:
    """
    hetero: 0.0_0.0_..._130.74_404  -> parámetros float + id entero al final
    homo:   1_1_100_24              -> todos enteros

    El último token es siempre el id de la simulación (entero), así que
    la clasificación se hace sólo con los tokens anteriores.
    """
    params = sim_name.split("_")[:-1]
    if not params:
        return "mixed"
    has_float = ["." in t for t in params]
    if all(has_float):
        return "hetero"
    if not any(has_float):
        return "homo"
    return "mixed"  # se reporta para inspección


def find_adh_comb(csv_path: Path) -> str | None:
    """Sube por los padres hasta encontrar 'samemean_<a>_<b>_<c>'."""
    for parent in csv_path.parents:
        m = ADHCOMB_RE.match(parent.name)
        if m:
            return m.group("adh_comb")
    return None


# ----------------------------------------------------------------------
# MAIN LOGIC
# ----------------------------------------------------------------------
def collect_rows() -> pd.DataFrame:
    frames = []
    skipped_no_adh, skipped_bad_csv = [], []

    for root in ROOT_DIRS:
        if not root.exists():
            print(f"WARNING: no existe la carpeta: {root}")
            continue

        n_root = 0
        for csv_path in root.rglob("*_30500_centroides*.csv"):
            m = FILENAME_RE.match(csv_path.name)
            if not m:
                continue

            adh_comb = find_adh_comb(csv_path)
            if adh_comb is None:
                skipped_no_adh.append(str(csv_path))
                continue

            try:
                df = pd.read_csv(csv_path)
            except pd.errors.EmptyDataError:
                skipped_bad_csv.append(str(csv_path))
                continue

            if not set(EXPECTED_COLUMNS).issubset(df.columns):
                skipped_bad_csv.append(str(csv_path))
                continue

            sim_name = m.group("sim_name")
            df = df[EXPECTED_COLUMNS].copy()
            df["adh_comb"] = adh_comb
            df["sim_name"] = sim_name
            df["celltype"] = m.group("celltype") or DEFAULT_CELLTYPE
            df["morphospace_type"] = classify_morphospace(sim_name)

            frames.append(df)
            n_root += 1

        print(f"{root}: {n_root} csv leídos")

    for label, lst in [("sin carpeta 'samemean_*'", skipped_no_adh),
                       ("vacíos o con columnas inesperadas", skipped_bad_csv)]:
        if lst:
            print(f"Note: {len(lst)} csv {label} (omitidos):")
            for p in lst[:10]:
                print(f"   {p}")
            if len(lst) > 10:
                print(f"   ... y {len(lst) - 10} más")

    if not frames:
        raise RuntimeError("No se encontró ningún csv válido en las carpetas raíz.")

    return pd.concat(frames, ignore_index=True)[FINAL_COLUMNS]


if __name__ == "__main__":
    combined_df = collect_rows()

    print(combined_df.shape)
    print(combined_df.head())

    # Resumen de control
    print("\nsim_name únicos por celltype x morphospace_type:")
    print(combined_df.groupby(["celltype", "morphospace_type"])["sim_name"].nunique())
    print(f"\nadh_comb únicos: {combined_df['adh_comb'].nunique()}")

    mixed = combined_df[combined_df["morphospace_type"] == "mixed"]
    if not mixed.empty:
        print(f"WARNING: {mixed['sim_name'].nunique()} sim_name(s) 'mixed':")
        print(mixed["sim_name"].unique())

    combined_df.to_csv(OUTPUT_CSV, index=False)
    print(f"Guardado en {OUTPUT_CSV}")
