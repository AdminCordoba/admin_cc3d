from pathlib import Path
import re
import numpy as np
import pandas as pd

"""
Recorre la estructura de carpetas:

    tda_heritability/
    ├── global/
    │   └── heritability_<a>_<b>_<c>/
    │       ├── wasserstein_dim0.csv
    │       └── wasserstein_dim1.csv
    └── tiposcelulares/
        └── heritability_<a>_<b>_<c>/
            ├── heritability_hetero_<a>_<b>_<c>/
            │   ├── wasserstein_dim0_A.csv
            │   ├── wasserstein_dim0_B.csv
            │   ├── wasserstein_dim1_A.csv
            │   └── wasserstein_dim1_B.csv
            └── heritability_homo_<a>_<b>_<c>/
                ├── wasserstein_dim0_A.csv
                ├── wasserstein_dim0_B.csv
                ├── wasserstein_dim1_A.csv
                └── wasserstein_dim1_B.csv

Cada archivo .csv es una matriz de distancias cuadrada (filas y columnas
llevan los mismos nombres de simulación). El script:

  1. Convierte cada matriz a formato largo (sim1, sim2, distance).
  2. Agrega columnas de metadatos extraídas de los nombres de carpeta/archivo:
       - celltype:          'X' (global), 'A' o 'B' (tiposcelulares)
       - adh_comb:          parte numérica del nombre de carpeta, p. ej. '34_67_67'
       - dimension:         'dim0' o 'dim1'
       - comparison:        'homo-homo', 'hetero-hetero' u 'homo-hetero'
       - cohort_sim1:       'parental' o 'f1', extraído del nombre de sim1
       - cohort_sim2:       'parental' o 'f1', extraído del nombre de sim2
       - cohort-comparison: 'parental-parental', 'f1-f1' o 'parental-f1'
  3. Concatena todo en un único DataFrame y lo guarda en CSV.
  4. Genera una segunda versión filtrada que:
       - conserva sólo 'homo-homo' y 'hetero-hetero' (descarta 'homo-hetero')
       - conserva sólo 'parental-f1' (descarta 'parental-parental' y 'f1-f1')
"""

# Carpeta raíz que contiene 'global' y 'tiposcelulares'.
# Cambiar por la ruta real en el equipo donde se ejecute el script.
BASE_DIR = Path("/home/adminc/Documents/admin_cc3d/Output/tda_heritability")
GLOBAL_DIR = BASE_DIR / "global"
CELLTYPES_DIR = BASE_DIR / "tiposcelulares"

# Archivos de salida
OUTPUT_COMBINED_CSV = BASE_DIR / "heritability_tdaDistances.csv"
OUTPUT_FILTERED_CSV = BASE_DIR / "heritability_tdaDistances_filtered.csv"

# Si True, cada matriz se reduce a su triángulo superior (i < j), es decir,
# se conserva un solo registro por par de simulaciones y se descarta la
# diagonal (distancia consigo misma = 0). Si se necesitan ambas direcciones
# del par (sim1, sim2) y (sim2, sim1), cambiar a False.
KEEP_ONLY_UPPER_TRIANGLE = True

# Categorías de comparación válidas que se conservan al final
VALID_COMPARISONS = {"homo-homo", "hetero-hetero"}

# Categorías de cohort-comparison válidas que se conservan al final
VALID_COHORT_COMPARISONS = {"parental-f1"}

# Rango de índice de simulación (número justo antes de "_30500") que
# corresponde a cada cohort, sólo para simulaciones tipo 'homo'
PARENTAL_INDEX_RANGE = (1, 100)
F1_INDEX_RANGE = (101, 200)

# Patrones para extraer el índice de simulación y el marcador '_f1_'
RE_SIM_INDEX = re.compile(r"_(\d+)_30500")
RE_HETERO_F1_MARKER = re.compile(r"_f1_\d+_30500")

# Expresiones regulares para interpretar nombres de carpetas
RE_HERITABILITY_FOLDER = re.compile(r"^heritability_(\d+(?:\.\d+)?_\d+(?:\.\d+)?_\d+(?:\.\d+)?)$")
RE_HERITABILITY_SUBTYPE_FOLDER = re.compile(
    r"^heritability_(hetero|homo)_(\d+(?:\.\d+)?_\d+(?:\.\d+)?_\d+(?:\.\d+)?)$"
)

DIMENSIONS = ["dim0", "dim1"]
CELLTYPE_LETTERS = ["A", "B"]


def matrix_csv_to_long(csv_path: Path) -> pd.DataFrame:
    """Lee una matriz de distancias cuadrada (primera columna = índice,
    encabezado = nombres de simulación) y la transforma a formato largo
    con columnas sim1, sim2, distance.
    """
    matrix = pd.read_csv(csv_path, index_col=0)

    # Asegurar que el orden de filas y columnas coincida exactamente
    matrix = matrix.loc[matrix.index, matrix.index]

    names = matrix.index.to_numpy()
    values = matrix.to_numpy()
    n = len(names)

    if KEEP_ONLY_UPPER_TRIANGLE:
        rows, cols = np.triu_indices(n, k=1)
    else:
        ii, jj = np.indices((n, n))
        mask = ii != jj  # excluir siempre la diagonal
        rows, cols = ii[mask], jj[mask]

    return pd.DataFrame(
        {
            "sim1": names[rows],
            "sim2": names[cols],
            "distance": values[rows, cols],
        }
    )


def sim_group_global(sim_name: str) -> str:
    """Extrae 'homo' o 'hetero' del inicio del nombre de una simulación
    proveniente de la carpeta 'global'.
    """
    if sim_name.startswith("homo_"):
        return "homo"
    if sim_name.startswith("hetero_"):
        return "hetero"
    raise ValueError(f"No se pudo determinar homo/hetero en: {sim_name}")


def sim_subtype_array_global(sim_series: pd.Series) -> np.ndarray:
    """Devuelve un array 'homo'/'hetero' según el prefijo de cada nombre de
    simulación proveniente de la carpeta 'global'.
    """
    return np.where(sim_series.str.startswith("homo_"), "homo", "hetero")


def add_comparison_column_global(long_df: pd.DataFrame, g1: np.ndarray, g2: np.ndarray) -> pd.DataFrame:
    """Añade la columna 'comparison' para datos de 'global', comparando
    el subtipo (homo/hetero) ya calculado de sim1 y sim2.
    """
    long_df["comparison"] = np.where(g1 == g2, np.char.add(np.char.add(g1, "-"), g2), "homo-hetero")
    return long_df


def extract_cohort_series(sim_series: pd.Series, subtype: np.ndarray) -> pd.Series:
    """Determina el cohort ('parental' o 'f1') de cada nombre de simulación
    en `sim_series`, usando `subtype` (array con 'homo'/'hetero', mismo largo
    que sim_series) para decidir qué regla aplicar a cada elemento:

      - homo:   se basa en el índice numérico justo antes de '_30500':
                1-100 -> 'parental', 101-200 -> 'f1'.
      - hetero: se basa en si aparece el marcador '_f1_' justo antes del
                índice y de '_30500': si aparece -> 'f1', si no -> 'parental'.

    Si no se puede determinar (patrón inesperado o índice fuera de rango),
    se asigna 'desconocido' y se reporta un aviso.
    """
    sim_series = sim_series.astype(str)
    subtype = np.asarray(subtype)

    # --- Regla para nombres tipo 'homo' ---
    idx_extracted = sim_series.str.extract(RE_SIM_INDEX)[0]
    idx_numeric = pd.to_numeric(idx_extracted, errors="coerce")

    cohort_from_index = np.select(
        [
            idx_numeric.between(*PARENTAL_INDEX_RANGE),
            idx_numeric.between(*F1_INDEX_RANGE),
        ],
        ["parental", "f1"],
        default="desconocido",
    )

    # --- Regla para nombres tipo 'hetero' ---
    has_f1_marker = sim_series.str.contains(RE_HETERO_F1_MARKER, regex=True)
    cohort_from_marker = np.where(has_f1_marker, "f1", "parental")

    cohort = np.where(subtype == "homo", cohort_from_index, cohort_from_marker)

    n_unknown = int((cohort == "desconocido").sum())
    if n_unknown:
        ejemplos = sim_series[cohort == "desconocido"].unique()[:5]
        print(f"[AVISO] No se pudo determinar cohort para {n_unknown} nombre(s), ej.: {list(ejemplos)}")

    return pd.Series(cohort, index=sim_series.index)


def build_cohort_comparison(cohort1: pd.Series, cohort2: pd.Series) -> np.ndarray:
    """Combina el cohort de sim1 y sim2 en la columna 'cohort-comparison':
    'parental-parental', 'f1-f1' o 'parental-f1'. Si alguno de los dos
    cohortes no se pudo determinar, se asigna 'desconocido'.
    """
    c1 = np.asarray(cohort1)
    c2 = np.asarray(cohort2)

    conditions = [
        (c1 == "parental") & (c2 == "parental"),
        (c1 == "f1") & (c2 == "f1"),
        ((c1 == "parental") & (c2 == "f1")) | ((c1 == "f1") & (c2 == "parental")),
    ]
    choices = ["parental-parental", "f1-f1", "parental-f1"]
    return np.select(conditions, choices, default="desconocido")



def process_global() -> pd.DataFrame:
    frames = []

    if not GLOBAL_DIR.exists():
        print(f"[AVISO] No existe la carpeta: {GLOBAL_DIR}")
        return pd.DataFrame()

    for folder in sorted(GLOBAL_DIR.iterdir()):
        if not folder.is_dir():
            continue
        match = RE_HERITABILITY_FOLDER.match(folder.name)
        if not match:
            print(f"[AVISO] Carpeta con nombre inesperado, se omite: {folder.name}")
            continue
        adh_comb = match.group(1)

        for dim in DIMENSIONS:
            csv_path = folder / f"wasserstein_{dim}.csv"
            if not csv_path.exists():
                print(f"[AVISO] No se encontró: {csv_path}")
                continue

            long_df = matrix_csv_to_long(csv_path)
            long_df["celltype"] = "X"
            long_df["adh_comb"] = adh_comb
            long_df["dimension"] = dim

            g1 = sim_subtype_array_global(long_df["sim1"])
            g2 = sim_subtype_array_global(long_df["sim2"])
            long_df = add_comparison_column_global(long_df, g1, g2)

            long_df["cohort_sim1"] = extract_cohort_series(long_df["sim1"], g1)
            long_df["cohort_sim2"] = extract_cohort_series(long_df["sim2"], g2)
            long_df["cohort-comparison"] = build_cohort_comparison(
                long_df["cohort_sim1"], long_df["cohort_sim2"]
            )

            frames.append(long_df)

    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()



def process_tiposcelulares() -> pd.DataFrame:
    frames = []

    if not CELLTYPES_DIR.exists():
        print(f"[AVISO] No existe la carpeta: {CELLTYPES_DIR}")
        return pd.DataFrame()

    for outer_folder in sorted(CELLTYPES_DIR.iterdir()):
        if not outer_folder.is_dir():
            continue
        if not RE_HERITABILITY_FOLDER.match(outer_folder.name):
            print(f"[AVISO] Carpeta con nombre inesperado, se omite: {outer_folder.name}")
            continue

        for inner_folder in sorted(outer_folder.iterdir()):
            if not inner_folder.is_dir():
                continue
            match = RE_HERITABILITY_SUBTYPE_FOLDER.match(inner_folder.name)
            if not match:
                print(f"[AVISO] Subcarpeta con nombre inesperado, se omite: {inner_folder.name}")
                continue

            subtype, adh_comb = match.group(1), match.group(2)
            comparison = f"{subtype}-{subtype}"

            for dim in DIMENSIONS:
                for celltype in CELLTYPE_LETTERS:
                    csv_path = inner_folder / f"wasserstein_{dim}_{celltype}.csv"
                    if not csv_path.exists():
                        print(f"[AVISO] No se encontró: {csv_path}")
                        continue

                    long_df = matrix_csv_to_long(csv_path)
                    long_df["celltype"] = celltype
                    long_df["adh_comb"] = adh_comb
                    long_df["dimension"] = dim
                    long_df["comparison"] = comparison

                    # Todas las simulaciones dentro de este archivo comparten
                    # el mismo subtipo (homo/hetero), definido por la subcarpeta
                    subtype_array = np.full(len(long_df), subtype)
                    long_df["cohort_sim1"] = extract_cohort_series(long_df["sim1"], subtype_array)
                    long_df["cohort_sim2"] = extract_cohort_series(long_df["sim2"], subtype_array)
                    long_df["cohort-comparison"] = build_cohort_comparison(
                        long_df["cohort_sim1"], long_df["cohort_sim2"]
                    )

                    frames.append(long_df)

    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()



def main() -> None:
    print("Procesando carpeta 'global'...")
    df_global = process_global()
    print(f"  -> {len(df_global)} filas")

    print("Procesando carpeta 'tiposcelulares'...")
    df_celltypes = process_tiposcelulares()
    print(f"  -> {len(df_celltypes)} filas")

    combined = pd.concat([df_global, df_celltypes], ignore_index=True)
    combined = combined[
        [
            "adh_comb", "celltype", "dimension", "comparison", "sim1", "sim2", 
            "cohort_sim1", "cohort_sim2", "cohort-comparison", "distance"
        ]
    ]

    print(f"\nTotal combinado: {len(combined)} filas")
    print(combined["comparison"].value_counts())
    print(combined["cohort-comparison"].value_counts())

    combined.to_csv(OUTPUT_COMBINED_CSV, index=False)
    print(f"\nGuardado dataframe completo en: {OUTPUT_COMBINED_CSV}")

    filtered = combined[
        combined["comparison"].isin(VALID_COMPARISONS)
        & combined["cohort-comparison"].isin(VALID_COHORT_COMPARISONS)
    ].reset_index(drop=True)

    print(f"\nTotal filtrado (sólo homo-homo/hetero-hetero y sólo parental-f1): {len(filtered)} filas")
    print(filtered["comparison"].value_counts())
    print(filtered["cohort-comparison"].value_counts())

    filtered.to_csv(OUTPUT_FILTERED_CSV, index=False)
    print(f"Guardado dataframe filtrado en: {OUTPUT_FILTERED_CSV}")


if __name__ == "__main__":
    main()