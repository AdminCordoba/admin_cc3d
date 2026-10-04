"""
Calcula media y desviación estándar de las distancias de cada matriz Wasserstein
a partir del CSV largo generado por matricesdedistancia_11x11.py.

Una "matriz" = combinación única de
    morphospace_type, morphospace_id, celltype, dimension

Se carga el CSV completo (solo las columnas necesarias, con dtypes compactos)
y se agrupa de una sola vez.

Salida: una fila por matriz con
    morphospace_type, morphospace_id, celltype, dimension, n_values, mean, sd
"""

from pathlib import Path

import pandas as pd

# ----------------------------------------------------------------------------
# CONFIGURACIÓN
# ----------------------------------------------------------------------------
INPUT_CSV = Path(
    "/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/"
    "wasserstein_all_distances.csv"
)
OUTPUT_CSV = INPUT_CSV.with_name("distances_11x11_stats.csv")

GROUP_COLS = ["morphospace_type", "morphospace_id", "celltype", "dimension"]
VALUE_COL = "distance"

SD_DDOF = 1  # 1 = desviación estándar muestral, 0 = poblacional

MATRIX_SIZE = 1331
EXPECTED_N = MATRIX_SIZE * (MATRIX_SIZE - 1) // 2  # valores en triángulo superior

READ_DTYPES = {col: "category" for col in GROUP_COLS}
READ_DTYPES[VALUE_COL] = "float64"


# ----------------------------------------------------------------------------
# FUNCIONES
# ----------------------------------------------------------------------------
def compute_matrix_stats() -> pd.DataFrame:
    df = pd.read_csv(
        INPUT_CSV,
        usecols=GROUP_COLS + [VALUE_COL],
        dtype=READ_DTYPES,
    )
    print(f"Filas leídas: {len(df):,}")

    grouped = df.groupby(GROUP_COLS, observed=True)[VALUE_COL]
    stats = pd.DataFrame({
        "n_values": grouped.count(),
        "mean": grouped.mean(),
        "sd": grouped.std(ddof=SD_DDOF),
    })
    return stats.reset_index().sort_values(GROUP_COLS).reset_index(drop=True)


# ----------------------------------------------------------------------------
# MAIN
# ----------------------------------------------------------------------------
if __name__ == "__main__":
    stats = compute_matrix_stats()

    print()
    print(f"Matrices encontradas: {len(stats)}")
    bad = stats[stats["n_values"] != EXPECTED_N]
    if bad.empty:
        print(f"Todas tienen {EXPECTED_N:,} valores (esperado para {MATRIX_SIZE}x{MATRIX_SIZE}).")
    else:
        print(f"ATENCIÓN: {len(bad)} matrices no tienen {EXPECTED_N:,} valores:")
        print(bad)

    print(stats.head())
    stats.to_csv(OUTPUT_CSV, index=False)
    print(f"Guardado en: {OUTPUT_CSV}")
