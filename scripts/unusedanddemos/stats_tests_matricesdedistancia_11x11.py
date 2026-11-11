"""
Compara hetero vs homo usando la media de cada matriz Wasserstein como unidad
de análisis (salida de stats_matricesdedistancia_11x11.py).

Para cada combinación de celltype x dimension (p. ej. X-dim0, A-dim1, ...)
se comparan las medias de las matrices hetero contra las de las matrices homo
con:

  - Mann-Whitney U de una cola (H1: las medias hetero son mayores que las homo)
  - Correlación rank-biserial como tamaño de efecto
    (>0: las matrices hetero tienden a tener medias mayores que las homo)
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

# ----------------------------------------------------------------------------
# CONFIGURACIÓN
# ----------------------------------------------------------------------------
INPUT_CSV = Path(
    "/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/"
    "distances_11x11_stats.csv"
)
OUTPUT_CSV = INPUT_CSV.with_name("MannWhitney_distancias_11x11.csv")

VALUE_COL = "mean"                     # variable que se compara (media por matriz)
GROUP_COL = "morphospace_type"         # columna que define los dos grupos
GROUP_A = "homo"
GROUP_B = "hetero"
STRATA_COLS = ["celltype", "dimension"]  # una prueba por cada combinación

# H1: las medias de GROUP_A (hetero) son mayores que las de GROUP_B (homo)
MWU_ALTERNATIVE = "less"


# ----------------------------------------------------------------------------
# FUNCIONES
# ----------------------------------------------------------------------------
def mann_whitney(x: np.ndarray, y: np.ndarray) -> dict:
    """Mann-Whitney U y correlación rank-biserial (>0: x tiende a ser mayor que y)."""
    res = stats.mannwhitneyu(x, y, alternative=MWU_ALTERNATIVE)
    rank_biserial = 2 * res.statistic / (len(x) * len(y)) - 1
    return {
        "mwu_U": res.statistic,
        "mwu_p": res.pvalue,
        "rank_biserial": rank_biserial,
    }


def run_tests(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for strata_values, sub in df.groupby(STRATA_COLS, observed=True):
        x = sub.loc[sub[GROUP_COL] == GROUP_A, VALUE_COL].to_numpy(dtype=float)
        y = sub.loc[sub[GROUP_COL] == GROUP_B, VALUE_COL].to_numpy(dtype=float)

        if len(x) < 1 or len(y) < 1:
            print(f"AVISO: {strata_values} omitido (n_{GROUP_A}={len(x)}, n_{GROUP_B}={len(y)})")
            continue

        row = dict(zip(STRATA_COLS, strata_values))
        row.update({
            f"n_{GROUP_A}": len(x),
            f"n_{GROUP_B}": len(y),
            f"mean_{GROUP_A}": x.mean(),
            f"mean_{GROUP_B}": y.mean(),
        })
        row.update(mann_whitney(x, y))
        rows.append(row)

    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------
# MAIN
# ----------------------------------------------------------------------------
if __name__ == "__main__":
    matrix_stats = pd.read_csv(INPUT_CSV)
    results = run_tests(matrix_stats)

    print(f"Mann-Whitney {GROUP_A} vs {GROUP_B} sobre '{VALUE_COL}' por matriz\n")
    print(results.to_string(index=False, float_format=lambda v: f"{v:.4g}"))

    results.to_csv(OUTPUT_CSV, index=False)
    print(f"\nGuardado en: {OUTPUT_CSV}")
