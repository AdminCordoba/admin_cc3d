"""
Corre este script UNA sola vez, a mano, en el login node (o en un job
interactivo corto) ANTES de lanzar cualquier job array.

Muestrea las energias de adhesion heterogeneas (gamma.rvs, usando cada
combo homogeneo de adhvalues.combs como media) y guarda DOS csv:
  - ADH_VALUES_CSV: los valores de adhesion que usan las simulaciones.
  - STATS_CHECK_CSV: promedio/desv. std. proporcionados vs. muestreados
    por cada draw, para control de calidad (equivalente al stats_check
    del gamma.py original).

Los scripts de simulacion (hetero_morphospace_array.py y
hetero_morphospace_f1_array.py) SOLO leen ADH_VALUES_CSV; nunca deben
volver a muestrear la distribucion gamma.
"""

import numpy as np
import pandas as pd
from scipy.stats import gamma

from adhvalues import combs
from cc3d_config import (
    ADH_VALUES_CSV, STATS_CHECK_CSV, ROWS_PER_COMBO, ADH_COLUMNS, COMBO_COLUMNS,
)

STD = 20
VARIANCE = STD ** 2

STATS_COLUMNS = [
    "aa_provided_mean", "aa_sample_mean", "aa_provided_std", "aa_sample_std",
    "ab_provided_mean", "ab_sample_mean", "ab_provided_std", "ab_sample_std",
    "bb_provided_mean", "bb_sample_mean", "bb_provided_std", "bb_sample_std",
]


def draw_from_media(media, num_samples):
    theta = VARIANCE / media
    alpha = (media ** 2) / VARIANCE
    values = np.round(gamma.rvs(alpha, loc=0, scale=theta, size=num_samples), 2)
    return values, float(np.mean(values)), float(np.std(values))


def main():
    adh_rows = []
    stats_rows = []

    for jaa, jab, jbb in combs:
        for _ in range(ROWS_PER_COMBO):
            aa_vals, aa_mean, aa_std = draw_from_media(jaa, 3)   # a1a1, a1a2, a2a2
            ab_vals, ab_mean, ab_std = draw_from_media(jab, 4)   # a1b1, a1b2, a2b1, a2b2
            bb_vals, bb_mean, bb_std = draw_from_media(jbb, 3)   # b1b1, b1b2, b2b2

            adh_rows.append(
                [jaa, jab, jbb] + list(aa_vals) + list(ab_vals) + list(bb_vals)
            )
            stats_rows.append([
                jaa, aa_mean, STD, aa_std,
                jab, ab_mean, STD, ab_std,
                jbb, bb_mean, STD, bb_std,
            ])

    adh_df = pd.DataFrame(adh_rows, columns=COMBO_COLUMNS + ADH_COLUMNS)
    adh_df.to_csv(ADH_VALUES_CSV, index=False)
    print(f"Escritas {len(adh_df)} filas ({len(combs)} combos x {ROWS_PER_COMBO} draws) en {ADH_VALUES_CSV}")

    stats_df = pd.DataFrame(stats_rows, columns=STATS_COLUMNS)
    stats_df.to_csv(STATS_CHECK_CSV, index=False)
    print(f"Escritas {len(stats_df)} filas de control de calidad en {STATS_CHECK_CSV}")


if __name__ == "__main__":
    main()
