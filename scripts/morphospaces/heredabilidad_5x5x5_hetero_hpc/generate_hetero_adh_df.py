"""
Corre este script UNA sola vez, a mano, en el login node (o en un job
interactivo corto) ANTES de lanzar cualquier job array.

Muestrea las energias de adhesion heterogeneas (gamma.rvs, usando cada
combo homogeneo de adhvalues.combs como media) y las guarda en un unico
CSV: hetero_adh_df.csv.

Por que este script existe por separado de gamma.py / hetero_morphospace.py:
la version anterior de hetero_morphospace.py hacia
`from gamma import hetero_adh_df`, lo que ejecuta TODO gamma.py (y por lo
tanto vuelve a muestrear valores aleatorios nuevos) cada vez que ese script
se importa o corre. Ese es exactamente el problema que ya habiamos
corregido para el batch anterior (hetero_morphospace_array.py ya leia de
un CSV precomputado en vez de importar gamma). Aqui aplicamos la misma
correccion: se corre este script una sola vez, se guarda el resultado en
disco, y tanto hetero_morphospace_array.py como hetero_morphospace_f1_array.py
solo LEEN ese CSV — nunca vuelven a muestrear la distribucion.
"""

import numpy as np
import pandas as pd
from scipy.stats import gamma

from adhvalues import combs
from cc3d_config import ADH_VALUES_CSV, ROWS_PER_COMBO, ADH_COLUMNS, COMBO_COLUMNS

STD = 20
VARIANCE = STD ** 2


def draw_from_media(media, num_samples):
    theta = VARIANCE / media
    alpha = (media ** 2) / VARIANCE
    return np.round(gamma.rvs(alpha, loc=0, scale=theta, size=num_samples), 2)


def main():
    rows = []
    for jaa, jab, jbb in combs:
        for _ in range(ROWS_PER_COMBO):
            aa_vals = draw_from_media(jaa, 3)   # a1a1, a1a2, a2a2
            ab_vals = draw_from_media(jab, 4)   # a1b1, a1b2, a2b1, a2b2
            bb_vals = draw_from_media(jbb, 3)   # b1b1, b1b2, b2b2
            rows.append([jaa, jab, jbb] + list(aa_vals) + list(ab_vals) + list(bb_vals))

    df = pd.DataFrame(rows, columns=COMBO_COLUMNS + ADH_COLUMNS)
    df.to_csv(ADH_VALUES_CSV, index=False)
    print(f"Escritas {len(df)} filas ({len(combs)} combos x {ROWS_PER_COMBO} draws) en {ADH_VALUES_CSV}")


if __name__ == "__main__":
    main()
