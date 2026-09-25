"""
Helper de nombres de carpeta para el batch de heredabilidad.

Estructura de carpetas que se genera bajo BASE_OUTPUT_DIR:

    hetero_heritability_5x5x5/
        hetero_heritability_<jaa>_<jab>_<jbb>/              <- 1 de 125 combos
            <a1a1>_<a1a2>_<a2a2>_<a1b1>_<a1b2>_<a2b1>_<a2b2>_<b1b1>_<b1b2>_<b2b2>/
                sim_parent_000.vtk ... sim_parent_099.vtk
                finish_cells_parents.csv
                sim_child_000.vtk  ... sim_child_099.vtk
                finish_cells_children.csv

<jaa>_<jab>_<jbb> son los valores enteros del combo homogeneo (adhvalues.combs).
La segunda carpeta usa los 10 valores heterogeneos reales de esa fila de
hetero_adh_df, con 2 decimales, en el mismo orden que ADH_COLUMNS.
"""

import os

from cc3d_config import BASE_OUTPUT_DIR, ADH_COLUMNS, COMBO_COLUMNS


def combo_folder_name(row):
    jaa, jab, jbb = (int(row[c]) for c in COMBO_COLUMNS)
    return f"hetero_heritability_{jaa}_{jab}_{jbb}"


def row_folder_name(row):
    return "_".join(f"{row[c]:.2f}" for c in ADH_COLUMNS)


def row_output_dir(row):
    """Crea (si hace falta) y devuelve la carpeta de 2do nivel para esta fila."""
    path = os.path.join(BASE_OUTPUT_DIR, combo_folder_name(row), row_folder_name(row))
    os.makedirs(path, exist_ok=True)
    return path
