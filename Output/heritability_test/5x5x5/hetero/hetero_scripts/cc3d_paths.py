"""
Helper de nombres de carpeta para el batch de heredabilidad.

Estructura de carpetas que se genera bajo BASE_OUTPUT_DIR:

    hetero_heritability_5x5x5/
        hetero_heritability_<jaa>_<jab>_<jbb>/              <- 1 de 125 combos
            row<idx>_<a1a1>_<a1a2>_..._<b2b2>/
                sim_parent_000.vtk ... sim_parent_099.vtk
                finish_cells_parents.csv
                sim_child_000.vtk  ... sim_child_099.vtk
                finish_cells_children.csv

<jaa>_<jab>_<jbb> son los valores enteros del combo homogeneo (adhvalues.combs).
La segunda carpeta lleva el prefijo row<idx> (unico) y los 10 valores
heterogeneos de esa fila, con 2 decimales, en el orden de ADH_COLUMNS.
"""

import os

import pandas as pd

from cc3d_config import (
    BASE_OUTPUT_DIR, ADH_COLUMNS, COMBO_COLUMNS, REPLICATES_PER_ROW,
)


def combo_folder_name(row):
    jaa, jab, jbb = (int(row[c]) for c in COMBO_COLUMNS)
    return f"hetero_heritability_{jaa}_{jab}_{jbb}"


def row_folder_name(row):
    return "_".join(f"{row[c]:.2f}" for c in ADH_COLUMNS)


def row_dir(row, row_idx):
    """Ruta de la carpeta de 2do nivel para esta fila (NO la crea).

    Se antepone row_idx (unico, viene de SLURM_ARRAY_TASK_ID) porque los
    valores redondeados a 2 decimales NO son unicos: combos con medias bajas
    producen draws de la gamma identicos o cercanos a 0.00, y sin el prefijo
    tareas concurrentes se pisaban los .vtk (bug de la validacion del
    10/sep/2026).
    """
    return os.path.join(
        BASE_OUTPUT_DIR, combo_folder_name(row),
        f"row{row_idx:04d}_{row_folder_name(row)}",
    )


def row_output_dir(row, row_idx):
    """Crea (si hace falta) y devuelve la carpeta de esta fila."""
    path = row_dir(row, row_idx)
    os.makedirs(path, exist_ok=True)
    return path


def row_is_done(row, row_idx, finish_csv_name):
    """True si la tarea ya termino: existe su CSV final y tiene
    REPLICATES_PER_ROW filas (un CSV a medio escribir o vacio cuenta como
    NO terminado)."""
    csv_path = os.path.join(row_dir(row, row_idx), finish_csv_name)
    if not os.path.isfile(csv_path):
        return False
    try:
        return len(pd.read_csv(csv_path)) == REPLICATES_PER_ROW
    except Exception:
        return False
