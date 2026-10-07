"""
Configuracion para el pipeline de heredabilidad con adhesion HOMOGENEA.
Reutiliza los parametros de simulacion de cc3d_config.py.
"""

import os

from cc3d_config import SCRIPT_DIR, NUM_STEPS, NUM_CORES, DIM_X, DIM_Y  # noqa: F401

# ---------------------------------------------------------------------------
# Rutas
# ---------------------------------------------------------------------------
# PIF de 2 tipos celulares (a, b). NO es checkerboard_2alleles.pif.
PIF_HOMO = os.path.join(SCRIPT_DIR, "checkerboard.pif")

# Las variables de entorno permiten correr pruebas sin ensuciar el batch real.
BASE_OUTPUT_DIR = os.environ.get(
    "HOMO_OUTPUT_DIR", "/scratch/jessicac/homo_heritability_5x5x5")

# ---------------------------------------------------------------------------
# Estructura del batch
# ---------------------------------------------------------------------------
REPLICATES_PER_COMBO = int(os.environ.get("HOMO_REPS", 100))  # sims por rol y combo

# Padres e hijos son identicos en el caso homogeneo: solo cambia el nombre
# de los archivos de salida.
ROLES = {
    "parents":  {"prefix": "sim_parent", "finish_csv": "finish_cells_parents.csv"},
    "children": {"prefix": "sim_child",  "finish_csv": "finish_cells_children.csv"},
}
