"""
Configuracion compartida para el pipeline de heredabilidad con adhesion
heterogenea (hetero_morphospace / hetero_morphospace_f1).

Todos los demas scripts importan sus constantes de aqui, para que
cambiar una ruta o un parametro no implique tocar 4 archivos distintos.
"""

import os

# ---------------------------------------------------------------------------
# Rutas
# ---------------------------------------------------------------------------
SCRIPT_DIR = os.path.expanduser("~/cc3d_scripts")

# CSV generado UNA sola vez por generate_hetero_adh_df.py.
# Los scripts de simulacion SOLO leen este archivo; nunca deben volver
# a muestrear la distribucion gamma (ver nota en generate_hetero_adh_df.py).
ADH_VALUES_CSV = os.path.join(SCRIPT_DIR, "heritability_hetero_adh_df.csv")
STATS_CHECK_CSV = os.path.join(SCRIPT_DIR, "heritability_stats_check_df.csv")

# Carpeta raiz del batch en /scratch. Dentro de ella se crean las 125
# carpetas de combos y, dentro de cada una, las carpetas por fila de
# hetero_adh_df (ver cc3d_paths.py).
BASE_OUTPUT_DIR = "/scratch/jessicac/hetero_heritability_5x5x5"

LOG_DIR = "/scratch/jessicac/logs"

PIF_TEMPLATE = os.path.join(SCRIPT_DIR, "checkerboard_2alleles.pif")
CHECKERBOARD_CSV = os.path.join(SCRIPT_DIR, "checkerboard_2alleles.csv")

# Almacenamiento LOCAL del nodo de computo (no NFS) para archivos transitorios
# que solo le sirven a esa misma simulacion, como el .pif de F1 que se genera
# y se borra en cada replica. /dev/shm es tmpfs (RAM), asi que ni siquiera
# toca disco local; si por alguna razon no existe en un nodo, cae a /tmp local.
LOCAL_SCRATCH_DIR = "/dev/shm" if os.path.isdir("/dev/shm") else "/tmp"

# ---------------------------------------------------------------------------
# Parametros de simulacion
# ---------------------------------------------------------------------------
NUM_STEPS = 30500
NUM_CORES = 8   # debe coincidir con --cpus-per-task en los .slurm
DIM_X = DIM_Y = 100

# ---------------------------------------------------------------------------
# Estructura del batch
# ---------------------------------------------------------------------------
ROWS_PER_COMBO = 10        # draws de gamma.rvs por cada combo (jaa, jab, jbb)
REPLICATES_PER_ROW = 100   # simulaciones padre (y, por separado, F1) por fila

# Orden de columnas de energias de adhesion. DEBE coincidir con el orden
# usado en generate_hetero_adh_df.py y con el orden posicional que usan
# hetero_morphospace_array.py / hetero_morphospace_f1_array.py.
ADH_COLUMNS = ["a1a1", "a1a2", "a2a2", "a1b1", "a1b2", "a2b1", "a2b2",
               "b1b1", "b1b2", "b2b2"]

# Columnas que guardan el combo homogeneo (medias) del que se muestreo cada fila.
COMBO_COLUMNS = ["comb_jaa", "comb_jab", "comb_jbb"]

# ---------------------------------------------------------------------------
# Marcadores de "tarea completa"
# ---------------------------------------------------------------------------
# Cada tarea escribe este CSV AL FINAL, cuando ya termino sus
# REPLICATES_PER_ROW simulaciones. Si existe y tiene esa cantidad de filas,
# la tarea se considera terminada (ver cc3d_paths.row_is_done).
PARENTS_FINISH_CSV = "finish_cells_parents.csv"
CHILDREN_FINISH_CSV = "finish_cells_children.csv"
