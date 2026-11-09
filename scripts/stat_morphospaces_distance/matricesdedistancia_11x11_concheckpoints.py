"""
Lee todas las matrices de distancias Wasserstein de tda_overallcomparison/,
conserva solo el triángulo superior (sin diagonal) y las junta en un solo
DataFrame en formato largo.

Columnas de salida:
    morphospace_type, morphospace_id, celltype, dimension, sim1, sim2, distance

Checkpoints (se ejecutan por matriz; si alguno falla se detiene el script
antes de escribir el CSV):
    1. morphospace_type coincide con el prefijo de morphospace_id (hetero/homo)
    2. sim1 y sim2 tienen decimales si es hetero y son enteros si es homo
"""

import re
from pathlib import Path

import numpy as np
import pandas as pd

# ----------------------------------------------------------------------------
# CONFIGURACIÓN
# ----------------------------------------------------------------------------
ROOT_DIR = Path("/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison")

# Subcarpeta -> celltype fijo (None = se toma del sufijo _A / _B del archivo)
SOURCE_DIRS = {
    "matrices_individuales_global": "X",
    "matrices_individuales_grupos": None,
}
GLOBAL_DIR = "matrices_individuales_global"
GRUPOS_DIR = "matrices_individuales_grupos"

MORPHOSPACE_TYPES = ("hetero", "homo")

# wasserstein_dim0.csv | wasserstein_dim1_A.csv | wasserstein_dim0_B.csv ...
FILE_PATTERN = re.compile(r"^wasserstein_(dim\d+)(?:_([AB]))?\.csv$")

# True  -> los CSV traen nombres de simulación en la primera fila y columna
# False -> los CSV son solo números (se usan índices 0, 1, 2, ...)
HAS_LABELS = True

OUTPUT_CSV = Path("/home/adminc/Documents/admin_cc3d/Output/tda_overallcomparison/wasserstein_all_distances.csv")

OUTPUT_COLUMNS = [
    "morphospace_type", "morphospace_id", "celltype", "dimension",
    "sim1", "sim2", "distance",
]

# Checkpoint 2: ¿los nombres de simulación deben tener decimales?
EXPECT_DECIMALS = {"hetero": True, "homo": False}
DECIMAL_PATTERN = re.compile(r"\d\.\d")  # un decimal: dígito, punto, dígito


# ----------------------------------------------------------------------------
# CHECKPOINTS
# ----------------------------------------------------------------------------
def has_decimal(label) -> bool:
    """True si el nombre de la simulación contiene un número con decimales."""
    return DECIMAL_PATTERN.search(str(label)) is not None


def checkpoint_type_matches_id(df: pd.DataFrame, source: Path) -> None:
    """Checkpoint 1: morphospace_type (hetero/homo) coincide con el prefijo de morphospace_id."""
    combos = df[["morphospace_type", "morphospace_id"]].drop_duplicates()
    id_prefix = combos["morphospace_id"].str.split("_").str[0]
    bad = combos[id_prefix != combos["morphospace_type"]]
    if not bad.empty:
        raise ValueError(
            f"Checkpoint 1 falló en {source}: morphospace_type no coincide con "
            f"morphospace_id:\n{bad.to_string(index=False)}"
        )


def checkpoint_sim_label_format(df: pd.DataFrame, source: Path) -> None:
    """Checkpoint 2: sim1 y sim2 con decimales si hetero, enteros si homo."""
    for morpho_type in df["morphospace_type"].unique():
        expected = EXPECT_DECIMALS[morpho_type]
        labels = set(df["sim1"].unique()) | set(df["sim2"].unique())
        bad = sorted(str(lab) for lab in labels if has_decimal(lab) != expected)
        if bad:
            esperado = "con decimales" if expected else "enteros"
            raise ValueError(
                f"Checkpoint 2 falló en {source}: {len(bad)} nombres de simulación "
                f"no son {esperado} (morphospace_type={morpho_type}). "
                f"Ejemplos: {bad[:5]}"
            )


# ----------------------------------------------------------------------------
# FUNCIONES
# ----------------------------------------------------------------------------
def matrix_to_long(csv_path: Path) -> pd.DataFrame:
    """Matriz cuadrada -> DataFrame (sim1, sim2, distance), triángulo superior sin diagonal."""
    if HAS_LABELS:
        mat = pd.read_csv(csv_path, index_col=0)
        row_labels = mat.index.to_numpy()
        col_labels = mat.columns.to_numpy()
    else:
        mat = pd.read_csv(csv_path, header=None)
        row_labels = col_labels = np.arange(mat.shape[0])

    n_rows, n_cols = mat.shape
    if n_rows != n_cols:
        raise ValueError(f"{csv_path} no es cuadrada: {mat.shape}")

    values = mat.to_numpy()
    i, j = np.triu_indices(n_rows, k=1)  # k=1 excluye la diagonal

    return pd.DataFrame({
        "sim1": row_labels[i],
        "sim2": col_labels[j],
        "distance": values[i, j],
    })


def collect_files(source_dir: Path):
    """Genera (ruta, morphospace_id, morphospace_type, dimension, sufijo) solo para archivos wasserstein."""
    for morpho_dir in sorted(p for p in source_dir.iterdir() if p.is_dir()):
        morpho_type = morpho_dir.name.split("_")[0]
        if morpho_type not in MORPHOSPACE_TYPES:
            continue  # ignora carpetas que no son hetero/homo

        for csv_path in sorted(morpho_dir.iterdir()):
            match = FILE_PATTERN.match(csv_path.name)
            if match is None:
                continue  # ignora cualquier otro archivo
            dimension, suffix = match.groups()
            yield csv_path, morpho_dir.name, morpho_type, dimension, suffix


def load_all() -> pd.DataFrame:
    frames = []
    for source_name, fixed_celltype in SOURCE_DIRS.items():
        source_dir = ROOT_DIR / source_name
        for csv_path, morpho_id, morpho_type, dimension, suffix in collect_files(source_dir):
            celltype = fixed_celltype if fixed_celltype is not None else suffix
            if celltype is None:
                raise ValueError(f"Falta sufijo A/B en {csv_path}")

            df = matrix_to_long(csv_path)
            df["dimension"] = dimension
            df["morphospace_id"] = morpho_id
            df["morphospace_type"] = morpho_type
            df["celltype"] = celltype
            df["_source"] = source_name  # temporal, solo para los conteos

            checkpoint_type_matches_id(df, csv_path)
            checkpoint_sim_label_format(df, csv_path)

            frames.append(df)

    print(f"Checkpoints 1 y 2 OK en {len(frames)} matrices")
    return pd.concat(frames, ignore_index=True)


# ----------------------------------------------------------------------------
# MAIN
# ----------------------------------------------------------------------------
if __name__ == "__main__":
    full = load_all()

    n_total = len(full)
    n_global = (full["_source"] == GLOBAL_DIR).sum()
    n_grupos = (full["_source"] == GRUPOS_DIR).sum()

    df = full[OUTPUT_COLUMNS]

    print(f"Filas totales: {n_total}")
    print(f"Filas de {GLOBAL_DIR}: {n_global}")
    print(f"Filas de {GRUPOS_DIR}: {n_grupos}")
    print(df.head())

    df.to_csv(OUTPUT_CSV, index=False)
    print(f"DataFrame guardado en: {OUTPUT_CSV.resolve()}")