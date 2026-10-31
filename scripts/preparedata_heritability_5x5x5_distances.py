from pathlib import Path
import re
from collections import Counter

import numpy as np
import pandas as pd

"""
Recorre la estructura de carpetas de heritability 5x5x5:

    5x5x5/
    ├── hetero_heritability_5x5x5_distancias/              (celltype X)
    │   └── hetero_heritability_<a>_<b>_<c>/
    │       └── row0000_<10 floats>/ ... row0009_<10 floats>/
    │           ├── wasserstein_dim0.csv
    │           └── wasserstein_dim1.csv
    ├── hetero_heritability_5x5x5_distancias_grupos_1000/  (celltype A y B)
    │   └── hetero_heritability_<a>_<b>_<c>/
    │       └── row0000_<10 floats>/ ... row0009_<10 floats>/
    │           ├── wasserstein_dim0_A.csv, wasserstein_dim0_B.csv
    │           └── wasserstein_dim1_A.csv, wasserstein_dim1_B.csv
    ├── homo_heritability_5x5x5_distancias/                (celltype X)
    │   └── heritability_5x5x5_<a>_<b>_<c>/
    │       ├── wasserstein_dim0.csv
    │       └── wasserstein_dim1.csv
    └── homo_heritability_5x5x5_distancias_grupos_1000/    (celltype A y B)
        └── heritability_5x5x5_<a>_<b>_<c>/
            ├── wasserstein_dim0_A.csv, wasserstein_dim0_B.csv
            └── wasserstein_dim1_A.csv, wasserstein_dim1_B.csv

Cada archivo .csv es una matriz de distancias cuadrada (200 x 200: 100 hijos
+ 100 padres) que contiene un solo tipo de morfoespacio (hetero u homo).
El script:

  1. Convierte cada matriz a formato largo (individual_id1, individual_id2, distance).
  2. Agrega columnas de metadatos a partir de carpetas / archivos:
       - morphospace_type:  'hetero' o 'homo' (nombre de la carpeta raíz).
                            Se verifica con el nombre de 'sim': hetero = 10
                            floats, homo = 3 enteros.
       - adh_comb:          p. ej. '100_100_1' (carpeta de combinación).
       - sim:               hetero -> nombre de la carpeta rowXXXX sin el prefijo
                                      (p. ej. '0.00_0.00_..._0.27').
                            homo   -> igual a adh_comb.
       - morphospace_rep:   hetero -> 'id0' ... 'id9' (row0000 ... row0009).
                            homo   -> vacío (no aplica).
       - celltype:          'A', 'B' (sufijo del archivo) o 'X' (sin sufijo).
       - dimension:         'dim0' o 'dim1' (nombre del archivo).
       - individual_id1/2:  '000' ... '099' (número en sim_<parent|child>_NNN_...).
       - cohort_id1/2:      'parent' o 'f1' (child).
       - cohort-comparison: 'parent-parent', 'f1-f1' o 'parent-f1'.
  3. Escribe todo en un único archivo (CSV y/o Parquet), por bloques, para no
     tener que mantener todas las filas en memoria a la vez.

NO se filtra ninguna comparación (se conservan parent-parent, f1-f1, parent-f1).
"""

# ---------------------------------------------------------------------------
# Configuración
# ---------------------------------------------------------------------------

# Carpeta que contiene las 8 carpetas (hetero/homo x distancias/grupos_1000).
# Cambiar por la ruta real en el equipo donde se ejecute el script.
BASE_DIR = Path("/home/adminc/Documents/admin_cc3d/Output/tda_heritability/5x5x5")

# Carpetas de origen por tipo de morfoespacio. Las carpetas '_grupos_1000'
# contienen celltype A/B; las otras, celltype X.
SOURCE_FOLDERS = {
    "hetero": [
        "hetero_heritability_5x5x5_distancias",
        "hetero_heritability_5x5x5_distancias_grupos_1000",
    ],
    "homo": [
        "homo_heritability_5x5x5_distancias",
        "homo_heritability_5x5x5_distancias_grupos_1000",
    ],
}
GROUPED_FOLDER_TAG = "grupos_1000"

# Archivos de salida
OUTPUT_CSV = BASE_DIR / "matrix_distances.csv"
OUTPUT_PARQUET = BASE_DIR / "matrix_distances.parquet"
WRITE_CSV = True
WRITE_PARQUET = False  # requiere pyarrow; mucho más pequeño y rápido de leer

# Si True, cada matriz se reduce a su triángulo superior (i < j): un solo
# registro por par de simulaciones, sin diagonal. Si se necesitan ambas
# direcciones del par, cambiar a False (duplica el número de filas).
KEEP_ONLY_UPPER_TRIANGLE = True

# Verificación de pares repetidos (A-B == B-A) dentro de cada matriz. Si es
# True, el script termina con error al final si encontró alguno.
FAIL_ON_DUPLICATE_PAIRS = True

# Columnas que definen el grupo dentro del cual se busca repetición. Un par
# sólo cuenta como repetido si coincide en TODAS ellas (misma sim, mismo tipo
# celular, misma dimensión, etc.). adh_comb y morphospace_rep se incluyen
# porque 'sim' (hetero) se repite entre combinaciones de adhesión.
DUPLICATE_KEY_GROUP_COLUMNS = [
    "morphospace_type", "adh_comb", "sim", "morphospace_rep", "celltype", "dimension",
]

# Número de filas acumuladas antes de escribir un bloque a disco
FLUSH_EVERY_ROWS = 2_000_000

# Mapeo del texto del nombre de archivo al valor de cohort
COHORT_LABELS = {"parent": "parent", "child": "f1"}

# Orden final de columnas
OUTPUT_COLUMNS = [
    "morphospace_type", "adh_comb", "sim", "morphospace_rep", "celltype",
    "dimension", "individual_id1", "individual_id2", "cohort_id1",
    "cohort_id2", "cohort-comparison", "distance",
]

# Valor de morphospace_rep cuando no aplica (homo)
NO_REP = 'id0'

# ---------------------------------------------------------------------------
# Expresiones regulares
# ---------------------------------------------------------------------------

RE_ADH_FOLDER = {
    "hetero": re.compile(r"^hetero_heritability_(\d+_\d+_\d+)$"),
    "homo": re.compile(r"^heritability_5x5x5_(\d+_\d+_\d+)$"),
}
RE_ROW_FOLDER = re.compile(r"^row(\d{4})_(.+)$")
RE_SIM_NAME = {
    "hetero": re.compile(r"^-?\d+\.\d+(?:_-?\d+\.\d+){9}$"),  # 10 floats
    "homo": re.compile(r"^\d+_\d+_\d+$"),                      # 3 enteros
}
RE_WASSERSTEIN_FILE = re.compile(r"^wasserstein_dim([01])(?:_([AB]))?\.csv$")
RE_SIM_LABEL = re.compile(
    r"^sim_(?P<kind>parent|child)_(?P<id>\d{3})_30500_centroides(?:_(?P<celltype>[AB]))?\.csv$"
)


# ---------------------------------------------------------------------------
# Lectura de una matriz
# ---------------------------------------------------------------------------

def matrix_csv_to_long(csv_path: Path, expected_celltype: str) -> pd.DataFrame:
    """Lee una matriz de distancias cuadrada (primera columna = índice) y la
    transforma a formato largo con las columnas individual_id1/2, cohort_id1/2,
    cohort-comparison y distance. Valida que filas y columnas coincidan y que
    el sufijo A/B de las etiquetas coincida con el del nombre del archivo.
    """
    matrix = pd.read_csv(csv_path, index_col=0)

    if matrix.shape[0] != matrix.shape[1] or not matrix.index.equals(matrix.columns):
        raise ValueError(f"La matriz no es cuadrada o filas != columnas: {csv_path}")

    labels = matrix.index.to_series().str.extract(RE_SIM_LABEL)
    bad = labels["kind"].isna()
    if bad.any():
        raise ValueError(
            f"Etiquetas con formato inesperado en {csv_path}: {list(matrix.index[bad][:3])}"
        )

    label_celltype = labels["celltype"].fillna("X")
    if (label_celltype != expected_celltype).any():
        raise ValueError(
            f"celltype del nombre de archivo ({expected_celltype}) no coincide "
            f"con las etiquetas de la matriz en {csv_path}"
        )

    ids = labels["id"].to_numpy()
    cohort = labels["kind"].map(COHORT_LABELS).to_numpy().astype(str)
    values = matrix.to_numpy()
    n = len(ids)

    if KEEP_ONLY_UPPER_TRIANGLE:
        rows, cols = np.triu_indices(n, k=1)
    else:
        ii, jj = np.indices((n, n))
        mask = ii != jj  # excluir siempre la diagonal
        rows, cols = ii[mask], jj[mask]

    c1, c2 = cohort[rows], cohort[cols]
    # Mismo cohort -> 'parent-parent' / 'f1-f1'; distinto -> 'parent-f1'
    # (independientemente del orden en que aparezcan en la matriz).
    cohort_comparison = np.where(
        c1 == c2, np.char.add(np.char.add(c1, "-"), c2), "parent-f1"
    )

    return pd.DataFrame(
        {
            "individual_id1": ids[rows],
            "individual_id2": ids[cols],
            "cohort_id1": c1,
            "cohort_id2": c2,
            "cohort-comparison": cohort_comparison,
            "distance": values[rows, cols],
        }
    )


def count_duplicated_pairs(df: pd.DataFrame) -> int:
    """Cuenta las filas involucradas en pares repetidos, tratando (A, B) y
    (B, A) como el mismo par. `df` debe traer ya las columnas de metadatos.

    La llave es: DUPLICATE_KEY_GROUP_COLUMNS + el par de individuos ordenado.
    Cada individuo se identifica por cohort + id (p. ej. 'f1_000'), porque los
    individual_id se repiten entre cohortes (child 000 != parent 000).
    Equivale a duplicated(keep=False): cuenta la fila original y sus repetidas.
    """
    side1 = (df["cohort_id1"] + "_" + df["individual_id1"]).to_numpy()
    side2 = (df["cohort_id2"] + "_" + df["individual_id2"]).to_numpy()

    # Ordena los dos lados dentro de cada fila: llave A-B == llave B-A
    ordered = np.sort(np.column_stack([side1, side2]), axis=1)

    key = df[DUPLICATE_KEY_GROUP_COLUMNS].copy()
    key["pair_1"], key["pair_2"] = ordered[:, 0], ordered[:, 1]
    return int(key.duplicated(keep=False).sum())


# ---------------------------------------------------------------------------
# Descubrimiento de archivos y extracción de metadatos desde las rutas
# ---------------------------------------------------------------------------

def iter_matrix_files():
    """Genera (ruta_csv, metadatos) para cada matriz wasserstein_dim*.csv."""
    for morph_type, folder_names in SOURCE_FOLDERS.items():
        for folder_name in folder_names:
            src = BASE_DIR / folder_name
            if not src.exists():
                print(f"[AVISO] No existe la carpeta: {src}")
                continue
            is_grouped = GROUPED_FOLDER_TAG in folder_name

            for csv_path in sorted(src.rglob("wasserstein_dim*.csv")):
                parts = csv_path.relative_to(src).parts

                m_file = RE_WASSERSTEIN_FILE.match(parts[-1])
                if not m_file:
                    print(f"[AVISO] Nombre de archivo inesperado, se omite: {csv_path}")
                    continue
                dimension = f"dim{m_file.group(1)}"
                celltype = m_file.group(2) or "X"

                # A/B sólo en carpetas *_grupos_1000; X sólo en las demás
                if (celltype != "X") != is_grouped:
                    raise ValueError(
                        f"celltype '{celltype}' inconsistente con la carpeta '{folder_name}': {csv_path}"
                    )

                m_adh = RE_ADH_FOLDER[morph_type].match(parts[0])
                if not m_adh:
                    print(f"[AVISO] Carpeta de combinación inesperada, se omite: {csv_path}")
                    continue
                adh_comb = m_adh.group(1)

                if morph_type == "hetero":
                    # <adh_folder>/<rowXXXX_floats>/<archivo>
                    m_row = RE_ROW_FOLDER.match(parts[1]) if len(parts) == 3 else None
                    if not m_row:
                        print(f"[AVISO] Estructura hetero inesperada, se omite: {csv_path}")
                        continue
                    morphospace_rep = f"id{int(m_row.group(1))}"
                    sim = m_row.group(2)
                else:
                    # <adh_folder>/<archivo>
                    if len(parts) != 2:
                        print(f"[AVISO] Estructura homo inesperada, se omite: {csv_path}")
                        continue
                    morphospace_rep = NO_REP
                    sim = adh_comb

                # Verificación cruzada: el formato de 'sim' debe coincidir con
                # el tipo de morfoespacio indicado por la carpeta raíz.
                if not RE_SIM_NAME[morph_type].match(sim):
                    raise ValueError(
                        f"'sim' = '{sim}' no tiene el formato de un morfoespacio "
                        f"'{morph_type}' (hetero: 10 floats; homo: 3 enteros): {csv_path}"
                    )

                yield csv_path, {
                    "morphospace_type": morph_type,
                    "adh_comb": adh_comb,
                    "sim": sim,
                    "morphospace_rep": morphospace_rep,
                    "celltype": celltype,
                    "dimension": dimension,
                }


# ---------------------------------------------------------------------------
# Escritura por bloques
# ---------------------------------------------------------------------------

class ChunkedWriter:
    """Acumula DataFrames y los escribe a CSV y/o Parquet cada FLUSH_EVERY_ROWS."""

    def __init__(self):
        self.buffer, self.buffered_rows, self.total_rows = [], 0, 0
        self.csv_started = False
        self.pq_writer = None
        self.pq_schema = None

        if WRITE_PARQUET:
            import pyarrow as pa
            import pyarrow.parquet as pq
            self._pa, self._pq = pa, pq
            self.pq_schema = pa.schema(
                [(c, pa.float64() if c == "distance" else pa.string()) for c in OUTPUT_COLUMNS]
            )
            self.pq_writer = pq.ParquetWriter(OUTPUT_PARQUET, self.pq_schema)

    def add(self, df: pd.DataFrame):
        self.buffer.append(df)
        self.buffered_rows += len(df)
        if self.buffered_rows >= FLUSH_EVERY_ROWS:
            self.flush()

    def flush(self):
        if not self.buffer:
            return
        chunk = pd.concat(self.buffer, ignore_index=True)
        if WRITE_CSV:
            chunk.to_csv(
                OUTPUT_CSV,
                mode="a" if self.csv_started else "w",
                header=not self.csv_started,
                index=False,
            )
            self.csv_started = True
        if self.pq_writer is not None:
            table = self._pa.Table.from_pandas(chunk, schema=self.pq_schema, preserve_index=False)
            self.pq_writer.write_table(table)
        self.total_rows += len(chunk)
        self.buffer, self.buffered_rows = [], 0
        print(f"  ... {self.total_rows:,} filas escritas")

    def close(self):
        self.flush()
        if self.pq_writer is not None:
            self.pq_writer.close()


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    writer = ChunkedWriter()
    files_per_group = Counter()
    adh_combs = {"hetero": set(), "homo": set()}
    seen_groups = set()
    duplicated_rows = 0
    files_with_duplicates = []

    print(f"Procesando matrices en: {BASE_DIR}")
    for csv_path, meta in iter_matrix_files():
        long_df = matrix_csv_to_long(csv_path, expected_celltype=meta["celltype"])

        for col, value in meta.items():
            long_df[col] = value
        out_df = long_df[OUTPUT_COLUMNS]

        # Verificación de pares repetidos. Se hace matriz por matriz (el
        # dataset completo no cabe en memoria): es equivalente a una revisión
        # global siempre que cada grupo aparezca en una sola matriz, lo cual
        # se comprueba con group_key.
        n_dup = count_duplicated_pairs(out_df)
        group_key = tuple(meta[c] for c in DUPLICATE_KEY_GROUP_COLUMNS)
        if group_key in seen_groups:  # mismo grupo en dos archivos -> todo repetido
            n_dup = len(out_df)
        seen_groups.add(group_key)
        if n_dup:
            duplicated_rows += n_dup
            files_with_duplicates.append(csv_path)

        writer.add(out_df)

        files_per_group[(meta["morphospace_type"], meta["celltype"], meta["dimension"])] += 1
        adh_combs[meta["morphospace_type"]].add(meta["adh_comb"])

    writer.close()

    print(f"\nTotal de filas escritas: {writer.total_rows:,}")
    print("\nMatrices procesadas por (morphospace_type, celltype, dimension):")
    for key in sorted(files_per_group):
        print(f"  {key}: {files_per_group[key]}")
    for morph_type, combos in adh_combs.items():
        print(f"adh_comb distintos en {morph_type}: {len(combos)}")
    print(f"\n{duplicated_rows} filas están involucradas en pares repetidos")
    if files_with_duplicates:
        print("Ejemplos de archivos con pares repetidos:")
        for path in files_with_duplicates[:5]:
            print(f"  {path}")
        if FAIL_ON_DUPLICATE_PAIRS:
            raise SystemExit("Se encontraron pares repetidos; revisar antes de usar la salida.")
    if WRITE_CSV:
        print(f"\nGuardado CSV en: {OUTPUT_CSV}")
    if WRITE_PARQUET:
        print(f"Guardado Parquet en: {OUTPUT_PARQUET}")


if __name__ == "__main__":
    main()
