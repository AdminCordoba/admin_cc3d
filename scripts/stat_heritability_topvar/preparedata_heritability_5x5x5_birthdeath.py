import re
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

"""
Versión 5x5x5 de preparedata_heritability_birthdeath.py.

Recorre las 4 subcarpetas *_rips* de tda_heritability/5x5x5, lee todos los CSV
de persistencia (dimension, birth, death) y los concatena en un único archivo
parquet, agregando columnas derivadas de las rutas:

    - adh_comb              : "X_Y_Z" de hetero_heritability_X_Y_Z / heritability_5x5x5_X_Y_Z
    - morphospace_type      : 'hetero' u 'homo' (del nombre de la subcarpeta)
    - morphospace_replicate : 'XXXX' de la carpeta rowXXXX_... (solo hetero; nulo en homo)
    - sim_id                : hetero -> los 10 decimales tras rowXXXX
                              homo   -> adh_comb
    - individual_id         : '000', '001', ... de sim_<cohort>_NNN_30500_...
    - cohort                : 'parent' o 'child'
    - celltype              : 'A', 'B' (solo carpetas *grupos*) o 'X'
    - source_dataset        : nombre de la subcarpeta (trazabilidad)

Estructura esperada:

5x5x5/
├── hetero_heritability_5x5x5_rips[_grupos_1000]/
│   └── hetero_heritability_X_Y_Z/
│       └── rowXXXX_d1_..._d10/
│           └── sim_{parent,child}_NNN_30500_centroides[_A|_B].csv
└── homo_heritability_5x5x5_rips[_grupos_1000]/
    └── heritability_5x5x5_X_Y_Z/
        └── sim_{parent,child}_NNN_30500_centroides[_A|_B].csv

BAJO CONSUMO DE MEMORIA:
    - Un solo proceso; los CSV se leen uno a uno.
    - Se acumulan como máximo CHUNK_ROWS filas y se escriben al parquet.
    - Las columnas de texto se guardan como diccionario (categorías), no como
      strings repetidos fila a fila. Al leer con pandas salen como 'category'.
    - Si la memoria del proceso supera MAX_RSS_MB, el script se detiene solo.

Uso:
    python preparedata_heritability_5x5x5_birthdeath.py [--chunk-rows N] [--max-mb M]
"""

BASE_DIR = Path("/home/adminc/Documents/admin_cc3d/Output/tda_heritability/5x5x5")
TARGET_SUBDIRS = [
    "hetero_heritability_5x5x5_rips",
    "hetero_heritability_5x5x5_rips_grupos_1000",
    "homo_heritability_5x5x5_rips",
    "homo_heritability_5x5x5_rips_grupos_1000",
]
OUT_PARQUET = BASE_DIR / "heritability_5x5x5_birthdeath_rips.parquet"

CHUNK_ROWS = 1_000_000   # filas acumuladas antes de escribir un bloque
MAX_RSS_MB = 1500        # límite de seguridad de memoria del proceso

ADH_RE = re.compile(r"^(?:hetero_heritability|heritability_5x5x5)_(\d+_\d+_\d+)$")
ROW_RE = re.compile(r"^row(\d+)_(.+)$")
FILE_RE = re.compile(r"^sim_(parent|child)_(\d+)_30500_centroides(?:_(A|B))?$")

META_COLS = [
    "adh_comb", "morphospace_type", "morphospace_replicate", "sim_id",
    "individual_id", "cohort", "celltype", "source_dataset",
]
DICT_STR = pa.dictionary(pa.int32(), pa.string())
SCHEMA = pa.schema(
    [("dimension", pa.int8()), ("birth", pa.float64()), ("death", pa.float64())]
    + [(c, DICT_STR) for c in META_COLS]
)


def rss_mb() -> float:
    """Memoria residente actual del proceso (MB)."""
    with open("/proc/self/statm") as f:
        return int(f.read().split()[1]) * 4096 / 1e6


def morphospace_type_of(subdir_name: str) -> str:
    if subdir_name.startswith("hetero"):
        return "hetero"
    if subdir_name.startswith("homo"):
        return "homo"
    raise ValueError(f"No se pudo determinar morphospace_type de: {subdir_name}")


def iter_csv_files():
    """Genera (csv_path, meta) sin listar todo de golpe."""
    for subdir_name in TARGET_SUBDIRS:
        subdir_path = BASE_DIR / subdir_name
        if not subdir_path.is_dir():
            print(f"[AVISO] No existe la carpeta: {subdir_path}")
            continue
        mtype = morphospace_type_of(subdir_name)
        for adh_folder in sorted(subdir_path.iterdir()):
            m = ADH_RE.match(adh_folder.name)
            if not (adh_folder.is_dir() and m):
                continue
            adh_comb = m.group(1)
            if mtype == "hetero":
                targets = []
                for row_dir in sorted(adh_folder.iterdir()):
                    rm = ROW_RE.match(row_dir.name)
                    if row_dir.is_dir() and rm:
                        targets.append((row_dir, rm.group(1), rm.group(2)))
            else:
                targets = [(adh_folder, None, adh_comb)]

            for folder, replicate, sim_id in targets:
                for csv_path in sorted(folder.glob("sim_*.csv")):
                    fm = FILE_RE.match(csv_path.stem)
                    if not fm:
                        yield csv_path, None
                        continue
                    yield csv_path, {
                        "adh_comb": adh_comb,
                        "morphospace_type": mtype,
                        "morphospace_replicate": replicate,
                        "sim_id": sim_id,
                        "individual_id": fm.group(2),
                        "cohort": fm.group(1),
                        "celltype": fm.group(3) or "X",
                        "source_dataset": subdir_name,
                    }


class ChunkBuffer:
    """Acumula datos numéricos + metadatos por archivo; los escribe como un bloque."""

    def __init__(self, writer):
        self.writer = writer
        self.reset()

    def reset(self):
        self.dims, self.births, self.deaths = [], [], []
        self.lengths = []
        self.metas = {c: [] for c in META_COLS}
        self.n_rows = 0

    def add(self, dim, birth, death, meta):
        n = len(dim)
        self.dims.append(dim)
        self.births.append(birth)
        self.deaths.append(death)
        self.lengths.append(n)
        for c in META_COLS:
            self.metas[c].append(meta[c])
        self.n_rows += n

    def flush(self):
        if self.n_rows == 0:
            return
        lengths = np.asarray(self.lengths)
        arrays = [
            pa.array(np.concatenate(self.dims).astype(np.int8)),
            pa.array(np.concatenate(self.births)),
            pa.array(np.concatenate(self.deaths)),
        ]
        for c in META_COLS:
            # Un valor por archivo -> códigos repetidos por nº de filas del archivo
            codes, uniques = pd.factorize(pd.Series(self.metas[c], dtype=object), use_na_sentinel=True)
            idx = np.repeat(codes.astype(np.int32), lengths)
            mask = idx < 0
            arrays.append(pa.DictionaryArray.from_arrays(
                pa.array(idx, mask=mask if mask.any() else None),
                pa.array(list(uniques), type=pa.string()),
            ))
        self.writer.write_table(pa.Table.from_arrays(arrays, schema=SCHEMA))
        self.reset()


def main():
    chunk_rows = CHUNK_ROWS
    max_mb = MAX_RSS_MB
    if "--chunk-rows" in sys.argv:
        chunk_rows = int(sys.argv[sys.argv.index("--chunk-rows") + 1])
    if "--max-mb" in sys.argv:
        max_mb = float(sys.argv[sys.argv.index("--max-mb") + 1])

    tmp_out = OUT_PARQUET.with_suffix(".parquet.tmp")
    n_ok, n_rows, errors = 0, 0, []
    counts = Counter()
    t0 = time.time()

    writer = pq.ParquetWriter(tmp_out, SCHEMA, compression="zstd")
    buf = ChunkBuffer(writer)
    try:
        for csv_path, meta in iter_csv_files():
            if meta is None:
                errors.append(f"{csv_path}: nombre de archivo inesperado")
                continue
            try:
                df = pd.read_csv(csv_path, usecols=["dimension", "birth", "death"],
                                 dtype={"dimension": np.int8, "birth": np.float64, "death": np.float64})
            except pd.errors.EmptyDataError:
                errors.append(f"{csv_path}: archivo vacío")
                continue
            except Exception as e:
                errors.append(f"{csv_path}: {e}")
                continue

            buf.add(df["dimension"].to_numpy(), df["birth"].to_numpy(),
                    df["death"].to_numpy(), meta)
            counts[(meta["source_dataset"], meta["cohort"], meta["celltype"])] += len(df)
            n_ok += 1
            n_rows += len(df)
            del df

            if buf.n_rows >= chunk_rows:
                buf.flush()
                mem = rss_mb()
                print(f"  archivos: {n_ok:>7} | filas: {n_rows:>11,} | RAM: {mem:7.0f} MB | "
                      f"{time.time() - t0:6.0f} s", flush=True)
                if mem > max_mb:
                    raise MemoryError(f"Memoria del proceso ({mem:.0f} MB) superó el límite de {max_mb} MB")
        buf.flush()
    finally:
        writer.close()

    tmp_out.replace(OUT_PARQUET)

    for err in errors:
        print(f"[ERROR] {err}")
    print(f"\nArchivos leídos correctamente: {n_ok}")
    print(f"Archivos con error: {len(errors)}")
    print(f"Filas totales: {n_rows:,}")
    print(f"Tiempo: {time.time() - t0:.0f} s")
    print(f"Guardado en: {OUT_PARQUET}\n")
    print("Filas por source_dataset / cohort / celltype:")
    for k in sorted(counts):
        print(f"  {k[0]:<45} {k[1]:<7} {k[2]}  {counts[k]:>12,}")


if __name__ == "__main__":
    main()
